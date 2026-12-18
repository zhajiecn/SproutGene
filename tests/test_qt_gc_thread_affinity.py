"""Cycle reclamation must not destroy GUI-affine objects in a worker thread."""
import json
import os
from pathlib import Path
import subprocess
import sys
import textwrap


ROOT = Path(__file__).resolve().parents[1]


def run_isolated(code, tmp_path):
    result = subprocess.run([sys.executable, "-c", textwrap.dedent(code)],
        cwd=ROOT, env=dict(os.environ, QT_QPA_PLATFORM="offscreen", QT_API="pyside6",
                           SPROUTGENE_GC_TEST_SETTINGS=str(tmp_path)),
        capture_output=True, text=True, timeout=15)
    assert result.returncode == 0, result.stdout + result.stderr
    return json.loads(result.stdout.splitlines()[-1])


SETUP = """
import gc,json,os,threading,time,weakref
from PySide6.QtCore import QObject,QThread,QTimer,Qt,QSettings,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication
from sproutgene.platform.gui_gc import install_gui_gc
QSettings.setDefaultFormat(QSettings.Format.IniFormat)
QSettings.setPath(QSettings.Format.IniFormat,QSettings.Scope.UserScope,os.environ['SPROUTGENE_GC_TEST_SETTINGS'])
app=QApplication([])
app.setQuitOnLastWindowClosed(False)
main_ident=threading.get_ident()
def pump(predicate,timeout=4):
    deadline=time.monotonic()+timeout
    while not predicate():
        app.processEvents()
        QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
        if time.monotonic()>=deadline:raise AssertionError('GUI/worker did not finish')
        time.sleep(.001)
    app.processEvents()
"""


def test_worker_allocation_pressure_collects_and_destroys_only_on_gui(tmp_path):
    data = run_isolated(SETUP + """
gc.set_threshold(10,1,1)
guard=install_gui_gc(app)
assert not gc.isenabled()
destroyed=[];gc_threads=[];references=[];ticks=[];collection_times=[];collection_start=[None]
def audit(phase,details):
    if phase=='start':
        gc_threads.append(threading.get_ident());collection_start[0]=time.monotonic()
    elif collection_start[0] is not None:
        collection_times.append(time.monotonic()-collection_start[0]);collection_start[0]=None
gc.callbacks.append(audit)
class CyclicReceiver(QObject):
    def __init__(self):
        super().__init__()
        self.cycle=self
        self.destroyed.connect(lambda:destroyed.append(threading.get_ident()),Qt.ConnectionType.DirectConnection)
for i in range(40):
    receiver=CyclicReceiver();references.append(weakref.ref(receiver))
    if i%2:receiver.deleteLater()
    receiver=None
class Allocator(QThread):
    def run(self):
        self.ident=threading.get_ident()
        self.allocations=0
        for i in range(120000):
            cycle=[];cycle.append(cycle);self.allocations+=1
            if i%1000==0:time.sleep(.002)
worker=Allocator(app)
heartbeat=QTimer(app);heartbeat.setInterval(10)
heartbeat.timeout.connect(lambda:ticks.append(time.monotonic()));heartbeat.start()
worker.start()
pump(lambda:worker.wait(0))
pump(lambda:len(destroyed)==40 and all(reference() is None for reference in references))
heartbeat.stop()
assert worker.allocations==120000 and worker.ident!=main_ident
assert gc_threads and set(gc_threads)=={main_ident},gc_threads
assert set(destroyed)=={main_ident},destroyed
assert len(ticks)>=3
worker.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
guard.stop();assert gc.isenabled()
gc.callbacks.remove(audit)
print(json.dumps(dict(destroyed=len(destroyed),gc_collections=len(gc_threads),
    gc_only_gui=True,destruction_only_gui=True,allocations=120000,heartbeat_ticks=len(ticks),
    heartbeat_max_gap_ms=max((b-a for a,b in zip(ticks,ticks[1:])),default=0)*1000,
    collection_max_duration_ms=max(collection_times,default=0)*1000,
    original_gc_enabled_restored=gc.isenabled())))
""", tmp_path)
    assert data["gc_only_gui"] and data["destruction_only_gui"]
    assert data["destroyed"] == 40 and data["allocations"] == 120000
    assert data["gc_collections"] > 0 and data["original_gc_enabled_restored"]
    print(json.dumps({"gc_affinity_observation": data}))


def test_multiple_windows_share_collector_and_worker_manual_calls_are_rejected(tmp_path):
    data = run_isolated(SETUP + """
from sproutgene.ui.main_window import MainWindow
first=MainWindow();second=MainWindow()
guard=app._sproutgene_gui_gc
assert guard is install_gui_gc(app) and guard.active and not gc.isenabled()
class InvalidCaller(QThread):
    def run(self):
        self.errors=[]
        for call in (guard.collect,lambda:install_gui_gc(app)):
            try:call()
            except RuntimeError as error:self.errors.append(str(error))
worker=InvalidCaller(app);worker.start();pump(lambda:worker.wait(0))
assert len(worker.errors)==2
first.close();first.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
assert guard.active and not gc.isenabled()  # another window still owns the application
second.close();second.deleteLater();worker.deleteLater()
QCoreApplication.sendPostedEvents(None,QEvent.Type.DeferredDelete)
guard.stop();guard.stop();assert gc.isenabled()
print(json.dumps(dict(shared=True,rejected_worker_calls=2,still_active_after_one_close=True,
    gc_restored=True)))
""", tmp_path)
    assert data["shared"] and data["rejected_worker_calls"] == 2
    assert data["still_active_after_one_close"] and data["gc_restored"]


def test_import_without_gui_keeps_gc_policy_and_prior_disabled_policy_is_preserved(tmp_path):
    data = run_isolated("""
import gc,json
before=gc.isenabled()
from sproutgene.platform.gui_gc import install_gui_gc
assert gc.isenabled()==before
try:install_gui_gc()
except RuntimeError:pass
else:raise AssertionError('An application is required')
from PySide6.QtWidgets import QApplication
app=QApplication([])
gc.disable();guard=install_gui_gc(app)
assert not guard.enabled_before
guard.stop();assert not gc.isenabled()
print(json.dumps(dict(import_changed_gc=False,previous_disabled_preserved=True)))
""", tmp_path)
    assert not data["import_changed_gc"] and data["previous_disabled_preserved"]


def test_gui_collection_reentry_is_skipped_and_zero_threshold_is_preserved(tmp_path):
    data = run_isolated(SETUP + """
guard=install_gui_gc(app)
starts=[];nested=[]
def reenter(phase,details):
    if phase=='start':
        starts.append(details['generation'])
        nested.append(guard.collect(2))
gc.callbacks.append(reenter)
guard.collect(2)
gc.callbacks.remove(reenter)
assert starts==[2] and nested==[0] and not guard._collecting
original_count,original_threshold,original_collect=gc.get_count,gc.get_threshold,gc.collect
selected=[]
try:
    gc.collect=lambda generation:selected.append(generation) or 0
    for counts,thresholds,expected in [((11,0,0),(10,2,3),0),((11,3,0),(10,2,3),1),
                                     ((11,3,4),(10,2,3),2),((100,100,100),(0,2,3),None),
                                     ((0,0,0),(10,2,3),None)]:
        gc.get_count=lambda:counts;gc.get_threshold=lambda:thresholds
        before=len(selected);guard.collect_due()
        assert selected[before:]==([] if expected is None else [expected])
finally:
    gc.get_count,gc.get_threshold,gc.collect=original_count,original_threshold,original_collect
guard.stop()
print(json.dumps(dict(actual_collections=starts,reentry_return=nested,selected_generations=selected,
    zero_threshold_respected=True)))
""", tmp_path)
    assert data["actual_collections"] == [2] and data["reentry_return"] == [0]
    assert data["selected_generations"] == [0, 1, 2] and data["zero_threshold_respected"]
