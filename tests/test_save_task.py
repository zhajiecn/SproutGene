"""Real atomic writes with bounded filesystem waits; no production delay switches."""
import threading
import time
from pathlib import Path
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QMessageBox
import sproutgene
import sproutgene.core.sgene_format as fmt
from sproutgene.core.save_control import SaveCancelled, save_control
from sproutgene.ui.save_task_dialog import SaveTaskDialog
from sproutgene.ui.main_window import MainWindow


def record():
    return SeqRecord(Seq('ACGTGAATTCGCGTTAGCTAGGATCC'),id='save',name='save',annotations={'molecule_type':'DNA','topology':'linear'})


@pytest.mark.parametrize('blocked_stage',['sync','commit'])
@pytest.mark.parametrize('outcome',['success','error','cancel'])
def test_wait_keeps_event_loop_running_and_terminal_truth(tmp_path,monkeypatch,blocked_stage,outcome):
    target=tmp_path/'existing.sgene';target.write_bytes(b'original')
    real=fmt.os.fsync if blocked_stage=='sync' else fmt.os.replace
    entered=threading.Event();release=threading.Event();ticks=[];observations=[]
    def wait(*a,**k):
        entered.set()
        assert release.wait(4),'UI timer did not release the worker'
        if outcome=='error':raise OSError('injected disk failure')
        return real(*a,**k)
    monkeypatch.setattr(fmt.os,'fsync' if blocked_stage=='sync' else 'replace',wait)
    dialog=SaveTaskDialog(None,str(target),lambda:sproutgene.save(record(),str(target)))
    timer=QTimer();timer.setInterval(15)
    def tick():
        ticks.append(time.monotonic())
        if entered.is_set():
            observations.append((dialog.stage,dialog.stage_label.text(),target.read_bytes(),dialog.worker.isRunning()))
            if outcome=='cancel':dialog.request_cancel()
            if len(observations)>=8:release.set()
    timer.timeout.connect(tick);timer.start()
    try:
        if outcome=='error':
            with pytest.raises(OSError):dialog.run()
        elif outcome=='cancel' and blocked_stage=='sync':
            with pytest.raises(SaveCancelled):dialog.run()
        else:dialog.run()
    finally:timer.stop();release.set()
    assert len(observations)>=8
    assert all(x[2]==b'original' and x[3] for x in observations)
    assert any(blocked_stage==x[0] for x in observations)
    assert max(b-a for a,b in zip(ticks,ticks[1:]))<.5
    cancelled=outcome=='cancel' and blocked_stage=='sync'
    if outcome=='error' or cancelled:assert target.read_bytes()==b'original'
    else:assert sproutgene.load(str(target)).seq==record().seq
    assert not list(tmp_path.glob('.*.tmp'))
    dialog.deleteLater()


def test_cancel_at_commit_gate_preserves_target(tmp_path):
    target=tmp_path/'gate.sgene';target.write_bytes(b'original')
    cancel=threading.Event();stages=[]
    def report(stage):
        stages.append(stage)
        if stage=='sync':cancel.set()
    with save_control(report,cancel.is_set):
        with pytest.raises(SaveCancelled):sproutgene.save(record(),str(target))
    assert target.read_bytes()==b'original' and 'commit' not in stages
    assert not list(tmp_path.glob('.*.tmp'))


def test_late_cancel_does_not_misreport_success(tmp_path):
    target=tmp_path/'late.sgene';cancel=threading.Event()
    def report(stage):
        if stage=='commit':cancel.set()
    with save_control(report,cancel.is_set):sproutgene.save(record(),str(target))
    assert sproutgene.load(str(target)).seq==record().seq


@pytest.mark.parametrize('suffix',['.sgene','.gb','.fasta'])
def test_actual_format_stages_and_roundtrip(tmp_path,suffix):
    stages=[];target=tmp_path/('project'+suffix)
    with save_control(stages.append,lambda:False):sproutgene.save(record(),str(target))
    assert stages[-4:]==['write','sync','commit','complete']
    assert sproutgene.load(str(target)).seq==record().seq


@pytest.mark.parametrize('outcome',['success','cancel','error'])
def test_document_save_state_and_other_window_wait(tmp_path,monkeypatch,outcome):
    monkeypatch.setattr(QMessageBox,'warning',lambda *a,**k:QMessageBox.StandardButton.Ok)
    p=tmp_path/'a.sgene';sproutgene.save(record(),str(p))
    w=MainWindow();assert w._open_file(str(p));assert w._replace_sequence_range(0,3,'CCC')
    session=w._active_session;old_bytes=p.read_bytes();old_path=session.path;old_baseline=session.saved_sequence
    peer=w._window_group.new_window(w);other=tmp_path/'b.sgene';sproutgene.save(record(),str(other));peer._open_file(str(other));peer.show()
    peer_before=str(peer._record.seq)
    entered=threading.Event();release=threading.Event();real=fmt.os.fsync;ticks=[]
    def wait(fd):
        entered.set();assert release.wait(4)
        if outcome=='error':raise OSError('disk failure')
        real(fd)
    monkeypatch.setattr(fmt.os,'fsync',wait)
    timer=QTimer();timer.setInterval(20)
    def tick():
        if not entered.is_set():return
        ticks.append(1)
        assert session.dirty and session.saved_sequence==old_baseline and session.path==old_path
        assert p.read_bytes()==old_bytes
        assert not w._on_save() and not w._window_group.quit_all()
        assert not w._close_document() and not w._on_save_all() and not w._on_save_as()
        assert not peer._open_file(str(p))  # Do not acquire a Save As target mid-commit.
        with pytest.raises(ValueError):w._window_group.move_current(w)
        peer._tab_widget.setCurrentIndex(1)
        assert str(peer._record.seq)==peer_before
        if outcome=='cancel':w._save_dialog.request_cancel()
        if len(ticks)>=5:release.set()
    timer.timeout.connect(tick);timer.start()
    try:result=w._on_save()
    finally:timer.stop();release.set()
    assert len(ticks)>=5 and result==(outcome=='success')
    assert session.dirty==(outcome!='success') and str(peer._record.seq)==peer_before
    if outcome!='success':assert p.read_bytes()==old_bytes
    for win in (w,peer):win._group_closing=True;win.close();win.deleteLater()


def test_saved_baseline_is_snapshot_not_later_edit(tmp_path,monkeypatch):
    target=tmp_path/'snapshot.sgene';sproutgene.save(record(),str(target));w=MainWindow();w._open_file(str(target))
    w._replace_sequence_range(0,3,'CCC');expected=str(w._record.seq)
    real=fmt.os.replace;entered=threading.Event();release=threading.Event()
    def wait(*a):entered.set();assert release.wait(4);return real(*a)
    monkeypatch.setattr(fmt.os,'replace',wait)
    timer=QTimer();timer.setInterval(20)
    def tick():
        if entered.is_set():
            w._replace_sequence_range(0,3,'AAA');release.set();timer.stop()
    timer.timeout.connect(tick);timer.start()
    try:assert w._on_save()
    finally:timer.stop();release.set()
    assert str(sproutgene.load(str(target)).seq)==expected
    assert w._active_session.saved_sequence==expected and w._active_session.dirty
    w._group_closing=True;w.close();w.deleteLater()


def test_cleanup_wait_reports_actual_stage_and_preserves_error(tmp_path,monkeypatch):
    target=tmp_path/'cleanup.sgene';target.write_bytes(b'original')
    entered=threading.Event();release=threading.Event();real=Path.unlink
    monkeypatch.setattr(fmt.os,'fsync',lambda fd:(_ for _ in ()).throw(OSError('sync failed')))
    def unlink(path,*a,**k):
        if path.suffix=='.tmp':entered.set();assert release.wait(4)
        return real(path,*a,**k)
    monkeypatch.setattr(Path,'unlink',unlink)
    dialog=SaveTaskDialog(None,str(target),lambda:sproutgene.save(record(),str(target)))
    observations=[];timer=QTimer();timer.setInterval(20)
    def tick():
        if entered.is_set():
            observations.append(dialog.stage)
            if len(observations)>=5:release.set()
    timer.timeout.connect(tick);timer.start()
    try:
        with pytest.raises(OSError,match='sync failed'):dialog.run()
    finally:timer.stop();release.set()
    assert 'cleanup' in observations and target.read_bytes()==b'original'
    assert not list(tmp_path.glob('.*.tmp'))
    dialog.deleteLater()
