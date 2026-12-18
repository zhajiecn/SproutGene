"""Dialog closure must wait for actual native exit, with a responsive GUI."""
import random
import threading
import time

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord
from PySide6.QtCore import QCoreApplication, QEvent, QTimer
from PySide6.QtTest import QSignalSpy
from shiboken6 import Shiboken

from tests.qt_thread_barriers import hold_native_thread_exit


def _pump_until(app, predicate, timeout=3):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        app.processEvents()
        if predicate():
            return
        time.sleep(.002)
    raise AssertionError("Owner lifecycle did not complete")


@pytest.fixture(params=["pcr", "fish", "codon", "assembly", "llm"])
def owner_task(request, monkeypatch):
    if request.param == "pcr":
        from sproutgene.ui.pcr_dialog import PCRDialog, PCRWorker
        worker_type = PCRWorker
        owner = PCRDialog(template_seq="ATGC" * 30)
        owner._primer_f_input.setText("ATGCATGCATGCATGC")
        owner._primer_r_input.setText("GCATGCATGCATGCAT")
        start = owner._start
    elif request.param == "fish":
        from sproutgene.core.design_workspace import FishTarget
        from sproutgene.ui.fish_design_dialog import FishDesignDialog, FishDesignWorker
        worker_type = FishDesignWorker
        rng = random.Random(926)
        target = FishTarget.from_input("".join(rng.choice("ACGU") for _ in range(100)),
                     name="synthetic native exit fixture", source_kind="pasted_rna", representation="rna_u",
                     transcript_id="exit.1")
        owner = FishDesignDialog([target], current_context=lambda: 1)
        start = owner.start
    elif request.param == "codon":
        from sproutgene.ui.codon_result_dialog import CodonResultDialog, CodonWorker
        worker_type = CodonWorker
        record = SeqRecord(Seq("ATGGCTGAATAA"), id="native-exit", name="native-exit",
                           features=[SeqFeature(FeatureLocation(0, 12, strand=1), type="CDS")],
                           annotations={"molecule_type": "DNA", "topology": "linear"})
        owner = CodonResultDialog(record)
        start = owner._run
    elif request.param == "assembly":
        from sproutgene.ui.assembly_result_dialog import AssemblyResultDialog, AssemblyWorker
        worker_type = AssemblyWorker
        owner = AssemblyResultDialog(mode="ligation")
        owner._seq_input.setPlainText("ATGCATGC\n\nTTGCAAGT")
        start = owner._start
    else:
        from sproutgene.ui.llm_design_panel import LLMDesignDialog, LLMWorker
        from sproutgene.llm import engine as engine_module
        worker_type = LLMWorker

        class OfflineEngine:
            backend, model, _api_key = "ollama", "offline-test", None

            def __init__(self, **kwargs):
                pass

            def generate_cloning_plan(self, *args):
                raise AssertionError("The lifecycle test must not call an external API")

        monkeypatch.setattr(engine_module, "LLMEngine", OfflineEngine)
        owner = LLMDesignDialog()
        owner._backend_combo.setCurrentText("ollama")
        owner._query_input.setPlainText("offline lifecycle fixture")
        start = owner._run
    entered, release = threading.Event(), threading.Event()
    emit_result = [False]
    accepted = []
    accept_method = ("_accept_results" if request.param == "fish" else
                     "_on_plan_received" if request.param == "llm" else "_apply_report")
    monkeypatch.setattr(owner, accept_method, lambda *args: accepted.append(args))

    def run(worker):
        entered.set()
        assert release.wait(5), "Test failed to release its synthetic computation"
        if emit_result[0]:
            if request.param == "fish":
                worker.result_ready.emit(object(), object(), object())
            elif request.param == "llm":
                worker.plan_ready.emit({"offline": True})
            else:
                worker.result_ready.emit(object())

    monkeypatch.setattr(worker_type, "run", run)
    yield dict(owner=owner, start=start, entered=entered, release=release, kind=request.param,
               emit_result=emit_result, accepted=accepted)
    release.set()


def test_finished_does_not_allow_owner_deletion_until_native_exit(owner_task, stable_qapplication):
    task = owner_task
    owner = task["owner"]
    owner.show()
    task["start"]()
    assert task["entered"].wait(3)
    worker = owner._worker
    assert worker.parent() is owner, "A running native thread must have a retained GUI owner"
    native_entered, native_release = hold_native_thread_exit(worker)
    closed = QSignalSpy(owner.finished)
    try:
        task["release"].set()
        assert native_entered.wait(3)
        assert not worker.wait(0)
        owner.close()
        assert owner.isVisible() and closed.count() == 0
        ticks = []
        timer = QTimer()
        timer.setInterval(10)
        timer.timeout.connect(lambda: ticks.append(1))
        timer.start()
        _pump_until(stable_qapplication, lambda: len(ticks) >= 3)
        timer.stop()
        assert owner.isVisible() and closed.count() == 0
        assert Shiboken.isValid(worker) and not worker.wait(0)
    finally:
        native_release.set()
        task["release"].set()
    _pump_until(stable_qapplication, lambda: not owner.isVisible())
    assert closed.count() == 1
    assert not Shiboken.isValid(worker) or worker.wait(0)
    owner.deleteLater()
    stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert not Shiboken.isValid(owner) and not Shiboken.isValid(worker)


def test_cancel_after_native_exit_before_gui_delivery_rejects_queued_result(owner_task, stable_qapplication):
    task = owner_task
    owner = task["owner"]
    task["emit_result"][0] = True
    task["start"]()
    assert task["entered"].wait(3)
    worker = owner._worker
    task["release"].set()
    assert worker.wait(3000)  # No GUI event dispatch until explicit cancellation.
    assert not task["accepted"]
    if task["kind"] == "llm":
        owner.reject()
        completed = lambda: owner._worker is None
    else:
        owner.cancel()
        completed = lambda: worker._ui_completed
    _pump_until(stable_qapplication, completed)
    assert not task["accepted"], "A result emitted before cancel must still be rejected at GUI delivery"
    assert not Shiboken.isValid(worker) or worker.wait(0)
    owner.close()
    owner.deleteLater()
    stable_qapplication.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
