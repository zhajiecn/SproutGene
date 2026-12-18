"""Local-only regression for provider consent and credential-free 401 errors."""
from __future__ import annotations

import traceback

import httpx
import pytest
from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QMessageBox

from sproutgene.llm import engine as engine_module
from sproutgene.ui import llm_design_panel as panel_module


@pytest.fixture
def offline_dialog(monkeypatch, stable_qapplication):
    engines, requests, confirmations = [], [], []
    answers = []

    class OfflineEngine:
        model = "cm5-offline-fixture"
        _api_key = ""  # Explicitly never read an environment variable.

        def __init__(self, backend, api_key):
            self.backend = backend
            self._api_key = api_key
            engines.append(backend)

    class OfflineWorker(QObject):
        plan_ready = Signal(object)
        error = Signal(str)
        finished = Signal()

        def __init__(self, engine, query, context, parent):
            super().__init__(parent)
            self.engine, self.query, self.context = engine, query, context

        def start(self):
            requests.append((self.engine.backend, self.query, self.engine._api_key))

        def wait(self, timeout):
            assert timeout == 0
            return True

    def confirm(parent, title, message, buttons, default):
        assert title == "数据外发提示"
        assert default == QMessageBox.StandardButton.No
        assert buttons == (QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No)
        confirmations.append(message)
        assert answers, "Unexpected confirmation dialog"
        return answers.pop(0)

    monkeypatch.setattr(engine_module, "LLMEngine", OfflineEngine)
    monkeypatch.setattr(panel_module, "LLMWorker", OfflineWorker)
    monkeypatch.setattr(QMessageBox, "question", confirm)
    dialog = panel_module.LLMDesignDialog()
    dialog._query_input.setPlainText("CM5 synthetic non-sensitive query")
    yield dialog, engines, requests, confirmations, answers
    assert not answers, "Expected confirmation was not requested"
    if dialog._worker is not None:
        dialog._worker.finished.emit()
    dialog.close()
    dialog.deleteLater()
    stable_qapplication.processEvents()


def _finish(dialog):
    assert dialog._worker is not None
    dialog._worker.finished.emit()
    assert dialog._worker is None


def test_open_and_backend_change_do_not_request_or_create_client(offline_dialog):
    dialog, engines, requests, confirmations, _ = offline_dialog
    assert dialog._backend_combo.currentText() == "deepseek"
    for backend in ("openai", "ollama", "deepseek"):
        dialog._backend_combo.setCurrentText(backend)
    assert not engines and not requests and not confirmations


def test_changed_remote_destination_requires_new_confirmation(offline_dialog):
    dialog, engines, requests, confirmations, answers = offline_dialog
    answers.extend([QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Yes])
    dialog._run()
    assert dialog._privacy_acknowledged
    _finish(dialog)
    dialog._backend_combo.setCurrentText("openai")
    assert not dialog._privacy_acknowledged
    dialog._run()
    assert engines == ["deepseek", "openai"]
    assert [r[0] for r in requests] == engines
    assert len(confirmations) == 2
    assert "deepseek" in confirmations[0] and "openai" not in confirmations[0]
    assert "openai" in confirmations[1] and "deepseek" not in confirmations[1]


def test_refusing_changed_destination_prevents_new_client_and_worker(offline_dialog):
    dialog, engines, requests, confirmations, answers = offline_dialog
    answers.extend([QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.No])
    dialog._run()
    _finish(dialog)
    dialog._backend_combo.setCurrentText("openai")
    dialog._run()
    assert dialog._worker is None
    assert not dialog._privacy_acknowledged
    assert engines == ["deepseek"] and len(requests) == 1
    assert len(confirmations) == 2 and "openai" in confirmations[-1]


def test_same_provider_followup_retains_accepted_destination(offline_dialog):
    dialog, engines, requests, confirmations, answers = offline_dialog
    answers.append(QMessageBox.StandardButton.Yes)
    dialog._api_key_input.setText("synthetic-same-provider-key")
    dialog._run()
    _finish(dialog)
    dialog._run()
    assert engines == ["deepseek", "deepseek"]
    assert len(requests) == 2 and len(confirmations) == 1
    assert [r[2] for r in requests] == ["synthetic-same-provider-key"] * 2


@pytest.mark.parametrize("original,destination", [
    ("deepseek", "openai"), ("openai", "deepseek"), ("deepseek", "ollama"),
])
def test_changing_backend_clears_old_manual_credential_before_request(offline_dialog, original, destination):
    dialog, engines, requests, confirmations, answers = offline_dialog
    dialog._backend_combo.setCurrentText(original)
    dialog._api_key_input.setText("synthetic-only-for-old-provider")
    dialog._privacy_acknowledged = True
    dialog._backend_combo.setCurrentText(destination)
    assert dialog._api_key_input.text() == ""
    assert not dialog._privacy_acknowledged
    assert not engines and not requests
    if destination != "ollama":
        answers.append(QMessageBox.StandardButton.Yes)
    dialog._run()
    assert engines == [destination] and requests[0][2] is None
    assert len(confirmations) == (0 if destination == "ollama" else 1)


def test_local_provider_and_return_to_remote_reset_destination(offline_dialog):
    dialog, engines, requests, confirmations, answers = offline_dialog
    answers.extend([QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Yes])
    dialog._run()
    _finish(dialog)
    dialog._backend_combo.setCurrentText("ollama")
    assert not dialog._privacy_acknowledged
    assert not dialog._api_key_input.isEnabled()
    dialog._run()
    assert len(confirmations) == 1
    _finish(dialog)
    dialog._backend_combo.setCurrentText("deepseek")
    assert dialog._api_key_input.isEnabled()
    assert not dialog._privacy_acknowledged
    dialog._run()
    assert engines == ["deepseek", "ollama", "deepseek"]
    assert len(requests) == 3 and len(confirmations) == 2


@pytest.mark.parametrize("backend", ["deepseek", "openai"])
@pytest.mark.parametrize("key", ["SYNTHETIC-CM5-LONG-CREDENTIAL-Q91Z", "short-fixture", ""])
@pytest.mark.parametrize("json_body", [True, False])
def test_401_hides_all_credential_and_provider_text(monkeypatch, backend, key, json_body):
    detail = f"SERVER-PRIVATE-ECHO {key} {key[:8]} {key[-4:]}"
    response_args = {"json": {"error": {"message": detail}}} if json_body else {"text": detail}
    response = httpx.Response(401, request=httpx.Request("POST", engine_module.BACKENDS[backend]["url"]),
                              **response_args)
    captured = []

    class OfflineClient:
        def __init__(self, timeout):
            assert timeout == 30.0

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def post(self, url, *, json, headers):
            captured.append((url, json, headers))
            return response

    monkeypatch.setattr(httpx, "Client", OfflineClient)
    engine = engine_module.LLMEngine(backend, api_key=key)
    with pytest.raises(ValueError) as raised:
        engine.chat("SYNTHETIC-CM5-INPUT")
    message = str(raised.value)
    assert "401" in message and f"后端: {backend}" in message
    assert "SERVER-PRIVATE-ECHO" not in message and "SYNTHETIC-CM5-INPUT" not in message
    assert "API Key:" not in message
    if key:
        assert key not in message and key[:8] not in message and key[-4:] not in message
    assert len(captured) == 1 and captured[0][0] == engine_module.BACKENDS[backend]["url"]
    assert captured[0][1]["messages"] == [{"role": "user", "content": "SYNTHETIC-CM5-INPUT"}]
    assert captured[0][2].get("Authorization") == (f"Bearer {key}" if key else None)
    # A normally formatted traceback must not revive the provider's response body.
    trace = "".join(traceback.format_exception(raised.type, raised.value, raised.tb))
    assert "SERVER-PRIVATE-ECHO" not in trace
    assert raised.value.__suppress_context__


def test_success_payload_and_response_are_unchanged(monkeypatch):
    response = httpx.Response(200, request=httpx.Request("POST", "https://example.invalid"),
                             json={"choices": [{"message": {"content": "synthetic result"}}]})
    captured = []

    class OfflineClient:
        def __init__(self, timeout):
            assert timeout == 30.0

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def post(self, url, *, json, headers):
            captured.append((url, json, headers))
            return response

    monkeypatch.setattr(httpx, "Client", OfflineClient)
    engine = engine_module.LLMEngine("openai", api_key="synthetic-secret")
    assert engine.chat("synthetic query", "synthetic instruction") == "synthetic result"
    assert captured == [(engine_module.BACKENDS["openai"]["url"], {
        "model": "gpt-4o-mini", "messages": [
            {"role": "system", "content": "synthetic instruction"},
            {"role": "user", "content": "synthetic query"}],
        "temperature": .1, "max_tokens": 512, "stream": False},
        {"Content-Type": "application/json", "Authorization": "Bearer synthetic-secret"})]
