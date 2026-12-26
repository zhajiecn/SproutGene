"""LLM 辅助克隆设计对话框

Phase 4: 自然语言 → 克隆方案 UI
"""
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel,
    QTextEdit, QPushButton, QDialogButtonBox,
    QMessageBox, QComboBox, QLineEdit, QGroupBox,
    QTabWidget, QWidget,
)
from PySide6.QtCore import Qt, QThread, QTimer, Signal, Slot


class LLMWorker(QThread):
    """后台 LLM 调用线程"""
    plan_ready = Signal(object)
    error = Signal(str)

    def __init__(self, engine, user_query: str, context: dict, parent=None):
        super().__init__(parent)
        self._engine = engine
        self._query = user_query
        self._context = context

    def run(self):
        try:
            plan = self._engine.generate_cloning_plan(
                self._query, self._context
            )
            self.plan_ready.emit(plan)
        except Exception as e:
            self.error.emit(str(e))


class LLMDesignDialog(QDialog):
    """LLM 辅助克隆设计"""

    def __init__(self, parent=None, plasmid_context: dict = None,
                 enzyme_data: list = None, record=None):
        super().__init__(parent)

        self._context = plasmid_context or {}
        self._enzyme_data = enzyme_data or []
        self._record = record

        self.setWindowTitle("AI 克隆设计")
        self.setMinimumSize(600, 500)

        layout = QVBoxLayout()
        layout.setSpacing(8)

        # 配置区
        config_group = QGroupBox("LLM 配置")
        config_layout = QHBoxLayout()
        config_layout.addWidget(QLabel("后端:"))
        self._backend_combo = QComboBox()
        self._backend_combo.addItems(["deepseek", "openai", "ollama"])
        self._backend_combo.currentTextChanged.connect(self._on_backend_changed)
        config_layout.addWidget(self._backend_combo)

        config_layout.addWidget(QLabel("API Key:"))
        self._api_key_input = QLineEdit()
        self._api_key_input.setEchoMode(QLineEdit.EchoMode.Password)
        self._api_key_input.setPlaceholderText("可选（使用环境变量）")
        config_layout.addWidget(self._api_key_input)

        config_group.setLayout(config_layout)
        layout.addWidget(config_group)

        # 当前质粒信息
        if plasmid_context:
            info_text = (f"当前质粒: {plasmid_context.get('plasmid_name', 'N/A')} "
                         f"({plasmid_context.get('plasmid_length', 0):,} bp, "
                         f"{plasmid_context.get('feature_count', 0)} 个特征)")
            info_label = QLabel(info_text)
            info_label.setStyleSheet("color: #666; font-size: 11px;")
            layout.addWidget(info_label)

        # 输入区
        layout.addWidget(QLabel("描述你的克隆需求:"))
        self._query_input = QTextEdit()
        self._query_input.setPlaceholderText(
            "例如:\n"
            "• 在 BamHI/XhoI 位点插入人源 TP53 CDS\n"
            "• 用 Gibson Assembly 将 GFP 替换为 mCherry\n"
            "• 设计 Golden Gate 组装方案连接 3 个片段"
        )
        self._query_input.setMaximumHeight(100)
        layout.addWidget(self._query_input)

        # 按钮
        btn_layout = QHBoxLayout()
        self._run_btn = QPushButton("生成方案")
        self._run_btn.setStyleSheet("font-weight: bold; background: #d4edda;")
        self._run_btn.clicked.connect(self._run)
        btn_layout.addStretch()
        btn_layout.addWidget(self._run_btn)
        layout.addLayout(btn_layout)

        # 结果区
        layout.addWidget(QLabel("生成的方案:"))
        self._result_view = QTextEdit()
        self._result_view.setReadOnly(True)
        layout.addWidget(self._result_view, 1)

        # 关闭
        button_box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        button_box.rejected.connect(self.reject)
        layout.addWidget(button_box)

        self.setLayout(layout)
        self._worker = None
        self._closing = False
        self._pending_done = None
        self._privacy_acknowledged = False

    def _on_backend_changed(self, backend: str):
        # Consent to one provider is not consent to a different destination.
        self._privacy_acknowledged = False
        # A manually entered credential belongs to the provider it was entered for.
        self._api_key_input.clear()
        if backend == "ollama":
            self._api_key_input.setEnabled(False)
            self._api_key_input.setPlaceholderText("Ollama 无需 API Key")
        else:
            self._api_key_input.setEnabled(True)
            self._api_key_input.setPlaceholderText("可选（使用环境变量）")

    source_valid = staticmethod(lambda: True)

    def _run(self):
        if not self.source_valid():
            self._on_error("来源已变化，请在原文档中重新打开设计窗口")
            return
        if self._worker is not None or self._closing:
            return
        query = self._query_input.toPlainText().strip()
        if not query:
            QMessageBox.warning(self, "提示", "请输入克隆需求描述")
            return

        backend = self._backend_combo.currentText()
        api_key = self._api_key_input.text().strip() or None

        if backend != "ollama" and not self._privacy_acknowledged:
            answer = QMessageBox.question(
                self, "数据外发提示",
                "当前质粒的名称、特征、酶切位点等信息将发送至 "
                f"{backend} 的第三方 API 服务器用于生成方案。\n\n"
                "请确认你了解并接受该数据外发行为。",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
            self._privacy_acknowledged = True

        try:
            from sproutgene.llm.engine import LLMEngine
            engine = LLMEngine(backend=backend, api_key=api_key)
        except Exception as e:
            QMessageBox.warning(self, "配置错误", str(e))
            return

        # 显示诊断信息（不回显 API Key 内容）
        key_source = "手动输入" if api_key else (
            "环境变量" if engine._api_key else "未设置"
        )

        self._run_btn.setEnabled(False)
        self._run_btn.setText("生成中...")
        self._result_view.setStyleSheet("")
        self._result_view.setPlainText(
            f"正在调用 {engine.backend} / {engine.model} ...\n"
            f"API Key 来源: {key_source}"
        )

        self._worker = LLMWorker(engine, query, self._context, self)
        self._worker.plan_ready.connect(self._worker_plan_received)
        self._worker.error.connect(self._worker_error)
        self._worker.finished.connect(self._worker_finished)
        self._worker.start()

    @Slot(object)
    def _worker_plan_received(self, plan):
        if self._worker is not None and self.sender() is self._worker and not self._closing:
            self._on_plan_received(plan)

    @Slot(str)
    def _worker_error(self, message):
        if self._worker is not None and self.sender() is self._worker and not self._closing:
            self._on_error(message)

    @Slot()
    def _worker_finished(self):
        worker = self.sender()
        if worker is not None and worker is self._worker:
            self._finalize_worker(worker)

    def _finalize_worker(self, worker):
        if worker is not self._worker:
            return
        if not worker.wait(0):
            QTimer.singleShot(1, self, lambda w=worker: self._finalize_worker(w))
            return
        self._worker = None
        worker.deleteLater()
        self._run_btn.setEnabled(not self._closing)
        self._run_btn.setText("生成方案")
        if self._closing:
            super().done(self._pending_done if self._pending_done is not None else QDialog.DialogCode.Rejected)

    def _on_plan_received(self, plan: dict):
        if not self.source_valid():
            self._on_error("来源已变化，方案未执行")
            return
        try:
            from sproutgene.llm.validator import validate_plan
            status, issues = validate_plan(plan, self._context)

            if status == "invalid":
                result = {
                    "success": False,
                    "message": "方案未执行：请先修正下方列出的无效条件。",
                }
            else:
                from sproutgene.llm.executor import execute_plan
                result = execute_plan(plan, self._record, self._enzyme_data or [])

            lines = []
            if plan.get("description"):
                lines.append(f"📋 {plan['description']}")
            lines.append("")
            lines.append(result.get("message", "无法生成具体方案"))
            lines.append("")

            if plan.get("notes"):
                lines.append(f"💡 {plan['notes']}")
            if plan.get("product_name"):
                lines.append(f"建议产物名: {plan['product_name']}")

            if issues:
                lines.append("")
                lines.append("⚠ 警告:")
                for w in issues:
                    lines.append(f"  • {w}")

            if status == "invalid" or not result.get("success"):
                self._result_view.setStyleSheet(
                    "color: #856404; background: #fff3cd;")
            elif status == "valid":
                self._result_view.setStyleSheet(
                    "color: #155724; background: #d4edda;")
            else:
                self._result_view.setStyleSheet(
                    "color: #856404; background: #fff3cd;")

            self._result_view.setPlainText("\n".join(lines))
        except Exception as e:
            import traceback
            self._result_view.setStyleSheet(
                "color: #721c24; background: #f8d7da;")
            self._result_view.setPlainText(
                f"❌ 方案处理失败:\n{e}\n\n"
                f"LLM 原始响应:\n{str(plan)[:500]}"
            )

    def _on_error(self, error_msg: str):
        self._result_view.setStyleSheet("color: #721c24; background: #f8d7da;")
        self._result_view.setPlainText(f"❌ 错误:\n{error_msg}")

    def done(self, result):
        if self._worker is not None:
            self._closing = True
            self._pending_done = result
            self._run_btn.setEnabled(False)
            self._result_view.setPlainText("正在等待 AI 请求安全结束；结束后关闭窗口，不接收晚到方案。")
            self._finalize_worker(self._worker)
            return
        super().done(result)

    def reject(self):
        self.done(QDialog.DialogCode.Rejected)

    def closeEvent(self, event):
        if self._worker is not None:
            self.done(QDialog.DialogCode.Rejected)
            event.ignore()
            return
        super().closeEvent(event)
