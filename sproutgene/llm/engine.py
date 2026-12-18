"""LLM 引擎 — 多后端 Prompt Engine

Phase 4: 支持 DeepSeek / OpenAI / Claude / Ollama
"""
import json
import httpx

from sproutgene.llm.prompts import SYSTEM_PROMPT, CONTEXT_TEMPLATE

# 默认后端配置
BACKENDS = {
    "deepseek": {
        "url": "https://api.deepseek.com/v1/chat/completions",
        "model": "deepseek-chat",
        "api_key_env": "DEEPSEEK_API_KEY",
    },
    "openai": {
        "url": "https://api.openai.com/v1/chat/completions",
        "model": "gpt-4o-mini",
        "api_key_env": "OPENAI_API_KEY",
    },
    "ollama": {
        "url": "http://localhost:11434/v1/chat/completions",
        "model": "llama3",
        "api_key_env": None,
    },
}


class LLMEngine:
    """多后端 LLM 引擎"""

    def __init__(self, backend: str = "deepseek", api_key: str = None,
                 model: str = None):
        if backend not in BACKENDS:
            raise ValueError(f"Unknown backend: {backend}. "
                             f"Available: {list(BACKENDS.keys())}")

        cfg = BACKENDS[backend]
        self._url = cfg["url"]
        self._model = model or cfg["model"]
        self._api_key = api_key

        if self._api_key is None and cfg["api_key_env"]:
            import os
            self._api_key = os.environ.get(cfg["api_key_env"], "")

        self._backend = backend

    @property
    def backend(self) -> str:
        return self._backend

    @property
    def model(self) -> str:
        return self._model

    def chat(self, user_message: str, system_prompt: str = None) -> str:
        """发送聊天请求，返回 LLM 响应文本"""
        messages = []
        if system_prompt:
            messages.append({"role": "system", "content": system_prompt})
        messages.append({"role": "user", "content": user_message})

        headers = {"Content-Type": "application/json"}
        if self._backend != "ollama" and self._api_key:
            headers["Authorization"] = f"Bearer {self._api_key}"

        payload = {
            "model": self._model,
            "messages": messages,
            "temperature": 0.1,
            "max_tokens": 512,
            "stream": False,
        }

        try:
            with httpx.Client(timeout=30.0) as client:
                response = client.post(self._url, json=payload, headers=headers)
                response.raise_for_status()
                data = response.json()
        except httpx.HTTPStatusError as e:
            if e.response.status_code == 401:
                # Do not echo credentials, even partially, or a provider response
                # that may itself contain credential or submitted-input text.
                raise ValueError(
                    f"API 认证失败 (401)。\n"
                    f"后端: {self._backend}\n"
                    "请检查 API Key 是否正确、有效，以及账户使用权限。"
                ) from None
            # 尝试解析错误响应体
            detail = ""
            try:
                err_body = e.response.json()
                detail = err_body.get("error", {}).get("message", "")
                if not detail:
                    detail = str(err_body.get("error", err_body))
            except Exception:
                detail = e.response.text[:300]

            if e.response.status_code == 402:
                raise ValueError(
                    f"DeepSeek 账户余额不足。\n{detail}\n"
                    f"请充值: https://platform.deepseek.com"
                ) from e
            else:
                raise ValueError(
                    f"API 请求失败 ({e.response.status_code})。\n"
                    f"后端: {self._backend} 模型: {self._model}\n"
                    f"详情: {detail if detail else str(e)}"
                ) from e
        except httpx.RequestError as e:
            raise ValueError(
                f"无法连接到 {self._backend} API。\n"
                f"请检查网络连接。\n"
                f"详情: {e}"
            ) from e

        return data["choices"][0]["message"]["content"]

    def generate_cloning_plan(self, user_query: str,
                              plasmid_context: dict) -> dict:
        """根据自然语言查询和质粒上下文生成克隆方案

        Parameters
        ----------
        user_query : str
            用户的自然语言描述
        plasmid_context : dict
            {"plasmid_name", "plasmid_length", "topology",
             "features_summary", "enzymes_summary"}

        Returns
        -------
        dict : 结构化克隆方案 (见 prompts.py schema)
        """
        context_text = CONTEXT_TEMPLATE.format(
            plasmid_name=plasmid_context.get("plasmid_name", "unknown"),
            plasmid_length=plasmid_context.get("plasmid_length", 0),
            topology=plasmid_context.get("topology", "circular"),
            feature_count=plasmid_context.get("feature_count", 0),
            features_summary=plasmid_context.get("features_summary", "(none)"),
            enzymes_summary=plasmid_context.get("enzymes_summary", "(none)"),
            user_query=user_query,
        )

        response = self.chat(context_text, system_prompt=SYSTEM_PROMPT)
        return self._parse_response(response)

    def _parse_response(self, text: str) -> dict:
        """从 LLM 响应中提取 JSON"""
        text = text.strip()
        if text.startswith("```"):
            lines = text.split("\n")
            lines = [l for l in lines if not l.startswith("```")]
            text = "\n".join(lines)
        try:
            plan = json.loads(text)
        except json.JSONDecodeError:
            import re
            match = re.search(r'\{.*\}', text, re.DOTALL)
            if match:
                plan = json.loads(match.group())
            else:
                raise ValueError(f"Failed to parse LLM response as JSON: {text[:200]}")

        if not isinstance(plan, dict):
            raise ValueError(
                f"LLM 响应不是 JSON 对象（实际类型: {type(plan).__name__}）"
            )

        # 检测 API 错误响应
        if "error" in plan:
            error_msg = plan["error"]
            if isinstance(error_msg, dict):
                error_msg = error_msg.get("message", str(error_msg))
            raise ValueError(f"LLM API error: {error_msg}")

        return plan
