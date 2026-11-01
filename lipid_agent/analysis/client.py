"""The desktop and MCP connect to the same locally supervised science service."""
from __future__ import annotations
import json
import os
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError

from ..config import Settings

class ScienceClient:
    def __init__(self, endpoint=None):
        self.endpoint = Path(endpoint or os.environ.get("LIPID_SERVICE_ENDPOINT", Settings.from_env().analysis_root / "service.json"))

    def call(self, method, **params):
        if not self.endpoint.is_file(): raise RuntimeError("本地科学服务尚未启动，请先打开 LipidExplorer 桌面工作区。")
        data = json.loads(self.endpoint.read_text(encoding="utf8"))
        url = data["url"]
        if not url.startswith("http://127.0.0.1:"): raise ValueError("science service must be local")
        request = Request(url + "/rpc", data=json.dumps({"method": method, "params": params}, ensure_ascii=False, allow_nan=False).encode(),
            headers={"Authorization": "Bearer " + data["token"], "Content-Type": "application/json"})
        try:
            with urlopen(request, timeout=120) as response: result = json.load(response)
        except HTTPError as exc:
            error = json.load(exc).get("error", {}); raise ValueError(error.get("message", "scientific operation failed")) from None
        return result["result"]
