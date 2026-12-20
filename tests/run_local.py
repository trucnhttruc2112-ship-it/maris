"""Run HTTP smoke tests against a temporary local Uvicorn server."""
import os
import runpy
import sys
import threading
from pathlib import Path

import uvicorn

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "demo"))
port = int(os.environ.get("NESTRA_TEST_PORT", "8766"))
server = uvicorn.Server(uvicorn.Config("backend.main:app", host="127.0.0.1", port=port, log_level="warning"))
thread = threading.Thread(target=server.run, daemon=True)
thread.start()
try:
    sys.argv = [str(root / "tests/smoke_http.py"), f"http://127.0.0.1:{port}"]
    runpy.run_path(sys.argv[0], run_name="__main__")
finally:
    server.should_exit = True
    thread.join(5)
