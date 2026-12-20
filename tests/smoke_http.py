"""Run against a running container or a local Uvicorn process."""
import json
import re
import sys
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

BASE = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:10000"
FIXTURES = Path(__file__).parent / "fixtures"
garment = json.loads((FIXTURES / "garment.json").read_bytes())
exact = json.loads((FIXTURES / "exact.json").read_bytes())


def request(path, data=None, *, raw=None, timeout=110):
    payload = json.dumps(data).encode() if data is not None else raw
    return urlopen(Request(BASE + path, data=payload, headers={"Content-Type": "application/json"}), timeout=timeout)


def read(path, data=None, *, timeout=110):
    with request(path, data, timeout=timeout) as res:
        return json.load(res)


def events(stream):
    for line in stream:
        if line.startswith(b"data: "):
            yield json.loads(line[6:])


def solve(instance, mode):
    with request("/api/solve/stream", {"input_data": instance, "mode": mode}) as stream:
        timeline = list(events(stream))
    assert timeline[0]["event"] == "job", timeline
    assert any(row["event"] in {"progress", "start", "improvement"} for row in timeline), timeline
    end = timeline[-1]
    assert end["event"] == "final" and end["validation"]["valid"], timeline
    check = read("/api/validate", {"input_data": instance, "output_data": end["output"]})
    assert check["valid"] and check["num_sets"] == end["validation"]["num_sets"] > 0, check
    print(mode, check["num_sets"], end["engines_run"], flush=True)
    return end


def status(expected, path, data=None, *, raw=None):
    try:
        with request(path, data, raw=raw):
            raise AssertionError(f"{path} did not return {expected}")
    except HTTPError as error:
        assert error.code == expected, error.read()


def idle():
    for _ in range(40):
        if not read("/api/health")["active_jobs"]:
            return
        time.sleep(.1)
    raise AssertionError("Worker slot was not released")


def wait_for_health():
    deadline = time.monotonic() + 60
    while True:
        try:
            return read("/api/health", timeout=2)
        except HTTPError as error:
            if error.code != 503:
                raise
            with error:
                detail = error.read(2048).decode(errors="replace")
            failure = f"HTTP 503: {detail}"
        except (URLError, ConnectionError, TimeoutError) as error:
            failure = f"{type(error).__name__}: {error}"
        if time.monotonic() >= deadline:
            raise RuntimeError(f"{BASE}/api/health was not ready within 60 s. Last failure: {failure}")
        time.sleep(1)


health = wait_for_health()
assert health["solver_ready"] and sorted(health["engines_available"]) == ["dgqt", "hkt", "it"]
assert health["job_limit"] == health["threads"] == 1
with request("/") as response:
    asset = re.search(rb'src="(/assets/[^\"]+\.js)"', response.read()).group(1).decode()
with request(asset) as response:
    assert "javascript" in response.headers["Content-Type"]
assert "syn_06_exact_fit_tight.json" in read("/api/samples")["synthetic"]

assert solve(garment, "fast")["engines_run"] == ["dgqt"]
assert solve(garment, "balanced")["engines_run"][0] == "hkt"
end = solve(exact, "competition")
assert end["engines_run"] == ["dgqt"] and end["validation"]["num_sets"] == 1
assert end["validation"]["waste_area"] == 100
if health["platform"] == "linux":
    with request("/api/solve/stream", {"input_data": garment, "mode": "competition"}) as stream:
        timeline = list(events(stream))
    final = timeline[-1]
    assert final["event"] == "final" and final["validation"]["valid"] and final["validation"]["num_sets"] > 0, timeline
    assert set(final["engines_run"]) == {"dgqt", "hkt", "it"}, final
    assert any(row["event"] == "progress" and row.get("elapsed_sec", 0) > 0 for row in timeline), timeline
overlap = end["output"]
overlap["placements"][1]["vertices"] = overlap["placements"][0]["vertices"]
assert not read("/api/validate", {"input_data": exact, "output_data": overlap})["valid"]

status(413, "/api/solve/stream", raw=b"x" * (1024**2 + 1))
pin = {"L": 6000, "W": 1500, "pieces": [{"id": "pin", "radius": 1, "quantity": 1}]}
status(413, "/api/solve/stream", {"input_data": pin})

with request("/api/solve/stream", {"input_data": garment, "mode": "competition"}) as stream:
    timeline = events(stream)
    job = next(timeline)["job_id"]
    status(429, "/api/solve/stream", {"input_data": garment})
    assert read(f"/api/solve/{job}/stop", {})["status"] == "stopping"
    final = list(timeline)[-1]
    assert final["event"] == "final" and final["stopped"] and final["validation"]["valid"], final
idle()
with request("/api/solve/stream", {"input_data": garment, "mode": "competition"}) as stream:
    assert next(events(stream))["event"] == "job"
idle()
print("health, assets, FAST/BALANCED/COMPETITION, exact validation, limits, cancellation and disconnect passed")
