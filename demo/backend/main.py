"""Serve the DGQT frontend and one bounded NESTRA job per Uvicorn worker."""
import asyncio
import json
import math
import os
import re
import signal
import tempfile
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import anyio
from fastapi import FastAPI, HTTPException
from fastapi.exceptions import RequestValidationError
from fastapi.responses import JSONResponse, StreamingResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(os.environ.get("NESTRA_BIN_DIR", ROOT.parent / "bin")).resolve()
WINDOWS = os.name == "nt"
OUTPUT_MB = int(os.environ.get("NESTRA_OUTPUT_MB", "4"))
if not 1 <= OUTPUT_MB <= 16:
    raise RuntimeError("NESTRA_OUTPUT_MB must be between 1 and 16")
OUTPUT_BYTES = OUTPUT_MB * 1024**2
BODY_BYTES = OUTPUT_BYTES + 1024**2
COMPETITION_SECONDS = int(os.environ.get("NESTRA_COMPETITION_SECONDS", "25"))
if not 5 <= COMPETITION_SECONDS <= 100:
    raise RuntimeError("NESTRA_COMPETITION_SECONDS must be between 5 and 100")
WORKER_MB = int(os.environ.get("NESTRA_WORKER_MEMORY_MB", "320"))
if not 64 <= WORKER_MB <= 2048:
    raise RuntimeError("NESTRA_WORKER_MEMORY_MB must be between 64 and 2048")
SAMPLES = ROOT / "datasets" / "synthetic"
ENGINES = {"dgqt": "dgqt_orig", "hkt": "hkt_orig", "it": "it_safe"}
app = FastAPI(title="NESTRA Ultimate")
slot = asyncio.Lock()


class BoundedBody:
    def __init__(self, app):
        self.app = app
        self.readers = 0

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http" or scope["method"] != "POST":
            return await self.app(scope, receive, send)
        limit = BODY_BYTES if scope["path"] == "/api/validate" else 1024**2
        length = dict(scope["headers"]).get(b"content-length", b"0")
        if not length.isdigit() or len(length) > 10 or int(length) > limit:
            return await JSONResponse({"detail": "Request JSON exceeds the size limit."}, 413)(scope, receive, send)
        if self.readers >= 2:
            return await JSONResponse({"detail": "Too many concurrent request uploads."}, 429)(scope, receive, send)
        self.readers += 1
        body = bytearray()
        try:
            async with asyncio.timeout(10):
                while True:
                    message = await receive()
                    if message["type"] == "http.disconnect":
                        return
                    chunk = message.get("body", b"")
                    if len(body) + len(chunk) > limit:
                        return await JSONResponse({"detail": "Request JSON exceeds the size limit."}, 413)(scope, receive, send)
                    body.extend(chunk)
                    if not message.get("more_body"):
                        break
        except TimeoutError:
            return await JSONResponse({"detail": "Request upload timed out."}, 408)(scope, receive, send)
        finally:
            self.readers -= 1

        async def replay():
            nonlocal body
            if body is not None:
                payload, body = bytes(body), None
                return {"type": "http.request", "body": payload}
            return await receive()

        return await self.app(scope, replay, send)


app.add_middleware(BoundedBody)


@app.exception_handler(RequestValidationError)
async def bad_request(_request, error):
    first = error.errors()[0]
    location = ".".join(map(str, first["loc"]))
    return JSONResponse({"detail": f"Invalid request at {location[:160]}: {first['msg'][:240]}"}, 422)


def executable(name):
    return BIN / (name + (".exe" if WINDOWS else ""))


def available(name):
    path = executable(name)
    return path.is_file() and os.access(path, os.X_OK)


class SolveRequest(BaseModel):
    input_data: dict
    mode: Literal["fast", "balanced", "competition", "custom"] = "fast"
    time_limit_sec: float | None = Field(default=None, ge=1, le=100, allow_inf_nan=False)
    clearance: float = 1.0001
    seed: int = 42


class ValidateRequest(BaseModel):
    input_data: dict
    output_data: dict


@dataclass
class Job:
    id: str
    proc: asyncio.subprocess.Process | None = None
    stopped: bool = False


active: Job | None = None


def encode(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def input_text(value):
    try:
        text = encode(value)
    except (ValueError, RecursionError) as error:
        raise HTTPException(422, "Use finite numbers and regular JSON objects in the input.") from error
    if len(text) > 1024**2:
        raise HTTPException(413, "Input JSON exceeds 1 MiB.")
    return text


def dimensions(instance, *, check_workload=True):
    length, width, pieces = (instance.get(key) for key in ("L", "W", "pieces"))
    if any(type(n) is not int or not 1 <= n <= 6000 for n in (length, width)):
        raise HTTPException(422, "Fabric dimensions must be integers between 1 and 6000 mm.")
    if length * width > 9_000_000:
        raise HTTPException(413, "Fabric exceeds the demo area limit of 9,000,000 mm².")
    if not isinstance(pieces, list) or not 1 <= len(pieces) <= 30:
        raise HTTPException(422, "Provide between 1 and 30 piece types.")
    ids = set()
    qty = vertices = 0
    area = 0.0
    for piece in pieces:
        if not isinstance(piece, dict):
            raise HTTPException(422, "Each piece must be an object.")
        name, count = piece.get("id"), piece.get("quantity")
        if not isinstance(name, str) or not 1 <= len(name) <= 128 or name in ids:
            raise HTTPException(422, "Piece IDs must be unique and 1 to 128 characters.")
        if type(count) is not int or not 1 <= count <= 40:
            raise HTTPException(422, "Invalid piece quantity.")
        ids.add(name)
        qty += count
        if ("radius" in piece) == ("vertices" in piece):
            raise HTTPException(422, "Provide either a circle radius or polygon vertices for each piece.")
        if "radius" in piece:
            radius = piece["radius"]
            if type(radius) is not int or not 1 <= radius <= 6000:
                raise HTTPException(422, "Invalid circle radius.")
            area += count * math.pi * radius**2
            vertices += count
        else:
            points = piece["vertices"]
            if not isinstance(points, list) or not 3 <= len(points) <= 256 or any(
                not isinstance(point, list) or len(point) != 2 or any(
                    type(v) not in (int, float) or not -1e6 <= v <= 1e6 for v in point
                ) for point in points
            ):
                raise HTTPException(422, "Polygons require 3 to 256 finite coordinate pairs.")
            ox, oy = points[0]
            signed = sum((a[0]-ox)*(b[1]-oy) - (a[1]-oy)*(b[0]-ox)
                         for a, b in zip(points, points[1:] + points[:1]))
            if signed <= 0 or any(a == b for a, b in zip(points, points[1:] + points[:1])):
                raise HTTPException(422, "Polygons must be counterclockwise, nondegenerate and have distinct adjacent vertices.")
            area += count * signed / 2
            vertices += count * len(points)
    if qty > 40:
        raise HTTPException(422, "At most 40 pieces per complete set.")
    fabric = length * width
    ratio = fabric / area if area > 0 else math.inf
    if not math.isfinite(ratio) or (check_workload and (ratio * qty > 12_000 or ratio * vertices > 120_000)):
        raise HTTPException(413, "Estimated inventory exceeds the hosted demo limit. Use the standalone solver.")
    return fabric, math.floor(ratio + 1e-9)


async def launch(name, *args, solver=False):
    return await asyncio.create_subprocess_exec(
        str(executable(name)), *map(str, args), stdin=asyncio.subprocess.DEVNULL,
        stdout=asyncio.subprocess.DEVNULL if solver else asyncio.subprocess.PIPE,
        stderr=asyncio.subprocess.PIPE if solver else asyncio.subprocess.DEVNULL,
        **({} if WINDOWS else {"start_new_session": True}),
    )


def terminate(proc, *, force=False):
    if proc and proc.returncode is None:
        try:
            if WINDOWS:
                proc.kill() if force else proc.terminate()
            else:
                os.killpg(proc.pid, signal.SIGKILL if force else signal.SIGTERM)
        except ProcessLookupError:
            pass


async def reap(proc):
    if proc is None or proc.returncode is not None:
        return
    terminate(proc)
    try:
        await asyncio.wait_for(proc.wait(), 1.3)
    except TimeoutError:
        terminate(proc, force=True)
        await proc.wait()


@app.get("/api/health")
def health():
    installed = [name for name, file in ENGINES.items() if available(file)]
    ready = len(installed) == 3 and available("nestra_ultimate") and available("nestra_validate")
    result = {"status": "ok" if ready else "unavailable", "solver_ready": ready, "engines_available": installed,
              "platform": "windows" if WINDOWS else "linux",
              "active_jobs": int(slot.locked()), "job_limit": 1, "threads": 1,
              "competition_seconds": COMPETITION_SECONDS, "worker_memory_mb": WORKER_MB,
              "max_output_bytes": OUTPUT_BYTES}
    return JSONResponse(result, 200 if ready else 503)


@app.get("/api/samples")
def samples():
    return {"synthetic": sorted(path.name for path in SAMPLES.glob("*.json")), "dev": [], "holdout": []}


@app.get("/api/samples/{group}/{name}")
def sample(group: str, name: str):
    if group == "synthetic" and re.fullmatch(r"[a-zA-Z0-9_-]+\.json", name):
        path = SAMPLES / name
        if path.is_file():
            return json.loads(path.read_bytes())
    raise HTTPException(404, "Sample not found.")


@app.get("/api/benchmarks")
def benchmarks():
    return {"summaries": [], "details": {}}


async def exact_check(input_path, output_path, fabric, upper):
    if output_path.stat().st_size > OUTPUT_BYTES:
        raise HTTPException(413, "Solver output exceeds the hosted demo limit.")
    proc = None
    try:
        with anyio.CancelScope(shield=True):
            proc = await launch("nestra_validate", input_path, output_path)
        stdout, _ = await asyncio.wait_for(proc.communicate(), timeout=2.5)
        result = json.loads(stdout)
        if "WA" not in result:
            raise ValueError("invalid validator report")
    except (OSError, ValueError, TimeoutError) as error:
        raise HTTPException(503, "Exact validation exceeded its resource limit or failed.") from error
    finally:
        with anyio.CancelScope(shield=True):
            await reap(proc)
    return {"valid": result["valid"], "num_sets": result["n"], "n_upper": upper,
            "waste_area": result["WA"], "fabric_area": fabric, "utilization": result["utilization"],
            "placement_count": result["placements"], "violations": [
                {"kind": "validation", "message": message} for message in result["errors"]
            ]}


@app.post("/api/validate")
async def validate(req: ValidateRequest):
    fabric, upper = dimensions(req.input_data, check_workload=False)
    source = input_text(req.input_data)
    if not available("nestra_validate"):
        raise HTTPException(503, "Exact validator is unavailable.")
    placements = req.output_data.get("placements")
    if isinstance(placements, list) and len(placements) > 12_000:
        raise HTTPException(413, "Too many placements for hosted validation.")
    try:
        text = encode(req.output_data)
    except ValueError as error:
        raise HTTPException(422, "Use finite numbers in the output JSON.") from error
    if len(text) > OUTPUT_BYTES:
        raise HTTPException(413, "Validation JSON exceeds the output size limit.")
    if slot.locked():
        raise HTTPException(429, "A solver or validation job is already running. Try again shortly.")
    async with slot:
        with tempfile.TemporaryDirectory(prefix="nestra-check-") as temp:
            input_path, output_path = Path(temp) / "input.json", Path(temp) / "output.json"
            input_path.write_text(source, encoding="utf-8")
            output_path.write_text(text, encoding="utf-8")
            return await exact_check(input_path, output_path, fabric, upper)


@app.post("/api/solve/{job_id}/stop")
async def stop_job(job_id: str):
    if active is None or active.id != job_id:
        raise HTTPException(404, "Job is no longer active.")
    if not active.stopped:
        active.stopped = True
        terminate(active.proc)
    return {"status": "stopping", "job_id": job_id}


def sse(event, **fields):
    return "data: " + encode({"event": event, **fields}) + "\n\n"


class SolverStream(StreamingResponse):
    async def __call__(self, scope, receive, send):
        try:
            await super().__call__(scope, receive, send)
        finally:
            with anyio.CancelScope(shield=True):
                await self.body_iterator.aclose()


@app.post("/api/solve/stream")
async def solve_stream(req: SolveRequest):
    fabric, upper = dimensions(req.input_data)
    source = input_text(req.input_data)
    if req.clearance != 1.0001 or req.seed != 42:
        raise HTTPException(422, "The hosted engine profiles use default clearance 1.0001 and seed 42.")
    if not all(available(name) for name in ["nestra_ultimate", "nestra_validate", *ENGINES.values()]):
        raise HTTPException(503, "The configured solver binaries are unavailable.")
    if slot.locked():
        raise HTTPException(429, "A solver or validation job is already running. Try again shortly.")
    mode_limit = {"fast": 3, "balanced": 12, "competition": COMPETITION_SECONDS,
                  "custom": COMPETITION_SECONDS}[req.mode]
    budget = req.time_limit_sec if req.time_limit_sec is not None else (min(10, mode_limit) if req.mode == "custom" else mode_limit)
    if budget > mode_limit:
        raise HTTPException(422, f"{req.mode.upper()} is limited to {mode_limit} seconds on this instance.")
    profile = {"fast": "DGQT", "balanced": "HKT with geometry-aware fallback", "competition": "adaptive portfolio",
               "custom": "DGQT"}[req.mode]
    engine_args = ["--engine", "dgqt"] if req.mode in ("fast", "custom") else (
        ["--engine", "portfolio"] if req.mode == "competition" else []
    )

    async def events():
        global active
        if slot.locked():
            yield sse("error", message="A solver or validation job is already running.")
            return
        async with slot:
            job = Job(uuid.uuid4().hex)
            active = job
            engines = []
            try:
                with tempfile.TemporaryDirectory(prefix="nestra-solve-") as temp:
                    input_path, output_path = Path(temp) / "input.json", Path(temp) / "output.json"
                    input_path.write_text(source, encoding="utf-8")
                    output_path.write_text('{"placements":[]}', encoding="utf-8")
                    try:
                        with anyio.CancelScope(shield=True):
                            job.proc = await launch("nestra_ultimate", input_path, output_path,
                                                    "--time", str(budget), *engine_args, solver=True)
                        yield sse("job", job_id=job.id, mode=req.mode, profile=profile, seconds=budget)
                        started = asyncio.get_running_loop().time()
                        async with asyncio.timeout_at(started + budget + 1.5):
                            assert job.proc.stderr is not None
                            while line := await job.proc.stderr.readline():
                                if line.startswith(b"{"):
                                    event = json.loads(line)
                                    if event.get("event") == "engine":
                                        engines.append(event["engine"])
                                    yield "data: " + encode(event) + "\n\n"
                                elif WINDOWS and (match := re.match(rb"engine=(\w+) status=(\w+)", line)):
                                    engine = match[1].decode()
                                    engines.append(engine)
                                    yield sse("progress", strategy=engine, elapsed_sec=asyncio.get_running_loop().time() - started)
                            code = await job.proc.wait()
                        if code and not job.stopped:
                            yield sse("error", message="The solver failed or reached a memory, output or time limit.",
                                      engines_run=list(dict.fromkeys(engines)))
                            return
                        validation = await exact_check(input_path, output_path, fabric, upper)
                        if not validation["valid"]:
                            yield sse("error", message="The solver did not return a valid layout.")
                            return
                        output = json.loads(output_path.read_bytes())
                        yield sse("final", job_id=job.id, stopped=job.stopped, output=output, validation=validation,
                                  engines_run=list(dict.fromkeys(engines)))
                    except (OSError, TimeoutError, ValueError, HTTPException) as error:
                        message = error.detail if isinstance(error, HTTPException) else "Solver execution exceeded a resource limit or failed."
                        yield sse("error", message=message)
                    finally:
                        with anyio.CancelScope(shield=True):
                            await reap(job.proc)
            finally:
                active = None

    return SolverStream(events(), media_type="text/event-stream",
                        headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})


if (ROOT / "frontend" / "dist").is_dir():
    app.mount("/", StaticFiles(directory=ROOT / "frontend" / "dist", html=True), name="frontend")
