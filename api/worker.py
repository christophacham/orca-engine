"""One isolated native process per operation, shared by slicing and validation."""

import asyncio
import json
import logging
import math
import os
import shutil
import time
import zipfile
from dataclasses import dataclass, field
from pathlib import Path, PureWindowsPath
from tempfile import TemporaryDirectory
from typing import Literal
from uuid import uuid4

from fastapi import HTTPException, UploadFile
from pydantic import BaseModel, Field

logger = logging.getLogger(__name__)


def positive_int(name: str, default: int) -> int:
    value = int(os.getenv(name, default))
    if value < 1:
        raise ValueError(f"{name} must be positive")
    return value


class Status(BaseModel):
    id: str = Field(default_factory=lambda: uuid4().hex)
    status: Literal["queued", "running", "completed", "failed"] = "queued"
    progress: int = 0
    stats: dict | None = None
    error: str | None = None


@dataclass
class Job:
    directory: TemporaryDirectory = field(default_factory=lambda: TemporaryDirectory(prefix="orca-"))
    info: Status = field(default_factory=Status)
    task: asyncio.Task | None = None
    finished: float | None = None
    downloads: int = 0

    @property
    def work(self) -> Path:
        return Path(self.directory.name) / "work"

    @property
    def output(self) -> Path:
        return Path(self.directory.name) / "output.gcode"


def parse_settings(raw: str) -> dict:
    def scalar(value):
        return isinstance(value, (str, bool, int)) or isinstance(value, float) and math.isfinite(value)

    try:
        settings = json.loads(raw)
        if isinstance(settings, dict) and all(
            all(map(scalar, value)) if isinstance(value, list) else scalar(value)
            for value in settings.values()
        ):
            if "post_process" in settings:
                raise HTTPException(422, "Post-processing scripts are disabled")
            return settings
    except (ValueError, RecursionError):
        pass
    raise HTTPException(422, "settings must be a JSON object of scalars or arrays of scalars")


def prepare_input(job: Job, file: UploadFile, settings: str | None, max_bytes: int) -> list[str]:
    ext = Path(file.filename or "").suffix.lower()
    if ext not in {".stl", ".obj", ".3mf"}:
        raise HTTPException(415, "Expected an STL, OBJ or 3MF file")
    if not file.size:
        raise HTTPException(422, "Empty model")
    if file.size > max_bytes:
        raise HTTPException(413, "Model exceeds upload limit")

    # Only the allowlisted extension is retained. The worker parses the model.
    job.work.mkdir()
    model = job.work / ("input" + ext)
    args = ["--input", str(model)]
    if settings is not None:
        config = model.with_name("settings.json")
        config.write_text(json.dumps(parse_settings(settings)), encoding="utf-8")
        args.extend(["--settings", str(config)])
    with model.open("wb") as target:
        shutil.copyfileobj(file.file, target)
    if ext == ".3mf":
        # The upload limit alone gives no bound on the decompressed project.
        try:
            with zipfile.ZipFile(model) as project:
                entries = project.infolist()
                if len(entries) > 16384 or sum(item.file_size for item in entries) > 16 * max_bytes:
                    raise HTTPException(413, "Expanded 3MF exceeds project limits")
                for item in entries:
                    path = PureWindowsPath(item.filename)
                    if path.anchor or ".." in path.parts or item.flag_bits & 1:
                        raise HTTPException(422, "Invalid or encrypted 3MF member")
        except (zipfile.BadZipFile, ValueError, NotImplementedError) as exc:
            raise HTTPException(422, "Invalid 3MF archive") from exc
    return args


async def read_output(stream: asyncio.StreamReader, progress: Status | None = None) -> bytes:
    # Drain both pipes even for noisy workers. Retain at most one bounded line.
    pending = last = b""
    while chunk := await stream.read(65536):
        *lines, pending = (pending + chunk).split(b"\n")
        pending = pending[-262144:]
        for line in lines:
            if not line.strip():
                continue
            last = line
            if progress is not None and line.startswith(b"{"):
                try:
                    event = json.loads(line)
                    value = event.get("progress") if isinstance(event, dict) else None
                    if isinstance(value, (int, float)) and 0 <= value <= 100:
                        progress.progress = int(value)
                except (ValueError, RecursionError):
                    pass
    return pending if pending.strip() else last


class Engine:
    def __init__(self):
        self.binary = Path(os.getenv("ORCA_ENGINE", "build/src/orca-engine")).resolve()
        self.profiles = Path(os.getenv("ORCA_PROFILES", "resources/profiles")).resolve()
        self.slots = asyncio.Semaphore(positive_int("ORCA_CONCURRENCY", 2))
        self.timeout = positive_int("ORCA_TIMEOUT_SECONDS", 300)
        self.max_bytes = positive_int("ORCA_MAX_UPLOAD_MB", 64) * 1024**2
        self.retention = positive_int("ORCA_RETENTION_SECONDS", 3600)
        self.capacity = positive_int("ORCA_MAX_JOBS", 32)
        self.jobs: dict[str, Job] = {}
        self.uploads = 0

    def prune(self):
        deadline = time.monotonic() - self.retention
        for key, job in list(self.jobs.items()):
            if job.finished and not job.downloads and job.finished <= deadline:
                self.jobs.pop(key).directory.cleanup()

    def submit(self, job: Job, args: list[str]):
        self.prune()
        if len(self.jobs) >= self.capacity:
            # Prefer evicting the oldest idle result over refusing new work.
            idle = (j for j in self.jobs.values() if j.finished and not j.downloads)
            oldest = min(idle, key=lambda j: j.finished, default=None)
            if oldest is None:
                job.directory.cleanup()
                raise HTTPException(429, "Job capacity reached")
            self.jobs.pop(oldest.info.id).directory.cleanup()
        self.jobs[job.info.id] = job
        job.task = asyncio.create_task(self.run(job, args))

    async def reap(self):
        while True:
            await asyncio.sleep(min(60, self.retention))
            self.prune()

    async def remove(self, key: str):
        job = self.jobs.pop(key)
        if job.task and not job.task.done():
            job.task.cancel()
            await asyncio.gather(job.task, return_exceptions=True)
        if not job.downloads:
            job.directory.cleanup()

    async def run(self, job: Job, args: list[str], *, validate: bool = False):
        try:
            async with self.slots:
                job.info.status = "running"
                command = ["validate" if validate else "slice", *args, "--profiles", str(self.profiles)]
                if not validate:
                    command.extend(["--output", str(job.output)])
                async with asyncio.timeout(self.timeout):
                    result = await self._invoke(job, command)
                if not validate:
                    if job.output.is_symlink() or not job.output.is_file() or not job.output.stat().st_size:
                        raise HTTPException(502, "Worker produced no G-code")
                    shutil.rmtree(job.work)
                job.info.stats = result.get("stats", {})
                job.info.status = "completed"
                job.info.progress = 100
        except TimeoutError:
            err = HTTPException(504, "Worker timed out")
        except (OSError, ValueError, RecursionError):
            logger.exception("Worker failed for job %s", job.info.id)
            err = HTTPException(502, "Worker unavailable or invalid response")
        except HTTPException as exc:
            err = exc
        else:
            return
        finally:
            job.finished = time.monotonic()
            if validate or job.info.status != "completed":
                job.directory.cleanup()
        job.info.status = "failed"
        job.info.error = err.detail
        if validate:
            raise err

    async def _invoke(self, job: Job, args: list[str]) -> dict:
        proc = await asyncio.create_subprocess_exec(
            self.binary,
            *args,
            cwd=job.work,
            env=dict(os.environ, TMPDIR=str(job.work), TEMP=str(job.work), TMP=str(job.work)),
            stdin=asyncio.subprocess.DEVNULL,
            stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.PIPE,
        )
        try:
            line, _ = await asyncio.gather(read_output(proc.stdout), read_output(proc.stderr, job.info))
            await proc.wait()
        finally:
            if proc.returncode is None:
                try:
                    proc.kill()
                except ProcessLookupError:
                    pass
                await proc.communicate()

        result = json.loads(line)
        if isinstance(result, dict):
            if result.get("ok") is False and isinstance(result.get("error"), str):
                error = (
                    result["error"]
                    .replace(job.directory.name, "[job]")
                    .replace(str(self.profiles), "[profiles]")
                )
                raise HTTPException(422, error[:2048])
            if (
                proc.returncode == 0
                and result.get("ok") is True
                and isinstance(result.get("stats", {}), dict)
            ):
                return result
        raise ValueError("Invalid worker response")
