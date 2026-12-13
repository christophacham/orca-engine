"""Run from the repository root with uvicorn api.main:app (one process)."""

import asyncio
import os
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Annotated

from fastapi import Depends, FastAPI, File, Form, HTTPException, Query, Request, Response, UploadFile
from fastapi.responses import FileResponse, JSONResponse
from starlette.concurrency import run_in_threadpool
from starlette.types import ASGIApp, Receive, Scope, Send

from .catalog import list_profiles as catalog
from .worker import Engine, Job, Status, prepare_input


@asynccontextmanager
async def lifespan(app: FastAPI):
    app.state.engine = engine = Engine()
    reaper = asyncio.create_task(engine.reap())
    try:
        yield
    finally:
        reaper.cancel()
        await asyncio.gather(reaper, *(engine.remove(key) for key in engine.jobs), return_exceptions=True)


app = FastAPI(
    title="Orca Engine",
    version="1.0",
    description="Headless FFF slicing. Get the corresponding source at /source.",
    license_info={"name": "AGPL-3.0", "url": "https://www.gnu.org/licenses/agpl-3.0.html"},
    docs_url=None,
    redoc_url=None,
    lifespan=lifespan,
)


class RequestBoundary:
    """Reserve capacity before FastAPI spools multipart bodies, including chunked uploads."""

    def __init__(self, app: ASGIApp):
        self.app = app

    async def __call__(self, scope: Scope, receive: Receive, send: Send):
        if scope["type"] != "http":
            return await self.app(scope, receive, send)

        async def send_with_source(message: dict):
            if message["type"] == "http.response.start":
                message.setdefault("headers", []).append((b"link", b'</source>; rel="alternate"; title="Corresponding source"'))
            await send(message)

        if scope["method"] != "POST":
            return await self.app(scope, receive, send_with_source)
        engine: Engine = scope["app"].state.engine
        pending = sum(job.finished is None for job in engine.jobs.values())
        if pending + engine.uploads >= engine.capacity:
            response = JSONResponse({"detail": "Job capacity reached"}, status_code=429)
            return await response(scope, receive, send_with_source)

        remaining = engine.max_bytes + 128 * 1024  # multipart framing and text fields
        length = dict(scope["headers"]).get(b"content-length", b"0")
        if length.isdigit() and (len(length) > 18 or int(length) > remaining):
            response = JSONResponse({"detail": "Request exceeds upload limit"}, status_code=413)
            return await response(scope, receive, send_with_source)

        async def limited_receive():
            nonlocal remaining
            message = await receive()
            remaining -= len(message.get("body", b""))
            if remaining < 0:
                raise HTTPException(413, "Request exceeds upload limit")
            return message

        engine.uploads += 1
        try:
            await self.app(scope, limited_receive, send_with_source)
        finally:
            engine.uploads -= 1


app.add_middleware(RequestBoundary)


@app.get("/health")
async def health(request: Request, response: Response):
    engine = request.app.state.engine
    ready = engine.binary.is_file() and os.access(engine.binary, os.X_OK) and engine.profiles.is_dir()
    if not ready:
        response.status_code = 503
    return {"ok": ready}


@app.get("/source")
async def source():
    return {"url": os.getenv("ORCA_SOURCE_URL", "https://github.com/christophacham/orca-engine")}


def profile_endpoint(kind: str):
    def profiles(
        request: Request,
        search: Annotated[str, Query(max_length=256)] = "",
        offset: Annotated[int, Query(ge=0)] = 0,
        limit: Annotated[int, Query(ge=1, le=1000)] = 100,
    ):
        items = catalog(request.app.state.engine.profiles, kind)
        if search:
            match = search.casefold()
            items = [name for name in items if match in name.casefold()]
        return {
            "items": items[offset : offset + limit],
            "total": len(items),
            "offset": offset,
            "limit": limit,
        }

    return profiles


for kind in ("printers", "filaments", "processes"):
    app.get(f"/v1/{kind}", name=f"List {kind}")(profile_endpoint(kind))


Profile = Annotated[str | None, Form(min_length=1, max_length=256)]


async def prepare(
    request: Request,
    file: Annotated[UploadFile, File()],
    printer: Profile = None,
    filament: Profile = None,
    process: Profile = None,
    plate: Annotated[int, Form(ge=1, le=2**31 - 1)] = 1,
    settings: Annotated[str | None, Form(max_length=65536)] = None,
) -> tuple[Job, list[str]]:
    args = ["--plate", str(plate)]
    for key, name in (("printer", printer), ("filament", filament), ("process", process)):
        if name is not None:
            # Some legitimate profile names contain slashes, e.g. "Support For PLA/PETG".
            if (
                name.startswith(("-", "/"))
                or "\\" in name
                or ".." in name.split("/")
                or not name.isprintable()
            ):
                raise HTTPException(422, f"Invalid {key} name")
            args.extend(["--" + key, name])

    job = Job()
    try:
        args += await run_in_threadpool(
            prepare_input, job, file, settings, request.app.state.engine.max_bytes
        )
        return job, args
    except BaseException:
        job.directory.cleanup()
        raise


Prepared = Annotated[tuple[Job, list[str]], Depends(prepare)]


@app.post("/v1/validate")
async def validate(request: Request, prepared: Prepared):
    job, args = prepared
    await request.app.state.engine.run(job, args, validate=True)
    return {"ok": True, "stats": job.info.stats}


@app.post("/v1/slices", status_code=202)
async def submit(request: Request, prepared: Prepared, response: Response) -> Status:
    job, args = prepared
    engine: Engine = request.app.state.engine
    engine.submit(job, args)
    response.headers["Location"] = f"/v1/slices/{job.info.id}"
    return job.info


async def get_job(request: Request, id: str) -> Job:
    engine: Engine = request.app.state.engine
    engine.prune()
    if id not in engine.jobs:
        raise HTTPException(404, "Unknown or expired job")
    return engine.jobs[id]


ExistingJob = Annotated[Job, Depends(get_job)]


@app.get("/v1/slices/{id}")
async def status(job: ExistingJob) -> Status:
    return job.info


class Download(FileResponse):
    def __init__(self, engine: Engine, job: Job):
        super().__init__(job.output, filename=f"{job.info.id}.gcode", media_type="application/octet-stream")
        self.engine = engine
        self.job = job
        job.downloads += 1

    async def __call__(self, scope: Scope, receive: Receive, send: Send):
        try:
            await super().__call__(scope, receive, send)
        finally:
            self.job.downloads -= 1
            if not self.job.downloads and self.job.info.id not in self.engine.jobs:
                self.job.directory.cleanup()


@app.get("/v1/slices/{id}/gcode", response_class=FileResponse)
async def gcode(request: Request, job: ExistingJob):
    if job.info.status != "completed":
        raise HTTPException(409, "G-code is not available")
    return Download(request.app.state.engine, job)


@app.delete("/v1/slices/{id}", status_code=204)
async def delete(request: Request, job: ExistingJob):
    await request.app.state.engine.remove(job.info.id)
