import asyncio
import io
import zipfile
import json
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Event

import pytest
from fastapi.testclient import TestClient

from api import main


@pytest.fixture
def client(tmp_path, monkeypatch):
    # Run a real subprocess on every platform without relying on a shell or shebang.
    spawn = asyncio.create_subprocess_exec
    stub = Path(__file__).with_name("stub_worker.py")

    async def launch(binary, *args, **kwargs):
        assert binary == Path(sys.executable).resolve()
        return await spawn(binary, str(stub), *args, **kwargs)

    monkeypatch.setattr(asyncio, "create_subprocess_exec", launch)
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    monkeypatch.setenv("ORCA_ENGINE", sys.executable)
    monkeypatch.setenv("ORCA_PROFILES", str(tmp_path))
    monkeypatch.setenv("ORCA_MAX_UPLOAD_MB", "1")
    monkeypatch.setenv("ORCA_CONCURRENCY", "1")
    monkeypatch.setenv("ORCA_MAX_JOBS", "2")
    monkeypatch.setenv("ORCA_TIMEOUT_SECONDS", "5")
    monkeypatch.setenv("ORCA_RETENTION_SECONDS", "60")
    with TestClient(main.app) as http:
        yield http
    assert not list(tmp_path.glob("orca-*"))


def upload(client, model=b"solid", name="part.stl", *, validate=False, **data):
    url = "/v1/validate" if validate else "/v1/slices"
    return client.post(url, files={"file": (name, model)}, data=data)


def wait_for(client, url, **expected):
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        info = client.get(url).json()
        if expected.items() <= info.items():
            return info
        time.sleep(0.02)
    pytest.fail(f"Expected {expected}, got {info}")


def test_health_and_source(client, monkeypatch, tmp_path):
    assert client.get("/health").json() == {"ok": True}
    monkeypatch.setenv("ORCA_SOURCE_URL", "https://example.test/source")
    assert client.get("/source").json() == {"url": "https://example.test/source"}
    monkeypatch.setattr(main.app.state.engine, "binary", tmp_path / "missing")
    assert client.get("/health").status_code == 503


@pytest.mark.parametrize("kind", ["printers", "filaments", "processes"])
def test_catalog_filters_before_pagination(client, kind, monkeypatch, tmp_path):
    def profiles(directory, category):
        assert directory == tmp_path
        assert category == kind
        return ["a", "Beta", "gamma", "beTA 2"]

    monkeypatch.setattr(main, "catalog", profiles)
    page = client.get(f"/v1/{kind}?search=BETA&limit=1&offset=1")
    assert page.json() == {"items": ["beTA 2"], "offset": 1, "limit": 1, "total": 2}
    assert client.get(f"/v1/{kind}?limit=-1").status_code == 422


def test_slice_uses_generated_paths_and_preserves_arguments(client, tmp_path):
    settings = {"layer_height": 0.2, "values": [True, 2, "word"]}
    fields = {"printer": "Printer $(test)", "filament": "PLA/PETG", "process": "Fine", "plate": "2"}
    result = upload(client, b"model", "../../outside.STL", settings=json.dumps(settings), **fields)
    assert result.status_code == 202
    url = result.headers["location"]
    assert url == "/v1/slices/" + result.json()["id"]
    info = wait_for(client, url, status="completed", progress=100)
    assert info["stats"] == {**fields, "plate": 2, "settings": settings, "file": "input.stl"}
    download = client.get(url + "/gcode")
    assert download.content == b"; generated\nmodel"
    assert "attachment" in download.headers["content-disposition"]
    assert client.delete(url).status_code == 204
    assert client.get(url).status_code == client.get(url + "/gcode").status_code == 404
    assert not list(tmp_path.glob("orca-*"))


@pytest.mark.parametrize("ext", ["obj", "3mf", "stl"])
def test_validate_is_synchronous_and_removes_its_workspace(client, tmp_path, ext):
    model = (Path(__file__).resolve().parents[1] / "data/test_3mf/shared_mesh_components.3mf").read_bytes() if ext == "3mf" else b"solid"
    result = upload(client, model, name=f"part.{ext}", validate=True, settings='{"speed":30}')
    assert result.status_code == 200
    assert result.json()["ok"]
    assert result.json()["stats"]["plate"] == 1
    assert result.json()["stats"]["settings"] == {"speed": 30}
    assert not list(tmp_path.glob("orca-*"))


@pytest.mark.parametrize(
    "data",
    [
        {"plate": "0"},
        {"printer": "--input"},
        {"filament": "../secret"},
        {"settings": "bad"},
        {"settings": "[]"},
        {"settings": '{"a":[{}]}'},
        {"settings": '{"a":NaN}'},
        {"settings": '{"post_process":"script"}'},
    ],
)
def test_invalid_fields_are_rejected_before_submission(client, data):
    assert upload(client, **data).status_code == 422


def test_upload_limits_and_invalid_files(client):
    assert upload(client, name="part.stl.exe").status_code == 415
    assert upload(client, b"").status_code == 422
    assert upload(client, b"x" * (1024**2 + 1)).status_code == 413
    headers = {"content-type": "multipart/form-data; boundary=test"}
    data = iter(
        [
            b'--test\r\nContent-Disposition: form-data; name="file"; filename="x.stl"\r\n\r\n',
            b"x" * 2_000_000,
            b"\r\n--test--\r\n",
        ]
    )
    assert client.post("/v1/slices", headers=headers, content=data).status_code == 413


@pytest.mark.parametrize("model", [b"invalid", b"crash", b"missing"])
def test_worker_failures_never_serve_gcode(client, tmp_path, model):
    url = upload(client, model).headers["location"]
    info = wait_for(client, url, status="failed")
    assert info["error"]
    assert client.get(url + "/gcode").status_code == 409
    assert not list(tmp_path.glob("orca-*"))


def test_validate_reports_worker_failure(client):
    result = upload(client, b"invalid", validate=True)
    assert result.status_code == 422
    assert result.json()["detail"] == "bad model"


def test_bounded_queue_progress_and_cancellation(client, tmp_path):
    first = upload(client, b"wait").headers["location"]
    wait_for(client, first, status="running", progress=42)
    second = upload(client).headers["location"]
    assert client.get(second).json()["status"] == "queued"
    assert client.get(first + "/gcode").status_code == 409
    assert upload(client, validate=True).status_code == 429
    assert client.delete(second).status_code == 204
    assert client.delete(first).status_code == 204
    assert not list(tmp_path.glob("orca-*"))
    assert upload(client, b"noisy", validate=True).status_code == 200


def test_timeout_releases_worker_and_retention_expires_results(client, tmp_path, monkeypatch):
    monkeypatch.setattr(main.app.state.engine, "timeout", 1)
    url = upload(client, b"wait").headers["location"]
    assert "timed out" in wait_for(client, url, status="failed")["error"]
    assert not list(tmp_path.glob("orca-*"))
    result = upload(client).headers["location"]
    wait_for(client, result, status="completed")
    monkeypatch.setattr(main.app.state.engine, "retention", 0)
    assert client.get(result).status_code == 404
    assert not list(tmp_path.glob("orca-*"))


def test_capacity_evicts_only_the_oldest_idle_slice(client):
    urls = []
    for _ in range(3):
        url = upload(client).headers["location"]
        wait_for(client, url, status="completed")
        urls.append(url)
    assert client.get(urls[0]).status_code == 404
    for url in urls[1:]:
        assert client.get(url + "/gcode").status_code == 200


def test_shutdown_cancels_active_and_queued_jobs(client):
    first = upload(client, b"wait").headers["location"]
    wait_for(client, first, status="running", progress=42)
    assert upload(client, b"wait").status_code == 202
    # The fixture exits the lifespan and checks that all workspaces are gone.


def test_delete_defers_cleanup_until_active_download_finishes(client, tmp_path, monkeypatch):
    url = upload(client).headers["location"]
    wait_for(client, url, status="completed")
    started, resume = Event(), Event()
    send_file = main.FileResponse.__call__

    async def pause_download(*args):
        started.set()
        assert await asyncio.to_thread(resume.wait, 5)
        await send_file(*args)

    monkeypatch.setattr(main.FileResponse, "__call__", pause_download)
    with ThreadPoolExecutor(max_workers=1) as pool:
        download = pool.submit(client.get, url + "/gcode")
        try:
            assert started.wait(5)
            assert client.delete(url).status_code == 204
            assert client.get(url).status_code == 404
        finally:
            resume.set()
        assert download.result().content == b"; generated\nsolid"
    assert not list(tmp_path.glob("orca-*"))

def test_invalid_archives_are_refused_before_slicing(client):
    assert upload(client, b"not a project", "model.3mf").status_code == 422
    for name, size, status in [("../outside", 1, 422), ("3D/large.model", 17 * 1024**2, 413)]:
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as project:
            project.writestr(name, bytes(size))
        assert upload(client, buffer.getvalue(), "model.3mf").status_code == status
