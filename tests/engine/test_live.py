"""Drive the real worker through ASGI, or through a running container with ORCA_TEST_URL."""

import json
import os
from pathlib import Path
import time

import pytest

ROOT = Path(__file__).resolve().parents[2]
CUBE = ROOT / "tests/data/20mm_cube.obj"
PROFILES = {
    "printer": "Prusa MK3S 0.4 nozzle",
    "filament": "Generic PLA @Prusa",
    "process": "0.20mm Quality @MK3S",
}


@pytest.fixture(scope="module")
def client():
    url = os.getenv("ORCA_TEST_URL")
    if url:
        from httpx2 import Client

        context = Client(base_url=url, timeout=60)
    else:
        from fastapi.testclient import TestClient
        from api.main import app

        context = TestClient(app)
    with context as session:
        response = session.get("/health")
        assert response.status_code == 200, response.text
        assert "/source" in response.headers["link"]
        yield session


def submit(client, path, *, validate=False, **fields):
    with path.open("rb") as model:
        return client.post("/v1/validate" if validate else "/v1/slices",
                           files={"file": (path.name, model)}, data=fields)


def test_catalog_and_overrides(client):
    for group, name in PROFILES.items():
        endpoint = "processes" if group == "process" else group + "s"
        page = client.get(f"/v1/{endpoint}", params={"search": name})
        assert page.status_code == 200, page.text
        assert name in page.json()["items"]
    response = submit(client, CUBE, **PROFILES, settings=json.dumps({"wall_loops": 3, "layer_height": 0.25}))
    assert response.status_code == 202, response.text
    location = response.headers["location"]
    try:
        deadline = time.monotonic() + 90
        while True:
            job = client.get(location).json()
            if job["status"] in ("completed", "failed"):
                break
            assert time.monotonic() < deadline, job
            time.sleep(0.1)
        assert job["status"] == "completed", job
        assert job["progress"] == 100
        gcode = client.get(location + "/gcode")
        assert gcode.status_code == 200
        assert len(gcode.content) == job["stats"]["gcode_bytes"]
        assert job["stats"]["filament_g"] > 0 and job["stats"]["estimated_time_s"] > 0
        assert b"G1 X" in gcode.content
        for field in (b"layer_height = 0.25", b"wall_loops = 3", b"total layers count = 80"):
            assert b"; " + field in gcode.content
    finally:
        assert client.delete(location).status_code == 204
    assert client.get(location).status_code == 404


@pytest.mark.parametrize("name", ["tests/data/test_stl/ASCII/20mmbox-LF.stl", "resources/handy_models/OrcaBadge.3mf"])
def test_default_validation(client, name):
    response = submit(client, ROOT / name, validate=True)
    assert response.status_code == 200, response.text
    assert response.json()["stats"]["objects"] >= 1


@pytest.mark.parametrize("fields", [
    {"settings": '{"layer_height":-1}'},
    {"settings": '{"unknown_option":2}'},
    {"plate": "2"},
    {"printer": "missing printer"},
])
def test_invalid_requests(client, fields):
    response = submit(client, CUBE, validate=True, **fields)
    assert response.status_code == 422, response.text
    assert response.json()["detail"]
