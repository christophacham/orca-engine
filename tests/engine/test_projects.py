"""Regression cases for changes in plate geometry and effective profile selection."""

from copy import deepcopy
import json
import os
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile

import pytest

ROOT = Path(__file__).resolve().parents[2]
WORKER = Path(os.getenv("ORCA_ENGINE", ROOT / "build/src/orca-engine")).resolve()
A1 = ROOT / "resources/calib/pressure_advance/auto_pa_line_single.3mf"


def validate(path, *options):
    result = subprocess.run([WORKER, "validate", "--input", path, "--profiles", ROOT / "resources/profiles", *options],
                            capture_output=True, timeout=90, text=True)
    assert result.returncode in (0, 1), result.stderr[-1000:]
    response = json.loads(result.stdout.splitlines()[-1])
    assert response["ok"] == (result.returncode == 0)
    return response


def shared_project(path):
    # Make copies of one part on two adjacent plates. A larger replacement bed
    # geometrically covers both plates, so membership must come from the file.
    with zipfile.ZipFile(A1) as source:
        files = {name: source.read(name) for name in source.namelist()}
    settings = ET.fromstring(files["Metadata/model_settings.config"])
    settings.remove(settings.find("assemble"))
    plate = settings.find("plate")
    instance = plate.find("model_instance")
    settings.remove(plate)
    for item in plate.findall("model_instance"):
        plate.remove(item)
    for item in plate.findall("metadata"):
        if item.get("key").endswith("_file"):
            plate.remove(item)

    xml = files["3D/3dmodel.model"].decode()
    original = re.search(r"<item [^>]+/>", xml)[0]
    items = []
    for number, positions in enumerate([[(128, 90), (128, 130)], [(435.2, 90)], []], 1):
        bed = deepcopy(plate)
        bed.find("./metadata[@key='plater_id']").set("value", str(number))
        for x, y in positions:
            index = len(items)
            copy = deepcopy(instance)
            copy.find("./metadata[@key='instance_id']").set("value", str(index))
            copy.find("./metadata[@key='identify_id']").set("value", str(index + 100))
            bed.append(copy)
            item = original.replace("00000003-b", f"{index + 3:08d}-b")
            items.append(re.sub(r'127\.99999 [\d.]+ 0\.1"', f'{x} {y} 0.1"', item))
        settings.append(bed)
    files["3D/3dmodel.model"] = re.sub(r"<item .*?</build>", "\n".join(items) + "</build>", xml, flags=re.S).encode()
    files["Metadata/model_settings.config"] = ET.tostring(settings, encoding="utf-8", xml_declaration=True)
    config = json.loads(files["Metadata/project_settings.config"])
    for key in ("wipe_tower_x", "wipe_tower_y"):
        config[key] *= 3
    files["Metadata/project_settings.config"] = json.dumps(config).encode()
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as output:
        for name, data in files.items():
            output.writestr(name, data)


def test_retargeting_preserves_instance_membership(tmp_path):
    model = tmp_path / "several.3mf"
    shared_project(model)
    wide = tmp_path / "wide.json"
    wide.write_text(json.dumps({"printable_area": ["0x0", "600x0", "600x600", "0x600"]}))
    for plate, count in [(1, 2), (2, 1)]:
        data = validate(model, "--plate", str(plate), "--settings", wide)
        assert data["ok"], data
        assert data["stats"]["objects"] == count
    assert not validate(model, "--plate", "3")["ok"]


@pytest.mark.parametrize(("flag", "name"), [
    ("--filament", "Bambu PLA Basic @BBL A1"),
    ("--process", "0.20mm Standard @BBL A1"),
])
def test_partial_override_uses_embedded_printer(tmp_path, flag, name):
    # The calibration project parks its disabled prime tower outside the bed.
    settings = tmp_path / "calibration.json"
    settings.write_text('{"enable_prime_tower":false}')
    result = validate(A1, flag, name, "--settings", settings)
    assert result["ok"], result


def test_partial_override_rejects_incompatible_process():
    result = validate(A1, "--process", "0.20mm Standard @MyKlipper")
    assert not result["ok"] and "Incompatible" in result["error"]


def test_invalid_coordinate_does_not_turn_into_zero(tmp_path):
    settings = tmp_path / "bad.json"
    settings.write_text(json.dumps({"printable_area": ["bad", "100x0", "100x100", "0x100"]}))
    result = validate(ROOT / "tests/data/pyramid.obj", "--settings", settings)
    assert not result["ok"] and "printable_area" in result["error"]
