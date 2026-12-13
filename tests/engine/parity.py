#!/usr/bin/env python3
"""Compare a live OrcaSlicer slice with orca-engine. Run from any directory.

python3 tests/engine/parity.py [--slicer PATH] [--engine PATH | --api-url URL]
Use --baseline-only to compare two independent upstream runs without an engine.
Both binaries should use matching profile trees, including inherited presets.
"""
import argparse
import json
import os
import subprocess
import time
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
MODEL = ROOT / "tests/data/ipadstand.obj"
PROFILES = ROOT / "resources/profiles"
PRINTER = "Prusa MK3S 0.4 nozzle"
FILAMENT = "Generic PLA @Prusa"
PROCESS = "0.20mm Quality @MK3S"
STATS = ("filament used [mm]", "filament used [g]", "estimated printing time (normal mode)")


def slice_model(binary, directory, settings, upstream):
    directory.mkdir()
    if upstream:
        data = directory / "datadir"
        data.mkdir()
        vendor = PROFILES / "Prusa"
        machine = vendor / "machine" / f"{PRINTER}.json"
        process = vendor / "process" / f"{PROCESS}.json"
        cmd = [binary, "--datadir", data, "--load-settings", f"{machine};{process}",
               "--load-filaments", vendor / "filament" / f"{FILAMENT}.json",
               "--slice", "0", "--outputdir", directory]
        for key, value in settings.items():
            cmd.extend(["--" + key.replace("_", "-"), str(value)])
        cmd.append(MODEL)
    else:
        cmd = [binary, "slice", "--input", MODEL, "--output", directory / "out.gcode",
               "--profiles", PROFILES, "--printer", PRINTER, "--filament", FILAMENT,
               "--process", PROCESS]
        if settings:
            path = directory / "settings.json"
            path.write_text(json.dumps(settings), encoding="utf-8")
            cmd.extend(["--settings", path])

    env = os.environ.copy()
    env.pop("DISPLAY", None)
    env.pop("WAYLAND_DISPLAY", None)
    result = subprocess.run(cmd, cwd=directory, env=env, capture_output=True, timeout=180)
    if result.returncode:
        log = directory / "result.json"
        details = log.read_bytes() if log.exists() else result.stdout + result.stderr
        raise SystemExit(f"{binary} exited {result.returncode}\n{details[-3000:].decode(errors='replace')}")
    files = list(directory.glob("*.gcode"))
    if len(files) != 1:
        raise SystemExit(f"{binary} produced {len(files)} G-code files, expected one")
    if not upstream and files[0] != directory / "out.gcode":
        raise SystemExit(f"{binary} ignored --output and wrote {files[0].name}")
    return files[0]


def slice_over_http(url, directory, settings):
    from httpx2 import Client

    fields = {"printer": PRINTER, "filament": FILAMENT, "process": PROCESS, "settings": json.dumps(settings)}
    with Client(base_url=url, timeout=60) as client:
        with MODEL.open("rb") as source:
            response = client.post("/v1/slices", files={"file": (MODEL.name, source)}, data=fields)
        response.raise_for_status()
        job = "/v1/slices/" + response.json()["id"]
        try:
            deadline = time.monotonic() + 180
            while time.monotonic() < deadline:
                info = client.get(job).raise_for_status().json()
                if info["status"] == "failed":
                    raise SystemExit(info["error"])
                if info["status"] == "completed":
                    output = directory / "api.gcode"
                    output.write_bytes(client.get(job + "/gcode").raise_for_status().content)
                    return output
                time.sleep(0.1)
            raise SystemExit("HTTP slice timed out")
        finally:
            client.delete(job).raise_for_status()


def read_slice(path, settings):
    lines = path.read_text(encoding="utf-8").splitlines()
    fields = dict(line[2:].split(" = ", 1) for line in lines if line.startswith("; ") and " = " in line)
    for key, expected in {"printer_settings_id": PRINTER, "filament_settings_id": FILAMENT,
                          "print_settings_id": PROCESS, **settings}.items():
        if fields.get(key, "").strip('"') != str(expected):
            raise SystemExit(f"{path.name} expected {key}={expected}, got {fields.get(key)}")

    # Keep layer boundaries in sequence with moves, extrusion, feed rates and
    # machine state. Ignore version/timestamp, other comments and M73 progress.
    commands = []
    layers = []
    for line in lines:
        if line.startswith(";Z:"):
            layers.append(float(line[3:]))
            commands.append(("Z", layers[-1]))
        words = line.partition(";")[0].split()
        if words and words[0] != "M73":
            commands.append(tuple(words))
    moves = sum(c[0] in ("G0", "G1", "G2", "G3") for c in commands)
    # The stand is 30 mm tall. Both cases use a 0.2 mm first layer.
    count = round((30 - 0.2) / settings.get("layer_height", 0.2)) + 1
    if len(layers) != count or fields.get("total layers count") != str(count) or moves < count:
        raise SystemExit(f"{path.name} expected {count} layers, got {len(layers)} Z tags and {moves} moves")
    if any(not fields.get(key) for key in STATS):
        raise SystemExit(f"{path.name} is missing filament or time statistics")
    stats = {key: fields[key] for key in STATS}
    version = next((s[2:].split(" on ")[0] for s in lines if s.startswith("; generated by ")), "unknown")
    print(f"{path.parent.name} {version} | {moves} moves, {count} layers, {stats}", flush=True)
    return commands, stats


def compare(reference, candidate):
    expected, stats = reference
    actual, other_stats = candidate
    for index, (a, b) in enumerate(zip_longest(expected, actual), 1):
        if a != b:
            raise SystemExit(f"First difference at command {index}: expected {a}, got {b}")
    if stats != other_stats:
        raise SystemExit(f"Print statistics differ: expected {stats}, got {other_stats}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slicer", type=Path, default=ROOT.parent / "OrcaSlicer/build/src/orca-slicer")
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--engine", type=Path, default=ROOT / "build/src/orca-engine")
    target.add_argument("--api-url", help="Compare an HTTP service with the reference CLI")
    target.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()
    if not args.slicer.is_file():
        parser.error(f"Missing reference binary {args.slicer}")
    if not args.api_url and not args.baseline_only and not args.engine.is_file():
        parser.error(f"Missing engine binary {args.engine}")
    for settings in ({}, {"layer_height": 0.25, "wall_loops": 3}):
        print(f"{MODEL.name} with {settings or 'profile defaults'}", flush=True)
        with TemporaryDirectory(prefix="orca-parity-") as tmp:
            reference = slice_model(args.slicer.resolve(), Path(tmp) / "upstream", settings, True)
            if args.api_url:
                candidate = slice_over_http(args.api_url, Path(tmp), settings)
            elif args.baseline_only:
                candidate = slice_model(args.slicer.resolve(), Path(tmp) / "upstream-repeat", settings, True)
            else:
                candidate = slice_model(args.engine.resolve(), Path(tmp) / "engine", settings, False)
            compare(read_slice(reference, settings), read_slice(candidate, settings))
    print("PASS: upstream repeatability" if args.baseline_only else "PASS: engine parity")


if __name__ == "__main__":
    main()
