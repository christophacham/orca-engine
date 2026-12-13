"""Executed in a child process by test_api.py."""

import argparse
import json
import sys
import time
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("command", choices=["slice", "validate"])
parser.add_argument("--input", type=Path, required=True)
parser.add_argument("--profiles", type=Path, required=True)
parser.add_argument("--output", type=Path)
parser.add_argument("--settings", type=Path)
parser.add_argument("--plate", type=int, required=True)
for option in ("--printer", "--filament", "--process"):
    parser.add_argument(option)
args = parser.parse_args()
assert args.profiles.is_dir()
assert args.input.parent == Path.cwd()
assert (args.output is None) == (args.command == "validate")
model = args.input.read_bytes()
if model == b"invalid":
    print(json.dumps({"ok": False, "error": "bad model"}))
    sys.exit(1)
if model == b"crash":
    print("no result")
    sys.exit(2)
if model == b"wait":
    print('{"progress":42}', file=sys.stderr, flush=True)
    time.sleep(60)
if model == b"noisy":
    print("x" * 2_000_000, file=sys.stderr)
    print("y" * 2_000_000)
if args.output and model != b"missing":
    args.output.write_bytes(b"; generated\n" + model)
stats = {
    "file": args.input.name,
    "printer": args.printer,
    "filament": args.filament,
    "process": args.process,
    "plate": args.plate,
    "settings": json.loads(args.settings.read_text()) if args.settings else None,
}
print("slicing log")
print(json.dumps({"ok": True, "stats": stats}))
