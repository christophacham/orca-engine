"""Focused tests for api.catalog.list_profiles."""

from __future__ import annotations

import json
import pathlib
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor

# Allow running directly via `python3 -m unittest tests/api/test_catalog.py`
# or via `pytest tests/api/test_catalog.py` from any working directory.
_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from api.catalog import clear_cache, list_profiles  # noqa: E402

_REAL_PROFILES_DIR = _REPO_ROOT / "resources" / "profiles"
_LIST_KEYS = {
    "printers": "machine_list",
    "filaments": "filament_list",
    "processes": "process_list",
}


def _naive_reference_list_profiles(profiles_dir: pathlib.Path, kind: str) -> list[str]:
    """Independent reference implementation using full json.loads on every file."""
    list_key = _LIST_KEYS[kind]
    names: set[str] = set()
    for vendor_file in sorted(profiles_dir.iterdir()):
        if not vendor_file.is_file() or vendor_file.suffix.lower() != ".json":
            continue
        if vendor_file.stem.lower() == "blacklist":
            continue
        vendor_data = json.loads(vendor_file.read_bytes().decode("utf-8-sig"))
        if not isinstance(vendor_data, dict):
            continue
        entries = None
        for key, value in vendor_data.items():
            if key.lower() == list_key:
                entries = value
                break
        if not isinstance(entries, list):
            continue
        vendor_dir = profiles_dir / vendor_file.stem
        for item in entries:
            if not isinstance(item, dict):
                continue
            sub_path = item.get("sub_path")
            entry_name = item.get("name")
            if not (isinstance(entry_name, str) and entry_name and isinstance(sub_path, str) and sub_path):
                continue
            sub_file = vendor_dir / sub_path
            if not sub_file.is_file():
                continue
            sub_data = json.loads(sub_file.read_bytes().decode("utf-8-sig"))
            if not isinstance(sub_data, dict):
                continue
            name = None
            instantiation = None
            for key, value in sub_data.items():
                lower = key.lower()
                if lower == "name":
                    name = value
                elif lower == "instantiation":
                    instantiation = value
            if instantiation == "true" and isinstance(name, str) and name:
                names.add(name)
    return sorted(names)


def _write_json(path: pathlib.Path, payload: object, *, bom: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(payload, ensure_ascii=False, indent=4).encode("utf-8")
    path.write_bytes((b"\xef\xbb\xbf" if bom else b"") + raw)


class CatalogValidationTests(unittest.TestCase):
    def setUp(self) -> None:
        clear_cache()

    def tearDown(self) -> None:
        clear_cache()

    def test_invalid_kind_raises_value_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            for bad_kind in ("printer", "PRINTERS", "machine_list", "sla", "", "filament"):
                with self.subTest(kind=bad_kind):
                    with self.assertRaises(ValueError):
                        list_profiles(root, bad_kind)

    def test_missing_or_non_directory_profiles_dir_raises(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            with self.assertRaises(FileNotFoundError):
                list_profiles(root / "does_not_exist", "printers")

            regular_file = root / "not_a_dir.json"
            regular_file.write_text("{}", encoding="utf-8")
            with self.assertRaises(NotADirectoryError):
                list_profiles(regular_file, "printers")


class CatalogEdgeCaseTests(unittest.TestCase):
    def setUp(self) -> None:
        clear_cache()
        self._tmp = tempfile.TemporaryDirectory()
        self.root = pathlib.Path(self._tmp.name)

    def tearDown(self) -> None:
        clear_cache()
        self._tmp.cleanup()

    def test_filtering_edge_cases_and_formats(self) -> None:
        # Non-vendor files that must be ignored
        _write_json(self.root / "blacklist.json", {"filament": ["GFSA03"], "process": ["GP008"]})
        (self.root / "hotend.stl").write_bytes(b"solid")
        (self.root / "corrupt_vendor.json").write_text("{not valid json", encoding="utf-8")
        _write_json(self.root / "array_root.json", [1, 2, 3])

        # Vendor with comprehensive edge cases
        vendor_index = {
            "name": "Acme Corp",
            "version": "01.00.00.01",
            "Machine_List": [
                # Standard instantiated printer
                {"name": "Acme One 0.4 nozzle", "sub_path": "machine/Acme One 0.4 nozzle.json"},
                # Base template with fdm_ prefix
                {"name": "fdm_acme_common", "sub_path": "machine/fdm_acme_common.json"},
                # Ordinary-looking name but instantiation == "false"
                {"name": "Acme Two 0.4 nozzle", "sub_path": "machine/Acme Two 0.4 nozzle.json"},
                # Windows-style backslash sub_path + UTF-8 BOM + mixed-case index keys
                {"Name": "Acme BOM 0.6 nozzle", "Sub_Path": r"machine\bom_printer.json"},
                # Subfile name differs from stem and index name; contains slash
                {"name": "Index Alias", "sub_path": "machine/stem_diff.json"},
                # Escaped JSON characters in name (forces full JSON fallback)
                {"name": 'Acme "Pro" \\u00e9', "sub_path": "machine/escaped_name.json"},
                # instantiation before name
                {"name": "Acme Reversed", "sub_path": "machine/reversed.json"},
                # instantiation past 768-byte header prefix (forces full JSON fallback)
                {"name": "Acme Late Header", "sub_path": "machine/late_header.json"},
                # Nested object containing decoy instantiation:"true", real top-level is "false"
                {"name": "Acme Nested Decoy", "sub_path": "machine/nested_decoy.json"},
                # String value containing decoy text before real instantiation:"false"
                {"name": "Acme String Decoy", "sub_path": "machine/string_decoy.json"},
                # Mixed-case keys in subfile (forces full JSON fallback)
                {"name": "Acme Mixed Case", "sub_path": "machine/mixed_case.json"},
                # Non-string boolean instantiation (rejected by native OrcaSlicer)
                {"name": "Acme Bool Inst", "sub_path": "machine/bool_inst.json"},
                # Missing instantiation
                {"name": "Acme Missing Inst", "sub_path": "machine/missing_inst.json"},
                # Missing file referenced in index
                {"name": "Acme Missing File", "sub_path": "machine/missing.json"},
                # Corrupt subfile JSON
                {"name": "Acme Corrupt Subfile", "sub_path": "machine/corrupt.json"},
                # Path traversal attempt must be rejected
                {"name": "Outside Escape", "sub_path": "../escape.json"},
                # Duplicate name should appear once
                {"name": "Acme One 0.4 nozzle", "sub_path": "machine/duplicate.json"},
            ],
            "filament_list": [
                # Non-ASCII UTF-8 name + non-"system" from field
                {"name": "Désactivé", "sub_path": "filament/desactive.json"},
                # Ordinary-named base template
                {"name": "Generic PC @Acme", "sub_path": "filament/generic_pc_base.json"},
            ],
            "process_list": [
                {"name": "0.20mm Standard @Acme", "sub_path": "process/0.20mm.json"},
            ],
        }
        _write_json(self.root / "Acme.json", vendor_index, bom=True)

        # Escape target outside vendor dir
        _write_json(
            self.root / "escape.json",
            {"type": "machine", "name": "Outside Escape", "instantiation": "true"},
        )

        # Unindexed file inside vendor dir must be ignored even if instantiation == "true"
        _write_json(
            self.root / "Acme" / "machine" / "unindexed.json",
            {"type": "machine", "name": "Unindexed Printer", "instantiation": "true"},
        )

        _write_json(
            self.root / "Acme" / "machine" / "Acme One 0.4 nozzle.json",
            {"type": "machine", "name": "Acme One 0.4 nozzle", "from": "system", "instantiation": "true"},
        )
        _write_json(
            self.root / "Acme" / "machine" / "fdm_acme_common.json",
            {"type": "machine", "name": "fdm_acme_common", "from": "system", "instantiation": "false"},
        )
        _write_json(
            self.root / "Acme" / "machine" / "Acme Two 0.4 nozzle.json",
            {"type": "machine", "name": "Acme Two 0.4 nozzle", "from": "system", "instantiation": "false"},
        )
        _write_json(
            self.root / "Acme" / "machine" / "bom_printer.json",
            {"type": "machine", "name": "Acme BOM 0.6 nozzle", "from": "User", "instantiation": "true"},
            bom=True,
        )
        _write_json(
            self.root / "Acme" / "machine" / "stem_diff.json",
            {"type": "machine", "name": "Acme Support PA/PET 0.4", "instantiation": "true"},
        )
        (self.root / "Acme" / "machine" / "escaped_name.json").write_text(
            '{\n  "type": "machine",\n  "name": "Acme \\"Pro\\" \\u00e9",\n  "instantiation": "true"\n}\n',
            encoding="utf-8",
        )
        _write_json(
            self.root / "Acme" / "machine" / "reversed.json",
            {"instantiation": "true", "type": "machine", "name": "Acme Reversed"},
        )
        _write_json(
            self.root / "Acme" / "machine" / "late_header.json",
            {
                "type": "machine",
                "name": "Acme Late Header",
                "padding": "x" * 1024,
                "instantiation": "true",
            },
        )
        _write_json(
            self.root / "Acme" / "machine" / "nested_decoy.json",
            {
                "nested": {"name": "Decoy Printer", "instantiation": "true"},
                "name": "Acme Nested Decoy",
                "instantiation": "false",
            },
        )
        _write_json(
            self.root / "Acme" / "machine" / "string_decoy.json",
            {
                "description": 'not real "instantiation": "true"',
                "name": "Acme String Decoy",
                "instantiation": "false",
            },
        )
        _write_json(
            self.root / "Acme" / "machine" / "mixed_case.json",
            {"Name": "Acme Mixed Case", "Instantiation": "true"},
        )
        _write_json(
            self.root / "Acme" / "machine" / "bool_inst.json",
            {"name": "Acme Bool Inst", "instantiation": True},
        )
        _write_json(
            self.root / "Acme" / "machine" / "missing_inst.json",
            {"name": "Acme Missing Inst"},
        )
        (self.root / "Acme" / "machine" / "corrupt.json").write_text(
            '{"name": "Broken\nnewline", "instantiation": "true"}',
            encoding="utf-8",
        )
        _write_json(
            self.root / "Acme" / "machine" / "duplicate.json",
            {"type": "machine", "name": "Acme One 0.4 nozzle", "instantiation": "true"},
        )

        # Filament & Process files (including BOM and missing `from`)
        _write_json(
            self.root / "Acme" / "filament" / "desactive.json",
            {"type": "filament", "name": "Désactivé", "from": "User", "instantiation": "true"},
        )
        _write_json(
            self.root / "Acme" / "filament" / "generic_pc_base.json",
            {"type": "filament", "name": "Generic PC @Acme", "from": "system", "instantiation": "false"},
        )
        _write_json(
            self.root / "Acme" / "process" / "0.20mm.json",
            {"type": "process", "name": "0.20mm Standard @Acme", "instantiation": "true"},
            bom=True,
        )

        # Shared OrcaFilamentLibrary bundle
        _write_json(
            self.root / "OrcaFilamentLibrary.json",
            {
                "name": "OrcaFilamentLibrary",
                "version": "01.00.00.01",
                "filament_list": [
                    {"name": "Generic PLA @System", "sub_path": "filament/Generic PLA.json"},
                    {"name": "fdm_filament_pla", "sub_path": "filament/base/fdm_filament_pla.json"},
                ],
            },
        )
        _write_json(
            self.root / "OrcaFilamentLibrary" / "filament" / "Generic PLA.json",
            {"type": "filament", "name": "Generic PLA @System", "from": "system", "instantiation": "true"},
        )
        _write_json(
            self.root / "OrcaFilamentLibrary" / "filament" / "base" / "fdm_filament_pla.json",
            {"type": "filament", "name": "fdm_filament_pla", "from": "system", "instantiation": "false"},
        )

        expected_printers = sorted([
            'Acme "Pro" é',
            "Acme BOM 0.6 nozzle",
            "Acme Late Header",
            "Acme Mixed Case",
            "Acme One 0.4 nozzle",
            "Acme Reversed",
            "Acme Support PA/PET 0.4",
        ])
        self.assertEqual(list_profiles(self.root, "printers"), expected_printers)
        self.assertEqual(list_profiles(self.root, "filaments"), ["Désactivé", "Generic PLA @System"])
        self.assertEqual(list_profiles(self.root, "processes"), ["0.20mm Standard @Acme"])

    def test_cache_immutability_and_clear_cache(self) -> None:
        _write_json(
            self.root / "Demo.json",
            {
                "name": "Demo",
                "version": "01.00.00.01",
                "machine_list": [{"name": "Demo Printer", "sub_path": "machine/demo.json"}],
            },
        )
        subfile = self.root / "Demo" / "machine" / "demo.json"
        _write_json(subfile, {"type": "machine", "name": "Demo Printer", "instantiation": "true"})

        first = list_profiles(self.root, "printers")
        self.assertEqual(first, ["Demo Printer"])

        # Mutating caller's list must not mutate the cached catalog
        first.append("Mutated")
        first.clear()
        self.assertEqual(list_profiles(self.root, "printers"), ["Demo Printer"])

        # Removing the underlying file does not invalidate the immutable cache
        subfile.unlink()
        self.assertEqual(list_profiles(self.root, "printers"), ["Demo Printer"])

        # Equivalent unresolved path hits the same normalized cache key
        alias_path = self.root / "Demo" / ".."
        self.assertEqual(list_profiles(alias_path, "printers"), ["Demo Printer"])

        # Clearing cache forces a fresh read from disk
        clear_cache()
        self.assertEqual(list_profiles(self.root, "printers"), [])

    def test_concurrent_cold_reads_return_consistent_results(self) -> None:
        _write_json(
            self.root / "Demo.json",
            {
                "name": "Demo",
                "version": "01.00.00.01",
                "machine_list": [
                    {"name": f"Printer {i:02d}", "sub_path": f"machine/p{i:02d}.json"}
                    for i in range(40)
                ],
            },
        )
        for i in range(40):
            _write_json(
                self.root / "Demo" / "machine" / f"p{i:02d}.json",
                {
                    "type": "machine",
                    "name": f"Printer {i:02d}",
                    "instantiation": "true" if i % 2 == 0 else "false",
                },
            )

        expected = [f"Printer {i:02d}" for i in range(0, 40, 2)]
        with ThreadPoolExecutor(max_workers=8) as pool:
            results = list(pool.map(lambda _: list_profiles(self.root, "printers"), range(16)))
        for res in results:
            self.assertEqual(res, expected)


@unittest.skipUnless(_REAL_PROFILES_DIR.is_dir(), "Bundled resources/profiles directory not present")
class RealProfilesIntegrationTests(unittest.TestCase):
    def setUp(self) -> None:
        clear_cache()

    def tearDown(self) -> None:
        clear_cache()

    def test_matches_full_json_reference_on_real_profiles(self) -> None:
        for kind in ("printers", "filaments", "processes"):
            with self.subTest(kind=kind):
                actual = list_profiles(_REAL_PROFILES_DIR, kind)
                expected = _naive_reference_list_profiles(_REAL_PROFILES_DIR, kind)
                self.assertEqual(actual, expected)
                self.assertGreater(len(actual), 0)
                self.assertEqual(actual, sorted(set(actual)))

    def test_real_profiles_known_usable_and_excluded_names(self) -> None:
        printers = set(list_profiles(_REAL_PROFILES_DIR, "printers"))
        filaments = set(list_profiles(_REAL_PROFILES_DIR, "filaments"))
        processes = set(list_profiles(_REAL_PROFILES_DIR, "processes"))

        # Instantiated usable presets (including stem != name, OrcaFilamentLibrary, non-ASCII)
        self.assertIn("Bambu Lab X1 Carbon 0.4 nozzle", printers)
        self.assertIn("Bambu Support For PA/PET @BBL A1", filaments)
        self.assertIn("Generic PLA @System", filaments)
        self.assertIn("Désactivé", filaments)
        self.assertIn("0.20mm Standard @BBL X1C", processes)
        self.assertIn("0.08mm Standard @Anycubic Kobra X", processes)

        # Base templates (instantiation == "false"), including BOM and non-fdm_ bases
        self.assertNotIn("fdm_bbl_3dp_001_common", printers)
        self.assertNotIn("Bambu Lab A1 0.4 nozzle template machine_start_gcode", printers)
        self.assertNotIn("Generic PC @Creality", filaments)
        self.assertNotIn("fdm_process_benfab_04020", processes)


if __name__ == "__main__":
    unittest.main()
