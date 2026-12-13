"""Fast, cached catalog listing for bundled OrcaSlicer FFF system profiles."""

from __future__ import annotations

from functools import lru_cache
import json
import logging
import os
import pathlib
import re
import threading
from typing import Final, TypeAlias

logger = logging.getLogger(__name__)

_LIST_KEYS: Final[dict[str, str]] = {
    "printers": "machine_list",
    "filaments": "filament_list",
    "processes": "process_list",
}

_UTF8_BOM: Final[bytes] = b"\xef\xbb\xbf"
_HEADER_READ_BYTES: Final[int] = 768
_OPEN_FLAGS: Final[int] = os.O_RDONLY | getattr(os, "O_BINARY", 0)
_DIR_OPEN_FLAGS: Final[int] = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0)
_USE_DIR_FD: Final[bool] = os.open in os.supports_dir_fd

_MAX_INDEX_CACHE: Final[int] = 16
_MAX_CATALOG_CACHE: Final[int] = 48

# Strictly linear (O(n), zero backtracking via atomic groups and possessive
# quantifiers) prefix matcher for standard OrcaSlicer profile JSON headers.
# Anchored at the top-level '{' and restricted to flat scalar values without
# escapes or control characters so it can never match inside nested objects,
# arrays, or string contents. Any non-standard layout (escapes, mixed-case
# keys, arrays/nested objects before instantiation, keys past the prefix, or
# non-string instantiation) falls back to full json.loads().
_JSON_SCALAR: Final[bytes] = (
    rb'(?:"[^\x00-\x1f"\\]*+"|true|false|null|-?\d++(?:\.\d++)?(?:[eE][+-]?\d++)?)'
)
_SKIP_PAIR: Final[bytes] = (
    rb'\s*+"(?![nN][aA][mM][eE]"|[iI][nN][sS][tT][aA][nN][tT][iI][aA][tT][iI][oO][nN]")'
    rb'[^\x00-\x1f"\\]++"\s*+:\s*+' + _JSON_SCALAR + rb'\s*+,'
)
_SKIP_PAIRS: Final[bytes] = rb'(?>' + _SKIP_PAIR + rb')*+'
_FAST_HEADER_RE: Final[re.Pattern[bytes]] = re.compile(
    rb'^(?:\xef\xbb\xbf)?\s*+\{' + _SKIP_PAIRS + rb'\s*+(?:'
    rb'"name"\s*+:\s*+"(?P<n1>[^\x00-\x1f"\\]++)"\s*+,' + _SKIP_PAIRS
    + rb'\s*+"instantiation"\s*+:\s*+"(?P<i1>true|false)"\s*+[,}]'
    rb'|'
    rb'"instantiation"\s*+:\s*+"(?P<i2>true|false)"\s*+,' + _SKIP_PAIRS
    + rb'\s*+"name"\s*+:\s*+"(?P<n2>[^\x00-\x1f"\\]++)"\s*+[,}]'
    rb')'
)

_VendorEntries: TypeAlias = tuple[tuple[str, tuple[str, ...]], ...]

_LOAD_LOCK = threading.Lock()


def clear_cache() -> None:
    """Clear both caches if a packaged profile tree is replaced."""
    with _LOAD_LOCK:
        _list_cached.cache_clear()
        _read_vendor_indexes.cache_clear()


def _get_ci(mapping: dict, canonical_key: str):
    """Look up canonical_key in mapping, falling back to case-insensitive match."""
    value = mapping.get(canonical_key)
    if value is not None or canonical_key in mapping:
        return value
    target = canonical_key.lower()
    for key, val in mapping.items():
        if isinstance(key, str) and key.lower() == target:
            return val
    return None


def _normalize_sub_path(sub_path: str) -> str | None:
    """Normalize a vendor-relative sub_path and reject escaping/absolute paths."""
    if "\\" in sub_path:
        sub_path = sub_path.replace("\\", "/")
    if not sub_path or sub_path.startswith("/") or os.path.isabs(sub_path):
        return None
    if ".." in sub_path.split("/"):
        return None
    return sub_path


@lru_cache(maxsize=_MAX_INDEX_CACHE)
def _read_vendor_indexes(resolved_dir: pathlib.Path) -> dict[str, _VendorEntries]:
    """Parse all top-level vendor index JSON files once for all profile kinds."""
    root_str = os.fspath(resolved_dir)
    per_kind: dict[str, list[tuple[str, tuple[str, ...]]]] = {
        kind: [] for kind in _LIST_KEYS
    }

    with os.scandir(root_str) as entries:
        for entry in entries:
            name = entry.name
            if not name.lower().endswith(".json") or not entry.is_file():
                continue
            vendor_name = name[:-5]
            if not vendor_name or vendor_name.lower() == "blacklist":
                continue

            try:
                with open(entry.path, "rb") as fh:
                    raw = fh.read()
                data = json.loads(raw.removeprefix(_UTF8_BOM))
            except (OSError, UnicodeDecodeError, json.JSONDecodeError, RecursionError):
                logger.warning("Skipping unreadable vendor index: %s", entry.path)
                continue

            if not isinstance(data, dict):
                continue

            vendor_dir = os.path.join(root_str, vendor_name)
            for kind, list_key in _LIST_KEYS.items():
                raw_list = _get_ci(data, list_key)
                if not isinstance(raw_list, list) or not raw_list:
                    continue
                sub_paths: list[str] = []
                for item in raw_list:
                    if not isinstance(item, dict):
                        continue
                    entry_name = _get_ci(item, "name")
                    raw_sub_path = _get_ci(item, "sub_path")
                    if not (
                        isinstance(entry_name, str)
                        and entry_name
                        and isinstance(raw_sub_path, str)
                        and raw_sub_path
                    ):
                        continue
                    sub_path = _normalize_sub_path(raw_sub_path)
                    if sub_path is not None:
                        sub_paths.append(sub_path)
                if sub_paths:
                    per_kind[kind].append((vendor_dir, tuple(sub_paths)))

    return {kind: tuple(items) for kind, items in per_kind.items()}


def _parse_subfile_json(raw: bytes) -> str | None:
    """Full JSON fallback matching native OrcaSlicer instantiation semantics."""
    try:
        data = json.loads(raw.removeprefix(_UTF8_BOM))
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError):
        return None
    if not isinstance(data, dict):
        return None

    name: object = None
    instantiation: object = None
    for key, value in data.items():
        if not isinstance(key, str):
            continue
        lower = key.lower()
        if lower == "name":
            name = value
        elif lower == "instantiation":
            instantiation = value

    if isinstance(instantiation, str) and instantiation == "true" and isinstance(name, str) and name:
        return name
    return None


def _read_instantiated_name(path: str, dir_fd: int | None) -> str | None:
    """Return the usable preset name if the subfile is instantiated, else None."""
    try:
        fd = os.open(path, _OPEN_FLAGS, dir_fd=dir_fd) if dir_fd is not None else os.open(path, _OPEN_FLAGS)
    except OSError:
        return None

    try:
        chunk = os.read(fd, _HEADER_READ_BYTES)
        match = _FAST_HEADER_RE.match(chunk)
        if match is not None:
            inst = match.group(2) or match.group(3)
            if inst == b"true":
                raw_name = match.group(1) or match.group(4)
                try:
                    return raw_name.decode("utf-8")
                except UnicodeDecodeError:
                    return None
            return None

        parts = [chunk]
        while True:
            more = os.read(fd, 8192)
            if not more:
                break
            parts.append(more)
    except OSError:
        return None
    finally:
        os.close(fd)

    return _parse_subfile_json(b"".join(parts))


def _scan_kind(vendor_entries: _VendorEntries) -> tuple[str, ...]:
    """Scan all indexed subfiles for one profile kind and return sorted unique names."""
    names: set[str] = set()
    add = names.add
    read_name = _read_instantiated_name

    if _USE_DIR_FD:
        for vendor_dir, sub_paths in vendor_entries:
            try:
                vfd = os.open(vendor_dir, _DIR_OPEN_FLAGS)
            except OSError:
                continue
            try:
                for sub_path in sub_paths:
                    preset_name = read_name(sub_path, vfd)
                    if preset_name is not None:
                        add(preset_name)
            finally:
                os.close(vfd)
    else:
        join = os.path.join
        for vendor_dir, sub_paths in vendor_entries:
            if not os.path.isdir(vendor_dir):
                continue
            for sub_path in sub_paths:
                preset_name = read_name(join(vendor_dir, sub_path), None)
                if preset_name is not None:
                    add(preset_name)

    return tuple(sorted(names))


@lru_cache(maxsize=_MAX_CATALOG_CACHE)
def _list_cached(root: pathlib.Path, kind: str) -> tuple[str, ...]:
    return _scan_kind(_read_vendor_indexes(root)[kind])


def list_profiles(profiles_dir: pathlib.Path, kind: str) -> list[str]:
    """List instantiated presets from an immutable profile tree."""
    if kind not in _LIST_KEYS:
        raise ValueError(f"Unsupported profile kind: {kind!r}")
    root = profiles_dir.resolve()
    # A single reader handles the first scan even for concurrent HTTP requests.
    with _LOAD_LOCK:
        names = _list_cached(root, kind)
    return list(names)
