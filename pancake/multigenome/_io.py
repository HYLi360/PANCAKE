#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Deterministic streaming text/JSON/TSV writers and transparent .gz readers (ARCHITECTURE §2.5)."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
from contextlib import contextmanager
from pathlib import Path
from typing import Iterable, Iterator, TextIO


class _HashingBinaryWriter:
    """Binary sink computing SHA-256 and on-disk byte count in-flight."""

    __slots__ = ("_fh", "_hasher", "nbytes")

    def __init__(self, fh) -> None:
        self._fh = fh
        self._hasher = hashlib.sha256()
        self.nbytes = 0

    def write(self, data: bytes | bytearray | memoryview) -> int:
        raw = bytes(data) if not isinstance(data, bytes) else data
        self._fh.write(raw)
        self._hasher.update(raw)
        self.nbytes += len(raw)
        return len(raw)

    def flush(self) -> None:
        self._fh.flush()

    def hexdigest(self) -> str:
        return self._hasher.hexdigest()


class _HashingTextWriter:
    """UTF-8 text writer computing SHA-256 and byte count in-flight (zero re-read)."""

    __slots__ = ("_fh", "_hasher", "nbytes")

    def __init__(self, fh) -> None:
        self._fh = fh
        self._hasher = hashlib.sha256()
        self.nbytes = 0

    def write(self, text: str) -> int:
        data = text.encode("utf-8")
        self._fh.write(data)
        self._hasher.update(data)
        self.nbytes += len(data)
        return len(text)

    def hexdigest(self) -> str:
        return self._hasher.hexdigest()


@contextmanager
def open_hashed_text(
    path: Path, *, gzip_output: bool = False, compresslevel: int = 6
) -> Iterator[tuple[object, list]]:
    """Open ``path`` for UTF-8 writing and populate ``meta[:] = [sha256, nbytes]`` on close.

    When ``gzip_output=True``, writes deterministic gzip (``mtime=0, filename=""``)
    and hashes the exact compressed bytes written to disk without re-reading.
    """
    meta: list = []
    with path.open("wb") as fh:
        if gzip_output:
            raw = _HashingBinaryWriter(fh)
            with gzip.GzipFile(
                filename="",
                mode="wb",
                fileobj=raw,
                compresslevel=compresslevel,
                mtime=0,
            ) as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as tw:
                    yield tw, meta
            meta.extend((raw.hexdigest(), raw.nbytes))
        else:
            w = _HashingTextWriter(fh)
            yield w, meta
            meta.extend((w.hexdigest(), w.nbytes))


def write_text_hashed(
    path: Path, text: str, *, gzip_output: bool = False
) -> tuple[str, int]:
    with open_hashed_text(path, gzip_output=gzip_output) as (w, meta):
        w.write(text)
    return meta[0], meta[1]


def write_json_hashed(
    path: Path, payload: object, *, gzip_output: bool = False
) -> tuple[str, int]:
    with open_hashed_text(path, gzip_output=gzip_output) as (w, meta):
        json.dump(payload, w, indent=2, sort_keys=True)
        w.write("\n")
    return meta[0], meta[1]


def write_json_array_stream_hashed(
    path: Path, items: Iterable[object], *, gzip_output: bool = False
) -> tuple[str, int]:
    """Stream a JSON array matching ``json.dumps(list(items), indent=2, sort_keys=True) + '\\n'``."""
    with open_hashed_text(path, gzip_output=gzip_output) as (w, meta):
        write = w.write
        first = True
        for item in items:
            if first:
                write("[\n")
                first = False
            else:
                write(",\n")
            chunk = json.dumps(item, indent=2, sort_keys=True)
            write("  ")
            write(chunk.replace("\n", "\n  "))
        if first:
            write("[]\n")
        else:
            write("\n]\n")
    return meta[0], meta[1]


def write_tsv_hashed(
    path: Path,
    header: list[str],
    rows: Iterable[Iterable[object]],
    *,
    gzip_output: bool = False,
) -> tuple[str, int]:
    with open_hashed_text(path, gzip_output=gzip_output) as (w, meta):
        write = w.write
        write("\t".join(header))
        write("\n")
        for row in rows:
            write("\t".join(str(v) for v in row))
            write("\n")
    return meta[0], meta[1]


def resolve_output_path(path: Path) -> Path | None:
    """Return ``path`` if it exists, else ``<path>.gz`` if it exists, else ``None``."""
    if path.is_file():
        return path
    if path.suffix != ".gz":
        gz = path.with_name(path.name + ".gz")
        if gz.is_file():
            return gz
    return None


def open_text_auto(path: Path) -> TextIO:
    """Open ``path`` (or ``<path>.gz`` fallback) as UTF-8 text."""
    actual = resolve_output_path(path)
    if actual is None:
        raise FileNotFoundError(path)
    if actual.suffix == ".gz":
        return gzip.open(actual, "rt", encoding="utf-8", newline="")
    return actual.open("r", encoding="utf-8", newline="")


def read_json_auto(path: Path):
    """Read JSON from ``path`` or its ``.gz`` counterpart."""
    with open_text_auto(path) as handle:
        return json.load(handle)


def read_tsv_auto(path: Path) -> list[dict[str, str]]:
    """Read a tab-delimited table from ``path`` or its ``.gz`` counterpart."""
    with open_text_auto(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))
