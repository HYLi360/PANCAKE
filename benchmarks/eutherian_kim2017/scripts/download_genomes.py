#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Download the 5 unique Kim et al. (2017) RefSeq assemblies into shared_vertebrates/,
the GRCh37.p13 GFF3 for hg19 evaluation crosswalk, and the 7 DESCHRAMBLER ancestral
reconstruction archives from bioinfo.konkuk.ac.kr/DESCHRAMBLER/.
"""

from __future__ import annotations

import os
import tarfile
import time
import urllib.request
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH_DATA_ROOT = _resolve_data_root()
SHARED_RAW = BENCH_DATA_ROOT / "shared_vertebrates" / "raw"
EUT_DATA = BENCH_DATA_ROOT / "eutherian_kim2017"

UNIQUE_SPECIES = [
    ("Pongo_abelii", "GCF_028885655.2", "NHGRI_mPonAbe1-v2.1_pri"),
    ("Macaca_mulatta", "GCF_049350105.2", "T2T-MMU8v2.0"),
    ("Callithrix_jacchus", "GCF_049354715.1", "calJac240_pri"),
    ("Cavia_porcellus", "GCF_034190915.1", "mCavPor4.1"),
    ("Ochotona_princeps", "GCF_030435755.1", "mOchPri1.hap1"),
]

DESCHRAMBLER_ANCESTORS = ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC")


def _download(url: str, dst: Path, min_bytes: int = 500) -> None:
    if dst.is_file() and dst.stat().st_size >= min_bytes:
        print(f"CACHED {dst.name} ({dst.stat().st_size} B)", flush=True)
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, 6):
        try:
            tmp = dst.with_suffix(dst.suffix + ".tmp")
            req = urllib.request.Request(url, headers={"User-Agent": "PANCAKE-benchmark"})
            with urllib.request.urlopen(req, timeout=180) as r, tmp.open("wb") as out:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
            os.replace(tmp, dst)
            print(f"OK {dst.name} ({dst.stat().st_size} B)", flush=True)
            return
        except Exception as exc:
            print(f"RETRY {attempt}/5 {dst.name}: {exc}", flush=True)
            time.sleep(3 * attempt)
    raise SystemExit(f"FAILED downloading {url}")


def main() -> int:
    for sp, acc, aname in UNIQUE_SPECIES:
        prefix = f"{acc}_{aname}"
        p1, p2, p3 = acc[4:7], acc[7:10], acc[10:13]
        base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{p1}/{p2}/{p3}/{prefix}"
        out_dir = SHARED_RAW / sp
        for suf in ("genomic.gff.gz", "protein.faa.gz", "assembly_report.txt"):
            _download(f"{base}/{prefix}_{suf}", out_dir / f"{prefix}_{suf}")

    g37_dir = EUT_DATA / "paper_supp" / "grch37"
    g37_base = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13"
    for suf in ("genomic.gff.gz", "assembly_report.txt"):
        _download(f"{g37_base}/GCF_000001405.25_GRCh37.p13_{suf}", g37_dir / f"GCF_000001405.25_GRCh37.p13_{suf}")

    desc_dir = EUT_DATA / "deschrambler_supp"
    for anc in DESCHRAMBLER_ANCESTORS:
        tgz = desc_dir / f"{anc}.tar.gz"
        _download(f"http://bioinfo.konkuk.ac.kr/DESCHRAMBLER/{anc}.tar.gz", tgz, min_bytes=1_000_000)
        marker = desc_dir / anc / anc / "300Kbp" / "APCF_hg19.merged.map"
        if not marker.is_file():
            with tarfile.open(tgz, "r:gz") as tf:
                tf.extractall(desc_dir / anc)
            print(f"EXTRACTED {anc}.tar.gz", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
