#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Download RefSeq GFF3, protein FASTA, and assembly_report.txt for the
Deakin et al. (2013) marsupial benchmark into the shared vertebrate cache.

Only downloads the 5 marsupial-unique species by default (or all 10 with
--include-shared), skipping any species already cached in shared_vertebrates/raw/.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import time
import urllib.error
import urllib.request
from pathlib import Path


def _portable_path(path: Path | str) -> str:
    if not str(path):
        return ""
    p = Path(path)
    root = _resolve_data_root().resolve()
    try:
        return p.resolve().relative_to(root).as_posix()
    except ValueError:
        return str(p)


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

SHARED_ROOT = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
BENCH = Path(__file__).resolve().parents[1]

# 10-genome marsupial + vertebrate outgroup panel
PANEL_SPECIES = [
    # 5 marsupial-unique species owned by @marsupial
    {
        "species": "Notamacropus_eugenii",
        "short": "Meu",
        "accession": "GCF_028372415.1",
        "assembly": "mMacEug1.pri_v2",
        "clade": "Diprotodontia",
        "diploid_2n": 16,
        "owner": "marsupial",
        "role": "Deakin 2013 primary FISH-mapped tammar wallaby",
    },
    {
        "species": "Sminthopsis_crassicaudata",
        "short": "Scr",
        "accession": "GCF_048593235.1",
        "assembly": "ASM4859323v1",
        "clade": "Dasyuridae",
        "diploid_2n": 14,
        "owner": "marsupial",
        "role": "Deakin 2013 2n=14 chromosome-painting reference (Additional file 2)",
    },
    {
        "species": "Trichosurus_vulpecula",
        "short": "Tvu",
        "accession": "GCF_011100635.1",
        "assembly": "mTriVul1.pri",
        "clade": "Diprotodontia",
        "diploid_2n": 20,
        "owner": "marsupial",
        "role": "Deakin 2013 Additional file 2 brushtail possum (C13/C14 fission)",
    },
    {
        "species": "Dromiciops_gliroides",
        "short": "Dgl",
        "accession": "GCF_019393635.1",
        "assembly": "mDroGli1.pri",
        "clade": "Australidelphia_basal",
        "diploid_2n": 14,
        "owner": "marsupial",
        "role": "Basal Australidelphia (Microbiotheria, 2n=14)",
    },
    {
        "species": "Gracilinanus_agilis",
        "short": "Gag",
        "accession": "GCF_016433145.1",
        "assembly": "AgileGrace",
        "clade": "Ameridelphia",
        "diploid_2n": 14,
        "owner": "marsupial",
        "role": "Ameridelphia 2n=14 didelphid control (tests M. domestica fissions)",
    },
    # 5 shared species owned by @mammal in shared_vertebrates/
    {
        "species": "Monodelphis_domestica",
        "short": "Mdo",
        "accession": "GCF_027887165.2",
        "assembly": "mMonDom1.pri",
        "clade": "Ameridelphia",
        "diploid_2n": 18,
        "owner": "mammal",
        "role": "Deakin 2013 primary gray short-tailed opossum",
    },
    {
        "species": "Sarcophilus_harrisii",
        "short": "Sha",
        "accession": "GCF_902635505.1",
        "assembly": "mSarHar1.11",
        "clade": "Dasyuridae",
        "diploid_2n": 14,
        "owner": "mammal",
        "role": "Deakin 2013 Tasmanian devil (2n=14)",
    },
    {
        "species": "Homo_sapiens",
        "short": "Hsa",
        "accession": "GCF_000001405.40",
        "assembly": "GRCh38.p14",
        "clade": "Outgroup_Eutheria",
        "diploid_2n": 46,
        "owner": "mammal",
        "role": "Deakin 2013 eutherian outgroup",
    },
    {
        "species": "Ornithorhynchus_anatinus",
        "short": "Oan",
        "accession": "GCF_004115215.2",
        "assembly": "mOrnAna1.pri.v4",
        "clade": "Outgroup_Monotremata",
        "diploid_2n": 52,
        "owner": "mammal",
        "role": "Basal mammal (monotreme) outgroup",
    },
    {
        "species": "Gallus_gallus",
        "short": "Gga",
        "accession": "GCF_016699485.2",
        "assembly": "bGalGal1.mat.broiler.GRCg7b",
        "clade": "Outgroup_Aves",
        "diploid_2n": 78,
        "owner": "mammal",
        "role": "Deakin 2013 avian outgroup",
    },
]


def _urlopen_retry(url: str, timeout: int = 120, retries: int = 6):
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PANCAKE-benchmark/1.0"})
            return urllib.request.urlopen(req, timeout=timeout)
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as exc:
            last_err = exc
            wait = min(30, 2 ** (attempt + 1))
            print(f"  [retry {attempt+1}/{retries}] {url}: {exc} (sleeping {wait}s)", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"Failed after {retries} retries: {url}: {last_err}")


def _ftp_dir(acc: str, assembly: str = "") -> str:
    prefix = acc[:3]
    p1, p2, p3 = acc[4:7], acc[7:10], acc[10:13]
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/{p1}/{p2}/{p3}/"
    if assembly:
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", assembly).strip("_")
        direct = f"{base}{acc}_{safe}/"
        try:
            with _urlopen_retry(direct + f"{acc}_{safe}_assembly_report.txt", timeout=30, retries=2):
                return direct
        except Exception:
            pass
    with _urlopen_retry(base, timeout=60, retries=6) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    matches = re.findall(rf'href="({re.escape(acc)}_[^"/]+/)"', html)
    if not matches:
        raise RuntimeError(f"Could not locate FTP directory for {acc} at {base}")
    return base + matches[0]


def _download_atomic(url: str, dest: Path) -> None:
    if dest.is_file() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".tmp")
    with _urlopen_retry(url, timeout=300, retries=6) as resp, tmp.open("wb") as fh:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
    os.replace(tmp, dest)


def download_species(entry: dict) -> dict:
    sp = entry["species"]
    acc = entry["accession"]
    raw_dir = SHARED_ROOT / "raw" / sp
    raw_dir.mkdir(parents=True, exist_ok=True)

    # Check if already present under any matching filename
    existing_gff = sorted(raw_dir.glob("*_genomic.gff.gz"))
    existing_faa = sorted(raw_dir.glob("*_protein.faa.gz"))
    existing_rep = sorted(raw_dir.glob("*_assembly_report.txt"))
    if existing_gff and existing_faa and existing_rep:
        print(f"[cached] {sp} ({acc})", flush=True)
        return {
            **entry,
            "gff3": str(existing_gff[0]),
            "protein": str(existing_faa[0]),
            "assembly_report": str(existing_rep[0]),
        }

    url_dir = _ftp_dir(acc, entry.get("assembly", ""))
    stem = url_dir.rstrip("/").split("/")[-1]
    targets = {
        "gff3": f"{stem}_genomic.gff.gz",
        "protein": f"{stem}_protein.faa.gz",
        "assembly_report": f"{stem}_assembly_report.txt",
    }
    out = dict(entry)
    for key, fname in targets.items():
        dest = raw_dir / fname
        print(f"[download] {sp}: {fname}", flush=True)
        _download_atomic(url_dir + fname, dest)
        out[key] = str(dest)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--include-shared",
        action="store_true",
        help="Also download the 5 shared vertebrate species if not yet present.",
    )
    args = parser.parse_args()

    manifest = {}
    for entry in PANEL_SPECIES:
        if entry["owner"] != "marsupial" and not args.include_shared:
            sp = entry["species"]
            raw_dir = SHARED_ROOT / "raw" / sp
            gffs = sorted(raw_dir.glob("*_genomic.gff.gz")) if raw_dir.is_dir() else []
            faas = sorted(raw_dir.glob("*_protein.faa.gz")) if raw_dir.is_dir() else []
            reps = sorted(raw_dir.glob("*_assembly_report.txt")) if raw_dir.is_dir() else []
            manifest[sp] = {
                **entry,
                "gff3": str(gffs[0]) if gffs else "",
                "protein": str(faas[0]) if faas else "",
                "assembly_report": str(reps[0]) if reps else "",
            }
            continue
        manifest[entry["species"]] = download_species(entry)

    out_path = BENCH / "inputs" / "panel_manifest.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    portable_manifest = {}
    for sp, rec in manifest.items():
        rec = dict(rec)
        for col in ("gff3", "protein", "assembly_report"):
            if rec.get(col):
                rec[col] = _portable_path(rec[col])
        portable_manifest[sp] = rec
    out_path.write_text(json.dumps(portable_manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({len(manifest)} species)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
