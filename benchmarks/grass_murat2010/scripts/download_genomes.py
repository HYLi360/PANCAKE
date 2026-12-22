#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Download Ensembl Plants release-60 GFF3, protein, and CDS files for the
Murat et al. (2010) 4-grass panel + Ananas comosus non-rho Poales outgroup.

Large raw payloads are stored on the external benchmark volume (807 GiB free),
never on the small NVMe root volume.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

EXT_BASE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()
RAW_DIR = EXT_BASE / "raw"
BASE_URL = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60"

GENOMES: dict[str, dict] = {
    "Oryza_sativa": {
        "short": "Os",
        "role": "core_grass",
        "subfamily": "Ehrhartoideae",
        "source": "EnsemblPlants-r60",
        "version": "IRGSP-1.0",
        "expected_chr": 12,
        "gff3_url": f"{BASE_URL}/gff3/oryza_sativa/Oryza_sativa.IRGSP-1.0.60.chr.gff3.gz",
        "pep_url": f"{BASE_URL}/fasta/oryza_sativa/pep/Oryza_sativa.IRGSP-1.0.pep.all.fa.gz",
        "cds_url": f"{BASE_URL}/fasta/oryza_sativa/cds/Oryza_sativa.IRGSP-1.0.cds.all.fa.gz",
    },
    "Brachypodium_distachyon": {
        "short": "Bd",
        "role": "core_grass",
        "subfamily": "Pooideae",
        "source": "EnsemblPlants-r60",
        "version": "Brachypodium_distachyon_v3.0",
        "expected_chr": 5,
        "gff3_url": f"{BASE_URL}/gff3/brachypodium_distachyon/Brachypodium_distachyon.Brachypodium_distachyon_v3.0.60.chr.gff3.gz",
        "pep_url": f"{BASE_URL}/fasta/brachypodium_distachyon/pep/Brachypodium_distachyon.Brachypodium_distachyon_v3.0.pep.all.fa.gz",
        "cds_url": f"{BASE_URL}/fasta/brachypodium_distachyon/cds/Brachypodium_distachyon.Brachypodium_distachyon_v3.0.cds.all.fa.gz",
    },
    "Sorghum_bicolor": {
        "short": "Sb",
        "role": "core_grass",
        "subfamily": "Panicoideae",
        "source": "EnsemblPlants-r60",
        "version": "Sorghum_bicolor_NCBIv3",
        "expected_chr": 10,
        "gff3_url": f"{BASE_URL}/gff3/sorghum_bicolor/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.60.chr.gff3.gz",
        "pep_url": f"{BASE_URL}/fasta/sorghum_bicolor/pep/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.pep.all.fa.gz",
        "cds_url": f"{BASE_URL}/fasta/sorghum_bicolor/cds/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.cds.all.fa.gz",
    },
    "Zea_mays": {
        "short": "Zm",
        "role": "core_grass",
        "subfamily": "Panicoideae",
        "source": "EnsemblPlants-r60",
        "version": "Zm-B73-REFERENCE-NAM-5.0",
        "expected_chr": 10,
        "gff3_url": f"{BASE_URL}/gff3/zea_mays/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.60.chr.gff3.gz",
        "pep_url": f"{BASE_URL}/fasta/zea_mays/pep/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.pep.all.fa.gz",
        "cds_url": f"{BASE_URL}/fasta/zea_mays/cds/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.cds.all.fa.gz",
    },
    "Ananas_comosus": {
        "short": "Ac",
        "role": "outgroup_poales",
        "subfamily": "Bromeliaceae",
        "source": "EnsemblPlants-r60",
        "version": "F153",
        "expected_chr": 25,
        "gff3_url": f"{BASE_URL}/gff3/ananas_comosus/Ananas_comosus.F153.60.gff3.gz",
        "pep_url": f"{BASE_URL}/fasta/ananas_comosus/pep/Ananas_comosus.F153.pep.all.fa.gz",
        "cds_url": f"{BASE_URL}/fasta/ananas_comosus/cds/Ananas_comosus.F153.cds.all.fa.gz",
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 10_000:
        print(f"  [cached] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = ["curl", "-fSL", "--retry", "4", "--retry-delay", "3", "-o", str(tmp), url]
    print(f"  [fetch]  {dest.name} <- {url}", flush=True)
    proc = subprocess.run(cmd)
    if proc.returncode != 0 or not tmp.is_file() or tmp.stat().st_size < 10_000:
        raise RuntimeError(f"Download failed for {url}")
    tmp.replace(dest)
    print(f"  [ok]     {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)


def main() -> int:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, dict] = {}
    for sp, cfg in GENOMES.items():
        print(f"=== {sp} ({cfg['version']}) ===", flush=True)
        sp_dir = RAW_DIR / sp
        gff_path = sp_dir / Path(cfg["gff3_url"]).name
        pep_path = sp_dir / Path(cfg["pep_url"]).name
        cds_path = sp_dir / Path(cfg["cds_url"]).name
        fetch(cfg["gff3_url"], gff_path)
        fetch(cfg["pep_url"], pep_path)
        fetch(cfg["cds_url"], cds_path)
        manifest[sp] = {
            "short": cfg["short"],
            "role": cfg["role"],
            "subfamily": cfg["subfamily"],
            "source": cfg["source"],
            "version": cfg["version"],
            "expected_chr": cfg["expected_chr"],
            "gff3": str(gff_path),
            "protein": str(pep_path),
            "cds": str(cds_path),
            "gff3_url": cfg["gff3_url"],
            "pep_url": cfg["pep_url"],
            "cds_url": cfg["cds_url"],
            "gff3_sha256": sha256_file(gff_path),
            "protein_sha256": sha256_file(pep_path),
            "cds_sha256": sha256_file(cds_path),
        }
    manifest_path = RAW_DIR / "download_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote manifest: {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
