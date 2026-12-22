#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Download NCBI RefSeq GFF3, protein FAA, and assembly_report.txt for the
20-species Damas et al. (2018) avian ancestral karyotype benchmark panel.

Avian-specific assemblies are stored in the external avian_damas2018/raw cache;
shared vertebrate assemblies are stored in shared_vertebrates/raw so overlapping
species are downloaded and prepared once across vertebrate benchmarks.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
STORAGE_ROOT = _resolve_data_root()
AVIAN_CACHE = STORAGE_ROOT / "avian_damas2018"
SHARED_CACHE = STORAGE_ROOT / "shared_vertebrates"

# 20 species from Damas et al. (2018) Genome Biology 19:155 Table S1
# (9 chromosome-level birds + 7 exact Damas 2018 scaffold-level birds + 4 outgroups)
SPECIES_TABLE = [
    # (label, common_name, clade, assembly_type, paper_acc, refseq_acc, ftp_dirname, shared)
    ("Struthio_camelus", "Ostrich", "Palaeognathae", "chromosome", "GCA_000698965.1", "GCF_040807025.1", "GCF_040807025.1_bStrCam1.hap1", False),
    ("Gallus_gallus", "Chicken", "Galloanserae", "chromosome", "GCA_000002315.2", "GCF_016699485.2", "GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b", True),
    ("Meleagris_gallopavo", "Turkey", "Galloanserae", "chromosome", "GCA_000146605.1", "GCF_905368555.1", "GCF_905368555.1_MGAL_WU_HG_1.1", False),
    ("Anas_platyrhynchos", "Pekin duck", "Galloanserae", "chromosome", "GCA_000355885.1", "GCF_047663525.1", "GCF_047663525.1_IASCAAS_PekinDuck_T2T", False),
    ("Columba_livia", "Rock pigeon", "Columbiformes", "chromosome", "GCA_001887795.1", "GCF_036013475.1", "GCF_036013475.1_bColLiv1.pat.W.v2", False),
    ("Charadrius_vociferus", "Killdeer", "Charadriiformes", "scaffold", "GCA_000708025.2", "GCF_000708025.1", "GCF_000708025.1_ASM70802v2", False),
    ("Aptenodytes_forsteri", "Emperor penguin", "Aequornithes", "scaffold", "GCA_000699145.1", "GCF_000699145.1", "GCF_000699145.1_ASM69914v1", False),
    ("Egretta_garzetta", "Little egret", "Aequornithes", "scaffold", "GCA_000687185.1", "GCF_000687185.1", "GCF_000687185.1_ASM68718v1", False),
    ("Haliaeetus_leucocephalus", "Bald eagle", "Accipitriformes", "scaffold", "GCA_000737465.1", "GCF_000737465.1", "GCF_000737465.1_Haliaeetus_leucocephalus-4.0", False),
    ("Falco_peregrinus", "Peregrine falcon", "Falconiformes", "chromosome", "GCA_001887755.1", "GCF_023634155.1", "GCF_023634155.1_bFalPer1.pri", False),
    ("Melopsittacus_undulatus", "Budgerigar", "Psittaciformes", "chromosome", "GCA_000238935.1", "GCF_012275295.1", "GCF_012275295.1_bMelUnd1.mat.Z", False),
    ("Manacus_vitellinus", "Golden-collared manakin", "Passeriformes_suboscine", "scaffold", "GCA_000692015.2", "GCF_001715985.3", "GCF_001715985.3_ASM171598v3", False),
    ("Ficedula_albicollis", "Collared flycatcher", "Passeriformes_oscine", "chromosome", "GCA_000247815.2", "GCF_000247815.1", "GCF_000247815.1_FicAlb1.5", False),
    ("Corvus_brachyrhynchos", "American crow", "Passeriformes_oscine", "scaffold", "GCA_000691975.1", "GCF_000691975.1", "GCF_000691975.1_ASM69197v1", False),
    ("Geospiza_fortis", "Medium ground finch", "Passeriformes_oscine", "scaffold", "GCA_000277835.1", "GCF_000277835.1", "GCF_000277835.1_GeoFor_1.0", False),
    ("Taeniopygia_guttata", "Zebra finch", "Passeriformes_oscine", "chromosome", "GCA_000151805.2", "GCF_048771995.1", "GCF_048771995.1_bTaeGut7.mat", True),
    ("Alligator_sinensis", "Chinese alligator", "Outgroup_Crocodilia", "scaffold", "GCA_000455745.1", "GCF_000455745.1", "GCF_000455745.1_ASM45574v1", True),
    ("Chrysemys_picta", "Painted turtle", "Outgroup_Testudines", "chromosome", "GCA_000241765.2", "GCF_011386835.1", "GCF_011386835.1_ASM1138683v2", True),
    ("Anolis_carolinensis", "Anole lizard", "Outgroup_Squamata", "chromosome", "GCA_000090745.2", "GCF_035594765.1", "GCF_035594765.1_rAnoCar3.1.pri", True),
    ("Monodelphis_domestica", "Opossum", "Outgroup_Marsupialia", "chromosome", "GCF_000002295.2", "GCF_027887165.2", "GCF_027887165.2_mMonDom1.pri", True),
]


def _ftp_base(refseq_acc: str, ftp_dirname: str) -> str:
    digits = refseq_acc.split("_")[1].split(".")[0]
    p1, p2, p3 = digits[:3], digits[3:6], digits[6:9]
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{p1}/{p2}/{p3}/{ftp_dirname}"


def _download_file(url: str, dest: Path, retries: int = 6) -> int:
    if dest.is_file() and dest.stat().st_size > 0:
        return dest.stat().st_size
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PANCAKE-benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
                while True:
                    chunk = resp.read(1 << 18)
                    if not chunk:
                        break
                    out.write(chunk)
            tmp.replace(dest)
            return dest.stat().st_size
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            if attempt < retries:
                time.sleep(min(30, 3 * attempt))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


# Species owned by @mammal in shared_vertebrates/ (reused cleanly without re-downloading)
MAMMAL_OWNED = {"Gallus_gallus", "Alligator_sinensis", "Monodelphis_domestica"}


def download_species(row: tuple, skip_mammal_owned: bool = False, avian_only: bool = False) -> dict:
    label, common, clade, atype, paper_acc, refseq_acc, ftp_dirname, is_shared = row
    if avian_only and is_shared:
        return {"label": label, "status": "skipped_shared"}
    if skip_mammal_owned and label in MAMMAL_OWNED:
        return {"label": label, "status": "reused_from_mammal"}
    base_dir = (SHARED_CACHE if is_shared else AVIAN_CACHE) / "raw" / label
    base_url = _ftp_base(refseq_acc, ftp_dirname)
    files = {
        "gff": (f"{base_url}/{ftp_dirname}_genomic.gff.gz", base_dir / f"{ftp_dirname}_genomic.gff.gz"),
        "protein": (f"{base_url}/{ftp_dirname}_protein.faa.gz", base_dir / f"{ftp_dirname}_protein.faa.gz"),
        "assembly_report": (
            f"{base_url}/{ftp_dirname}_assembly_report.txt",
            base_dir / f"{ftp_dirname}_assembly_report.txt",
        ),
    }
    sizes = {}
    for key, (url, dest) in files.items():
        sizes[key] = _download_file(url, dest)
    return {
        "label": label,
        "common_name": common,
        "clade": clade,
        "assembly_type": atype,
        "paper_accession": paper_acc,
        "refseq_accession": refseq_acc,
        "ftp_dirname": ftp_dirname,
        "shared": is_shared,
        "gff": str(files["gff"][1]),
        "protein": str(files["protein"][1]),
        "assembly_report": str(files["assembly_report"][1]),
        "sizes": sizes,
        "status": "ok",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--avian-only", action="store_true", help="Only download non-shared avian species.")
    parser.add_argument("--skip-mammal-owned", action="store_true", help="Skip the 3 species owned by @mammal in shared_vertebrates/.")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)

    t0 = time.time()
    results = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(download_species, row, args.skip_mammal_owned, args.avian_only): row[0]
            for row in SPECIES_TABLE
        }
        for fut in as_completed(futs):
            label = futs[fut]
            try:
                res = fut.result()
                results.append(res)
                print(f"[download] {label:26s} {res['status']} {res.get('sizes', {})}", flush=True)
            except Exception as exc:
                print(f"[download] {label:26s} FAILED: {exc}", file=sys.stderr, flush=True)
                raise

    results.sort(key=lambda r: [row[0] for row in SPECIES_TABLE].index(r["label"]))
    manifest_path = AVIAN_CACHE / "raw" / "download_manifest.json"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Downloaded {len(results)} entries in {time.time() - t0:.1f}s -> {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
