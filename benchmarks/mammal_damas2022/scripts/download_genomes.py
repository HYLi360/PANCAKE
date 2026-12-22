#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Download RefSeq/GenBank GFF3, protein FASTA, and assembly reports for the
34-genome Damas et al. (2022) PNAS mammalian + outgroup panel into the shared
vertebrate cache on the external disk.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
SHARED_ROOT = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
MAMMAL_CACHE = Path(os.environ.get("MAMMAL_CACHE_ROOT", str(_resolve_data_root() / "mammal_damas2022"))).expanduser()

# Exact 34-species Damas et al. (2022) panel (32 mammals across all 23 orders + 2 outgroups).
# Three paper assemblies lack NCBI gene annotations (Procavia capensis, Tolypeutes matacus,
# Phataginus tricuspis) and are represented by chromosome-level same-order annotated assemblies.
SPECIES_SPECS: list[dict[str, str]] = [
    # Primates + Euarchonta
    {"label": "Homo_sapiens", "common": "Human", "order": "Primates", "accession": "GCF_000001405.40", "paper_species": "Homo sapiens", "paper_assembly": "GRCh38.p12/hg38", "paper_2n": "46"},
    {"label": "Pan_troglodytes", "common": "Chimpanzee", "order": "Primates", "accession": "GCF_028858775.2", "paper_species": "Pan troglodytes", "paper_assembly": "Clint_PTRv2/panTro6", "paper_2n": "48"},
    {"label": "Galeopterus_variegatus", "common": "Colugo", "order": "Dermoptera", "accession": "GCF_000696425.1", "paper_species": "Galeopterus variegatus", "paper_assembly": "GalVar_v2_BIUU_UCD", "paper_2n": "56"},
    {"label": "Tupaia_tana", "common": "Large tree shrew", "order": "Scandentia", "accession": "GCA_026018925.2", "paper_species": "Tupaia tana", "paper_assembly": "mTupTan1", "paper_2n": "58"},
    # Glires
    {"label": "Oryctolagus_cuniculus", "common": "European rabbit", "order": "Lagomorpha", "accession": "GCF_051225735.1", "paper_species": "Oryctolagus cuniculus", "paper_assembly": "OryCun2.0_HiC", "paper_2n": "44"},
    {"label": "Mus_musculus", "common": "House mouse", "order": "Rodentia", "accession": "GCF_000001635.27", "paper_species": "Mus musculus", "paper_assembly": "GRCm38.p6/mm10", "paper_2n": "40"},
    {"label": "Rattus_norvegicus", "common": "Norway rat", "order": "Rodentia", "accession": "GCF_036323735.1", "paper_species": "Rattus norvegicus", "paper_assembly": "Rnor_6.0/rn6", "paper_2n": "38"},
    # Laurasiatheria - Artiodactyla
    {"label": "Bos_taurus", "common": "Cattle", "order": "Artiodactyla", "accession": "GCF_002263795.3", "paper_species": "Bos taurus", "paper_assembly": "ARS-UCD1.2/bosTau9", "paper_2n": "60"},
    {"label": "Capra_hircus", "common": "Goat", "order": "Artiodactyla", "accession": "GCF_001704415.2", "paper_species": "Capra hircus", "paper_assembly": "ARS1", "paper_2n": "60"},
    {"label": "Monodon_monoceros", "common": "Narwhal", "order": "Artiodactyla", "accession": "GCA_005190385.4", "paper_species": "Monodon monoceros", "paper_assembly": "NGI_Narwhal_2", "paper_2n": "44"},
    {"label": "Sus_scrofa", "common": "Pig", "order": "Artiodactyla", "accession": "GCF_054392235.1", "paper_species": "Sus scrofa", "paper_assembly": "Sscrofa11.1/susScr11", "paper_2n": "38"},
    # Laurasiatheria - Ferae
    {"label": "Canis_lupus_familiaris", "common": "Dog", "order": "Carnivora", "accession": "GCF_011100685.1", "paper_species": "Canis familiaris", "paper_assembly": "CanFam3.1/canFam3", "paper_2n": "78"},
    {"label": "Felis_catus", "common": "Cat", "order": "Carnivora", "accession": "GCF_018350175.1", "paper_species": "Felis catus", "paper_assembly": "Felis_catus_9.0/felCat9", "paper_2n": "38"},
    {"label": "Manis_pentadactyla", "common": "Chinese pangolin (sub for Tree pangolin)", "order": "Pholidota", "accession": "GCF_030020395.1", "paper_species": "Phataginus tricuspis", "paper_assembly": "mPhaTri1 (unannotated)", "paper_2n": "36"},
    # Laurasiatheria - Perissodactyla + Chiroptera + Eulipotyphla
    {"label": "Equus_caballus", "common": "Horse", "order": "Perissodactyla", "accession": "GCF_041296265.1", "paper_species": "Equus caballus", "paper_assembly": "EquCab3.0/equCab3", "paper_2n": "64"},
    {"label": "Ceratotherium_simum", "common": "Southern white rhinoceros", "order": "Perissodactyla", "accession": "GCF_057802395.1", "paper_species": "Ceratotherium simum simum", "paper_assembly": "CerSimSim1.0_HiC", "paper_2n": "82"},
    {"label": "Rhinolophus_ferrumequinum", "common": "Greater horseshoe bat", "order": "Chiroptera", "accession": "GCF_004115265.2", "paper_species": "Rhinolophus ferrumequinum", "paper_assembly": "mRhiFer1_v1.p", "paper_2n": "58"},
    {"label": "Sorex_araneus", "common": "European shrew", "order": "Eulipotyphla", "accession": "GCF_027595985.1", "paper_species": "Sorex araneus", "paper_assembly": "SorAra2.0", "paper_2n": "24"},
    {"label": "Condylura_cristata", "common": "Star-nosed mole", "order": "Eulipotyphla", "accession": "GCF_000260355.1", "paper_species": "Condylura cristata", "paper_assembly": "ConCri1.0", "paper_2n": "34"},
    # Atlantogenata - Xenarthra
    {"label": "Choloepus_didactylus", "common": "Southern two-toed sloth", "order": "Pilosa", "accession": "GCF_015220235.1", "paper_species": "Choloepus didactylus", "paper_assembly": "mChoDid1.pri", "paper_2n": "54"},
    {"label": "Dasypus_novemcinctus", "common": "Nine-banded armadillo (sub for Three-banded armadillo)", "order": "Cingulata", "accession": "GCF_030445035.2", "paper_species": "Tolypeutes matacus", "paper_assembly": "mTolMat1 (unannotated)", "paper_2n": "64"},
    # Atlantogenata - Afrotheria
    {"label": "Loxodonta_africana", "common": "African elephant", "order": "Proboscidea", "accession": "GCF_030014295.1", "paper_species": "Loxodonta africana", "paper_assembly": "loxAfr4", "paper_2n": "56"},
    {"label": "Trichechus_manatus", "common": "Manatee", "order": "Sirenia", "accession": "GCF_000243295.1", "paper_species": "Trichechus manatus", "paper_assembly": "TriManLat1.0_HiC", "paper_2n": "48"},
    {"label": "Heterohyrax_brucei", "common": "Bush hyrax (sub for Rock hyrax)", "order": "Hyracoidea", "accession": "GCA_028571685.1", "paper_species": "Procavia capensis", "paper_assembly": "mProCap1 (unannotated)", "paper_2n": "54"},
    {"label": "Orycteropus_afer", "common": "Aardvark", "order": "Tubulidentata", "accession": "GCF_000298275.1", "paper_species": "Orycteropus afer", "paper_assembly": "OryAfe1.0_HiC", "paper_2n": "20"},
    {"label": "Elephantulus_edwardii", "common": "Cape elephant shrew", "order": "Macroscelidea", "accession": "GCF_000299155.1", "paper_species": "Elephantulus edwardii", "paper_assembly": "EleEdw1.0", "paper_2n": "26"},
    {"label": "Echinops_telfairi", "common": "Tenrec", "order": "Afrosoricida", "accession": "GCF_000313985.2", "paper_species": "Echinops telfairi", "paper_assembly": "ASM31398v2", "paper_2n": "40"},
    # Metatheria (Marsupials)
    {"label": "Monodelphis_domestica", "common": "Gray short-tailed opossum", "order": "Didelphimorphia", "accession": "GCF_027887165.2", "paper_species": "Monodelphis domestica", "paper_assembly": "MonDom5_HiC", "paper_2n": "18"},
    {"label": "Sarcophilus_harrisii", "common": "Tasmanian devil", "order": "Dasyuromorphia", "accession": "GCF_902635505.1", "paper_species": "Sarcophilus harrisii", "paper_assembly": "SarHar_Dovetail_2.0", "paper_2n": "14"},
    {"label": "Phascolarctos_cinereus", "common": "Koala", "order": "Diprotodontia", "accession": "GCF_003287225.1", "paper_species": "Phascolarctos cinereus", "paper_assembly": "phaCin_HiC", "paper_2n": "16"},
    {"label": "Vombatus_ursinus", "common": "Wombat", "order": "Diprotodontia", "accession": "GCF_900497805.2", "paper_species": "Vombatus ursinus", "paper_assembly": "vu-2k", "paper_2n": "14"},
    # Monotremata
    {"label": "Ornithorhynchus_anatinus", "common": "Platypus", "order": "Monotremata", "accession": "GCF_004115215.2", "paper_species": "Ornithorhynchus anatinus", "paper_assembly": "mOrnAna1.pri.v4", "paper_2n": "52"},
    # Sauropsid outgroups
    {"label": "Gallus_gallus", "common": "Chicken", "order": "Galliformes", "accession": "GCF_016699485.2", "paper_species": "Gallus gallus", "paper_assembly": "GRCg6a/galGal6a", "paper_2n": "78"},
    {"label": "Alligator_sinensis", "common": "Chinese alligator", "order": "Crocodilia", "accession": "GCF_000455745.1", "paper_species": "Alligator sinensis", "paper_assembly": "ASM45574v1_HiC", "paper_2n": "32"},
]


def fetch_metadata() -> dict[str, dict]:
    accs = ",".join(s["accession"] for s in SPECIES_SPECS)
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accs}/dataset_report?page_size=50"
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        data = json.loads(r.read().decode("utf-8"))
    return {rep["accession"]: rep for rep in data.get("reports", [])}


def _ftp_dir(acc: str, asm_name: str) -> tuple[str, str]:
    prefix, rest = acc.split("_", 1)
    digits = rest.split(".")[0]
    asm_dir = f"{acc}_{asm_name.replace(' ', '_')}"
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/{asm_dir}"
    return base, asm_dir


def _verify_file(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size == 0:
        return False
    if path.suffix == ".gz":
        try:
            with gzip.open(path, "rb") as fh:
                while fh.read(1 << 20):
                    pass
        except Exception:
            return False
    return True


def download_file(url: str, dest: Path, retries: int = 4) -> int:
    if _verify_file(dest):
        return dest.stat().st_size
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + f".tmp.{os.getpid()}")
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
            if not _verify_file(tmp):
                raise RuntimeError("empty or truncated download")
            os.replace(tmp, dest)
            return dest.stat().st_size
        except Exception as e:
            last_err = e
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            time.sleep(2 * attempt)
    raise RuntimeError(f"Failed {url}: {last_err}")


def download_species(spec: dict[str, str], rep: dict) -> dict:
    sp = spec["label"]
    acc = spec["accession"]
    ai = rep.get("assembly_info", {})
    st = rep.get("assembly_stats", {})
    an = rep.get("annotation_info", {})
    asm_name = ai.get("assembly_name", "")
    ftp_base, asm_dir = _ftp_dir(acc, asm_name)

    sp_dir = SHARED_ROOT / "raw" / sp
    sp_dir.mkdir(parents=True, exist_ok=True)
    gff_path = sp_dir / f"{asm_dir}_genomic.gff.gz"
    faa_path = sp_dir / f"{asm_dir}_protein.faa.gz"
    rep_path = sp_dir / f"{asm_dir}_assembly_report.txt"

    t0 = time.time()
    sizes = {}
    for key, url, dest in (
        ("gff", f"{ftp_base}/{asm_dir}_genomic.gff.gz", gff_path),
        ("faa", f"{ftp_base}/{asm_dir}_protein.faa.gz", faa_path),
        ("report", f"{ftp_base}/{asm_dir}_assembly_report.txt", rep_path),
    ):
        sizes[key] = download_file(url, dest)

    return {
        **spec,
        "assembly_name": asm_name,
        "assembly_level": ai.get("assembly_level", ""),
        "n_chr_reported": st.get("total_number_of_chromosomes", 0),
        "n_scaffolds": st.get("number_of_scaffolds", 0),
        "scaffold_n50": st.get("scaffold_n50", 0),
        "pcg_reported": an.get("stats", {}).get("gene_counts", {}).get("protein_coding", 0),
        "gff_path": str(gff_path),
        "faa_path": str(faa_path),
        "report_path": str(rep_path),
        "sizes": sizes,
        "seconds": round(time.time() - t0, 1),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args(argv)

    meta_by_acc = fetch_metadata()
    records: list[dict] = []
    errors: list[tuple[str, str]] = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(download_species, spec, meta_by_acc[spec["accession"]]): spec["label"]
            for spec in SPECIES_SPECS
        }
        for idx, fut in enumerate(as_completed(futs), start=1):
            sp = futs[fut]
            try:
                rec = fut.result()
                records.append(rec)
                print(
                    f"[{idx:2d}/{len(SPECIES_SPECS)}] OK   {sp:28s} "
                    f"({rec['accession']}, {rec['assembly_level']}) "
                    f"gff={rec['sizes']['gff']//1024}K faa={rec['sizes']['faa']//1024}K ({rec['seconds']}s)",
                    flush=True,
                )
            except Exception as e:
                errors.append((sp, str(e)))
                print(f"[{idx:2d}/{len(SPECIES_SPECS)}] FAIL {sp:28s}: {e}", file=sys.stderr, flush=True)

    records.sort(key=lambda r: r["label"])
    out_manifest = MAMMAL_CACHE / "download_manifest.json"
    out_manifest.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_manifest.with_suffix(".tmp")
    tmp.write_text(json.dumps({r["label"]: r for r in records}, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, out_manifest)
    print(f"Downloaded {len(records)}/{len(SPECIES_SPECS)} species -> {out_manifest}", flush=True)
    if errors:
        print("ERRORS:", errors, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
