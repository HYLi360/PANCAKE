#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Acquire the Jung et al. (2012) Rosaceae panel (L0).

Downloads the RefSeq GFF3, protein FASTA and assembly report for the
paper-era genomes (Fragaria vesca Hawaii 1.0, Prunus persica NCBIv2,
Malus domestica MalDomGD1.0) plus the Vitis vinifera 12X outgroup, and the
paper's supplementary Table S1 / Figures 4-5.  Files land under
``data/external/rosaceae_jung2012``; a sha256/md5 manifest is written next
to them.  Re-running is a no-op when the recorded digests still match.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
DATA = REPO / "data/external/rosaceae_jung2012"

PANEL = {
    "Fve": {
        "accession": "GCF_000184155.1",
        "assembly_name": "FraVesHawaii_1.0",
        "organism": "Fragaria vesca subsp. vesca",
    },
    "Ppe": {
        "accession": "GCF_000346465.2",
        "assembly_name": "Prunus_persica_NCBIv2",
        "organism": "Prunus persica",
    },
    "Mdo": {
        "accession": "GCF_000148765.1",
        "assembly_name": "MalDomGD1.0",
        "organism": "Malus domestica",
    },
    "Vvi": {
        "accession": "GCF_000003745.3",
        "assembly_name": "12X",
        "organism": "Vitis vinifera",
    },
}

PAPER_FILES = {
    "table_s1.xls": (
        "https://static-content.springer.com/esm/art%3A10.1186%2F1471-2164-13-129/"
        "MediaObjects/12864_2011_4007_MOESM3_ESM.XLS"
    ),
    "figure4.jpg": (
        "https://media.springernature.com/lw1200/springer-static/image/"
        "art%3A10.1186%2F1471-2164-13-129/MediaObjects/"
        "12864_2011_Article_4007_Fig4_HTML.jpg"
    ),
    "figure5.jpg": (
        "https://media.springernature.com/lw1200/springer-static/image/"
        "art%3A10.1186%2F1471-2164-13-129/MediaObjects/"
        "12864_2011_Article_4007_Fig5_HTML.jpg"
    ),
    "figure_s3.ppt": (
        "https://static-content.springer.com/esm/art%3A10.1186%2F1471-2164-13-129/"
        "MediaObjects/12864_2011_4007_MOESM4_ESM.PPT"
    ),
}

_BROWSER = {
    "User-Agent": "Mozilla/5.0 (X11; Linux x86_64) PANCAKE-benchmark/1.0",
    "Referer": "https://link.springer.com/article/10.1186/1471-2164-13-129",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(url: str, target: Path, *, headers: dict[str, str] | None = None) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(target.suffix + ".part")
    request = urllib.request.Request(url, headers=headers or {})
    with urllib.request.urlopen(request, timeout=120) as response, tmp.open("wb") as out:
        shutil.copyfileobj(response, out, length=1 << 20)
    tmp.replace(target)


def ncbi_base(accession: str, assembly_name: str) -> str:
    digits = accession.split(".")[0]
    return (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/"
        f"{digits[4:7]}/{digits[7:10]}/{digits[10:13]}/"
        f"{accession}_{assembly_name}"
    )


def read_md5sums(text: str) -> dict[str, str]:
    sums = {}
    for line in text.splitlines():
        fields = line.split()
        if len(fields) == 2:
            sums[fields[1].lstrip("./")] = fields[0]
    return sums


def download_genome(label: str, meta: dict, force: bool) -> dict:
    accession = meta["accession"]
    name = meta["assembly_name"]
    base = ncbi_base(accession, name)
    folder = DATA / label
    folder.mkdir(parents=True, exist_ok=True)
    wanted = {
        f"{accession}_{name}_genomic.gff.gz": "gff",
        f"{accession}_{name}_protein.faa.gz": "protein",
        f"{accession}_{name}_assembly_report.txt": "assembly_report",
    }
    md5_url = f"{base}/md5checksums.txt"
    md5_text = urllib.request.urlopen(
        urllib.request.Request(md5_url, headers=_BROWSER), timeout=60
    ).read().decode("utf-8")
    sums = read_md5sums(md5_text)
    (folder / "md5checksums.txt").write_text(md5_text, encoding="utf-8")

    files = {}
    for filename, role in wanted.items():
        target = folder / filename
        expected = sums.get(filename)
        if expected is None:
            raise RuntimeError(f"{label}: {filename} absent from md5checksums.txt")
        if force or not target.is_file() or md5(target) != expected:
            print(f"[{label}] downloading {filename}", flush=True)
            fetch(f"{base}/{filename}", target, headers=_BROWSER)
        actual = md5(target)
        if actual != expected:
            raise RuntimeError(
                f"{label}: md5 mismatch for {filename}: {actual} != {expected}"
            )
        files[role] = {
            "path": str(target.relative_to(REPO)),
            "bytes": target.stat().st_size,
            "md5": actual,
            "sha256": sha256(target),
            "url": f"{base}/{filename}",
        }
    return {
        "label": label,
        "organism": meta["organism"],
        "accession": accession,
        "assembly_name": name,
        "source": "NCBI RefSeq",
        "files": files,
    }


def download_paper(force: bool) -> dict:
    folder = DATA / "paper"
    files = {}
    for filename, url in PAPER_FILES.items():
        target = folder / filename
        if force or not target.is_file():
            print(f"[paper] downloading {filename}", flush=True)
            fetch(url, target, headers=_BROWSER)
        files[filename] = {
            "path": str(target.relative_to(REPO)),
            "bytes": target.stat().st_size,
            "sha256": sha256(target),
            "url": url,
        }
    # Table S1 is an OLE2 .xls; LibreOffice is available on this host.
    csv_path = folder / "table_s1.csv"
    if force or not csv_path.is_file():
        subprocess.run(
            [
                "libreoffice",
                "--headless",
                "--convert-to",
                "csv",
                str(folder / "table_s1.xls"),
                "--outdir",
                str(folder),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    files["table_s1.csv"] = {
        "path": str(csv_path.relative_to(REPO)),
        "bytes": csv_path.stat().st_size,
        "sha256": sha256(csv_path),
        "derived_from": "table_s1.xls",
    }
    return {
        "citation": (
            "Jung et al. 2012. Whole genome comparisons of Fragaria, Prunus and "
            "Malus reveal different modes of evolution between Rosaceous "
            "subfamilies. BMC Genomics 13:129. doi:10.1186/1471-2164-13-129"
        ),
        "pmcid": "PMC3368713",
        "files": files,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="re-download every file")
    args = parser.parse_args(argv)

    DATA.mkdir(parents=True, exist_ok=True)
    manifest = {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "panel": {},
        "paper": download_paper(args.force),
    }
    for label, meta in PANEL.items():
        manifest["panel"][label] = download_genome(label, meta, args.force)
    manifest_path = DATA / "download_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"wrote {manifest_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
