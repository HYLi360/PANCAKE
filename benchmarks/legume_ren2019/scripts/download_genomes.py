#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Download the 9 exact Table S3 legume annotations from LegumeInfo Data Store
and unpack the local Phytozome Prunus persica v2.1 outgroup annotation.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
RAW_DIR = REPO / "data" / "external" / "legume_ren2019"
GENOMES_DIR = RAW_DIR / "genomes"
PPER_ZIP = RAW_DIR / "downloads" / "download.20261212.112346.zip"

BASE_URL = "https://data.legumeinfo.org"

LEGUMEINFO_SPECIES = {
    "Arachis_duranensis": {
        "short": "Ad",
        "version": "V14167.gnm1.ann1.cxSM",
        "gff3": f"{BASE_URL}/Arachis/duranensis/annotations/V14167.gnm1.ann1.cxSM/aradu.V14167.gnm1.ann1.cxSM.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Arachis/duranensis/annotations/V14167.gnm1.ann1.cxSM/aradu.V14167.gnm1.ann1.cxSM.protein.faa.gz",
        "expected_chr": 10,
    },
    "Arachis_ipaensis": {
        "short": "Ai",
        "version": "K30076.gnm1.ann1.J37m",
        "gff3": f"{BASE_URL}/Arachis/ipaensis/annotations/K30076.gnm1.ann1.J37m/araip.K30076.gnm1.ann1.J37m.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Arachis/ipaensis/annotations/K30076.gnm1.ann1.J37m/araip.K30076.gnm1.ann1.J37m.protein.faa.gz",
        "expected_chr": 10,
    },
    "Cajanus_cajan": {
        "short": "Cc",
        "version": "ICPL87119.gnm1.ann1.Y27M",
        "gff3": f"{BASE_URL}/Cajanus/cajan/annotations/ICPL87119.gnm1.ann1.Y27M/cajca.ICPL87119.gnm1.ann1.Y27M.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Cajanus/cajan/annotations/ICPL87119.gnm1.ann1.Y27M/cajca.ICPL87119.gnm1.ann1.Y27M.protein.faa.gz",
        "expected_chr": 11,
    },
    "Cicer_arietinum": {
        "short": "Ca",
        "version": "CDCFrontier.gnm1.ann1.nRhs",
        "gff3": f"{BASE_URL}/Cicer/arietinum/annotations/CDCFrontier.gnm1.ann1.nRhs/cicar.CDCFrontier.gnm1.ann1.nRhs.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Cicer/arietinum/annotations/CDCFrontier.gnm1.ann1.nRhs/cicar.CDCFrontier.gnm1.ann1.nRhs.protein.faa.gz",
        "expected_chr": 8,
    },
    "Glycine_max": {
        "short": "Gm",
        "version": "Wm82.gnm2.ann1.RVB6",
        "gff3": f"{BASE_URL}/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/glyma.Wm82.gnm2.ann1.RVB6.protein_primary.faa.gz",
        "expected_chr": 20,
    },
    "Lotus_japonicus": {
        "short": "Lj",
        "version": "MG20.gnm3.ann1.WF9B",
        "gff3": f"{BASE_URL}/Lotus/japonicus/annotations/MG20.gnm3.ann1.WF9B/lotja.MG20.gnm3.ann1.WF9B.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Lotus/japonicus/annotations/MG20.gnm3.ann1.WF9B/lotja.MG20.gnm3.ann1.WF9B.protein_primary.faa.gz",
        "expected_chr": 6,
    },
    "Medicago_truncatula": {
        "short": "Mt",
        "version": "A17_HM341.gnm4.ann2.G3ZY",
        "gff3": f"{BASE_URL}/Medicago/truncatula/annotations/A17_HM341.gnm4.ann2.G3ZY/medtr.A17_HM341.gnm4.ann2.G3ZY.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Medicago/truncatula/annotations/A17_HM341.gnm4.ann2.G3ZY/medtr.A17_HM341.gnm4.ann2.G3ZY.protein_primary.faa.gz",
        "expected_chr": 8,
    },
    "Phaseolus_vulgaris": {
        "short": "Pv",
        "version": "G19833.gnm2.ann1.PB8d",
        "gff3": f"{BASE_URL}/Phaseolus/vulgaris/annotations/G19833.gnm2.ann1.PB8d/phavu.G19833.gnm2.ann1.PB8d.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Phaseolus/vulgaris/annotations/G19833.gnm2.ann1.PB8d/phavu.G19833.gnm2.ann1.PB8d.protein_primary.faa.gz",
        "expected_chr": 11,
    },
    "Vigna_radiata": {
        "short": "Vr",
        "version": "VC1973A.gnm6.ann1.M1Qs",
        "gff3": f"{BASE_URL}/Vigna/radiata/annotations/VC1973A.gnm6.ann1.M1Qs/vigra.VC1973A.gnm6.ann1.M1Qs.gene_models_main.gff3.gz",
        "protein": f"{BASE_URL}/Vigna/radiata/annotations/VC1973A.gnm6.ann1.M1Qs/vigra.VC1973A.gnm6.ann1.M1Qs.protein.faa.gz",
        "expected_chr": 11,
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest: Path) -> None:
    if dest.is_file() and dest.stat().st_size > 1024:
        print(f"  [cached] {dest.name} ({dest.stat().st_size:,} B)", flush=True)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    cmd = ["curl", "-fsSL", "--retry", "3", "-o", str(tmp), url]
    subprocess.run(cmd, check=True)
    tmp.replace(dest)
    print(f"  [downloaded] {dest.name} ({dest.stat().st_size:,} B)", flush=True)


def main() -> int:
    GENOMES_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, dict] = {}
    for sp, info in sorted(LEGUMEINFO_SPECIES.items()):
        print(f"Fetching {sp} ({info['version']})...", flush=True)
        sp_dir = GENOMES_DIR / sp
        sp_dir.mkdir(parents=True, exist_ok=True)
        gff_dest = sp_dir / Path(info["gff3"]).name
        pep_dest = sp_dir / Path(info["protein"]).name
        download_file(info["gff3"], gff_dest)
        download_file(info["protein"], pep_dest)
        manifest[sp] = {
            "short": info["short"],
            "source": "LegumeInfo",
            "version": info["version"],
            "expected_chr": info["expected_chr"],
            "gff3": str(gff_dest.relative_to(REPO)),
            "gff3_sha256": sha256_file(gff_dest),
            "protein": str(pep_dest.relative_to(REPO)),
            "protein_sha256": sha256_file(pep_dest),
            "gff3_url": info["gff3"],
            "protein_url": info["protein"],
        }

    # Prunus persica v2.1 from local Phytozome download archive
    sp = "Prunus_persica"
    print(f"Unpacking {sp} (Phytozome v2.1)...", flush=True)
    sp_dir = GENOMES_DIR / sp
    sp_dir.mkdir(parents=True, exist_ok=True)
    gff_dest = sp_dir / "Ppersica_298_v2.1.gene.gff3.gz"
    pep_dest = sp_dir / "Ppersica_298_v2.1.protein_primaryTranscriptOnly.fa.gz"
    if not (gff_dest.is_file() and pep_dest.is_file()):
        with zipfile.ZipFile(PPER_ZIP) as zf:
            for member, target in [
                ("Phytozome/PhytozomeV12/Ppersica/annotation/Ppersica_298_v2.1.gene.gff3.gz", gff_dest),
                ("Phytozome/PhytozomeV12/Ppersica/annotation/Ppersica_298_v2.1.protein_primaryTranscriptOnly.fa.gz", pep_dest),
            ]:
                with zf.open(member) as src, target.open("wb") as dst:
                    dst.write(src.read())
    manifest[sp] = {
        "short": "Pp",
        "source": "Phytozome",
        "version": "Ppersica_298_v2.1",
        "expected_chr": 8,
        "gff3": str(gff_dest.relative_to(REPO)),
        "gff3_sha256": sha256_file(gff_dest),
        "protein": str(pep_dest.relative_to(REPO)),
        "protein_sha256": sha256_file(pep_dest),
        "archive": str(PPER_ZIP.relative_to(REPO)),
    }

    out = RAW_DIR / "download_manifest.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Manifest written to {out} ({len(manifest)} species)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
