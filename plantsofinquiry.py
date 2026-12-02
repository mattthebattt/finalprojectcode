#!/usr/bin/env python3
#download refseq fasta files for the plants of query
import json
import shutil
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
import pandas as pd
from Bio import Entrez, SeqIO

# Required by NCBI Entrez guidelines
Entrez.email = "puzzom3@southernct.edu"
from pathlib import Path
import zipfile
import requests

# True = only download RefSeq assemblies (GCF_); False = prefer RefSeq, fall back to any assembly
REQUIRE_REFSEQ = True

work_dir = Path("./ncbi_refseq")
fasta_dir = Path("./fasta_files")
work_dir.mkdir(parents=True, exist_ok=True)
fasta_dir.mkdir(parents=True, exist_ok=True)

plants = [
    {"common": "White oak", "scientific": "Quercus alba", "taxon": "Quercus alba", "file": "Quercus_alba.fna"},
    {"common": "Northern Red oak", "scientific": "Quercus rubra", "taxon": "Quercus rubra", "file": "Quercus_rubra.fna"},
    {"common": "Douglas Fir", "scientific": "Pseudotsuga menziesii", "taxon": "Pseudotsuga menziesii", "file": "Pseudotsuga_menziesii.fna"},
    {"common": "Green Ash", "scientific": "Fraxinus pennsylvanica", "taxon": "Fraxinus pennsylvanica", "file": "Fraxinus_pennsylvanica.fna"},
    {"common": "Lombardy Poplar", "scientific": "Populus nigra 'Italica'", "taxon": "Populus nigra", "file": "Populus_nigra.fna"},
    {"common": "Eucalyptus", "scientific": "Eucalyptus spp.", "taxon": "Eucalyptus globulus", "file": "Eucalyptus.fna"},
    {"common": "Weeping Willow", "scientific": "Salix babylonica", "taxon": "Salix babylonica", "file": "Salix_babylonica.fna"},
    {"common": "Silver Maple", "scientific": "Acer saccharinum", "taxon": "Acer saccharinum", "file": "Acer_saccharinum.fna"},
    {"common": "Stinging Nettle", "scientific": "Urtica dioica", "taxon": "Urtica dioica", "file": "Urtica_dioica.fna"},
    {"common": "Fat Hen", "scientific": "Chenopodium album", "taxon": "Chenopodium album", "file": "Chenopodium_album.fna"},
    {"common": "Thistle", "scientific": "Cirsium / Carduus spp.", "taxon": "Cirsium arvense", "file": "Cirsium.fna"},
    {"common": "Bittersweet Nightshade", "scientific": "Solanum dulcamara", "taxon": "Solanum dulcamara", "file": "Solanum_dulcamara.fna"},
]

API_BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2"


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8"))


def is_refseq_report(report: dict) -> bool:
    acc = report.get("accession", "")
    info = report.get("assembly_info", {})
    paired_acc = info.get("paired_accession", "")
    return (
        acc.startswith("GCF_")
        or bool(info.get("refseq_category"))
        or paired_acc.startswith("GCF_")
    )


def get_refseq_assembly(taxon: str, require_refseq: bool = True) -> dict | None:
    encoded_taxon = urllib.parse.quote(taxon)
    url = f"{API_BASE}/genome/taxon/{encoded_taxon}/dataset_report?page_size=50"

    try:
        data = fetch_json(url)
    except Exception:
        return None

    refseq_candidates = []
    other_candidates = []

    for report in data.get("reports", []):
        acc = report.get("accession")
        if not acc:
            continue
        info = report.get("assembly_info", {})
        stats = report.get("assembly_stats", {})
        entry = {
            "accession": acc,
            "source": "RefSeq" if is_refseq_report(report) else "GenBank/Other",
            "level": info.get("assembly_level", "UNKNOWN"),
            "refseq_category": info.get("refseq_category") or "",
            "length": int(stats.get("total_sequence_length", 0) or 0),
        }
        if entry["source"] == "RefSeq":
            refseq_candidates.append(entry)
        else:
            other_candidates.append(entry)

    level_rank = {"COMPLETE": 3, "CHROMOSOME": 2, "SCAFFOLD": 1, "CONTIG": 0}

    def sort_key(item: dict):
        return (
            bool(item["refseq_category"]),
            level_rank.get(str(item["level"]).upper(), -1),
            item["length"],
        )

    if refseq_candidates:
        refseq_candidates.sort(key=sort_key, reverse=True)
        return refseq_candidates[0]

    if not require_refseq and other_candidates:
        other_candidates.sort(key=sort_key, reverse=True)
        return other_candidates[0]

    return None


def download_refseq_fna(accession: str, out_fna: Path, slug: str) -> bool:
    zip_path = work_dir / f"{slug}_{accession}.zip"
    extract_dir = work_dir / f"{slug}_{accession}_pkg"

    if extract_dir.exists():
        shutil.rmtree(extract_dir)
    if zip_path.exists():
        zip_path.unlink()

    dl_url = (
        f"{API_BASE}/genome/accession/{urllib.parse.quote(accession)}/download"
        f"?include_annotation_type=GENOME_FASTA"
    )
    req = urllib.request.Request(dl_url, headers={"Accept": "application/zip"})

    with urllib.request.urlopen(req, timeout=300) as resp, open(zip_path, "wb") as out_zip:
        shutil.copyfileobj(resp, out_zip)

    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(extract_dir)

    fna_files = list((extract_dir / "ncbi_dataset" / "data").rglob("*_genomic.fna"))
    if not fna_files:
        return False

    shutil.copyfile(fna_files[0], out_fna)
    return True


refseq_results = []
for plant in plants:
    slug = plant["scientific"].replace(" ", "_").replace("/", "_").replace("'", "")
    out_fna = fasta_dir / plant["file"]

    assembly = get_refseq_assembly(plant["taxon"], require_refseq=REQUIRE_REFSEQ)
    if not assembly:
        refseq_results.append({
            "Common Name": plant["common"],
            "Scientific Name": plant["scientific"],
            "Taxon Queried": plant["taxon"],
            "Accession": None,
            "Source": None,
            "Assembly Level": None,
            "Status": "No RefSeq assembly" if REQUIRE_REFSEQ else "No assembly found",
            "FASTA File": None,
        })
        continue

    try:
        ok = download_refseq_fna(assembly["accession"], out_fna, slug)
        status = "Downloaded" if ok else "No *_genomic.fna in archive"
    except Exception as exc:
        ok = False
        status = f"Error: {exc}"

    refseq_results.append({
        "Common Name": plant["common"],
        "Scientific Name": plant["scientific"],
        "Taxon Queried": plant["taxon"],
        "Accession": assembly["accession"],
        "Source": assembly["source"],
        "Assembly Level": assembly["level"],
        "Status": status,
        "FASTA File": str(out_fna) if ok else None,
    })
    time.sleep(0.35)

refseq_df = pd.DataFrame(refseq_results)
refseq_df


