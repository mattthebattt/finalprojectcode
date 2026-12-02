#!/usr/bin/env python3
##how do i pull the arabidopsis thaliana annotated fasta from refseq using python?
from Bio import Entrez, SeqIO

# Required by NCBI Entrez guidelines
Entrez.email = "puzzom3@southernct.edu"
from pathlib import Path
import zipfile
import requests

accession = "GCF_000001735.4"
zip_path = Path("arabidopsis_refseq.zip")
extract_dir = Path("arabidopsis_refseq")

# NCBI Datasets v2 REST API endpoint for genome data packages
url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/download"
params = {
    "include_annotation_type": [
        "GENOME_FASTA",
        "RNA_FASTA",
        "CDS_FASTA",
        "GENOME_GFF",
    ]
}

with requests.get(url, params=params, stream=True, timeout=120) as resp:
    resp.raise_for_status()
    with open(zip_path, "wb") as f:
        for chunk in resp.iter_content(chunk_size=1024 * 1024):
            if chunk:
                f.write(chunk)

with zipfile.ZipFile(zip_path, "r") as zf:
    zf.extractall(extract_dir)

data_dir = extract_dir / "ncbi_dataset" / "data" / accession
print("Extracted files:")
for p in sorted(data_dir.glob("*")):
    print(" ", p.name)
#count number of expansin genes  in the arabidopsis genome
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

data_dir = Path("arabidopsis_refseq") / "ncbi_dataset" / "data" / "GCF_000001735.4"
gff_path = data_dir / "genomic.gff"


def parse_attrs(attr_str: str) -> dict[str, str]:
    attrs = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = unquote(v)
    return attrs


def find_parent_gene(start_parent: str, parent_of: dict[str, str], genes: dict[str, dict]) -> str | None:
    curr = start_parent
    visited = set()
    while curr and curr not in visited:
        visited.add(curr)
        if curr in genes:
            return curr
        curr = parent_of.get(curr, "")
    return None


genes = {}                      # gene_id -> metadata dict
parent_of = {}                  # feature_id -> parent_id
expansin_gene_ids = set()
feature_counts_by_gene = defaultdict(Counter)  # gene_id -> Counter({ftype: count})
expansin_hits_by_gene = Counter()              # gene_id -> number of GFF lines mentioning "expansin"

with open(gff_path, "r", encoding="utf-8") as fh:
    for line in fh:
        if not line or line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9:
            continue

        seqid, source, ftype, start, end, score, strand, phase, attr_str = cols
        attrs = parse_attrs(attr_str)
        fid = attrs.get("ID", "")
        parent = attrs.get("Parent", "")

        if fid and parent:
            parent_of[fid] = parent

        if ftype == "gene" and fid:
            genes[fid] = {
                "name": attrs.get("Name", ""),
                "locus_tag": attrs.get("locus_tag", ""),
                "description": attrs.get("description", ""),
                "chrom": seqid,
                "start": int(start),
                "end": int(end),
                "strand": strand,
            }

        # Determine which gene owns this feature (if any)
        owner_gene = fid if (ftype == "gene" and fid in genes) else find_parent_gene(parent, parent_of, genes)
        if owner_gene:
            feature_counts_by_gene[owner_gene][ftype] += 1

        if "expansin" in attr_str.lower():
            if owner_gene:
                expansin_gene_ids.add(owner_gene)
                expansin_hits_by_gene[owner_gene] += 1

print(f"Unique expansin genes in genomic.gff: {len(expansin_gene_ids)}\n")
for gid in sorted(expansin_gene_ids):
    info = genes.get(gid, {})
    label = info.get("name") or info.get("locus_tag") or gid
    locus = info.get("locus_tag", "")
    fcounts = feature_counts_by_gene[gid]
    print(
        f"{label} ({locus}) | "
        f"mRNA: {fcounts['mRNA']} | "
        f"CDS: {fcounts['CDS']} | "
        f"exon: {fcounts['exon']} | "
        f"expansin GFF hits: {expansin_hits_by_gene[gid]}"
    )

#how do i parse the 37 expansin gene mRNA sequences in arabadopsis thaliana into its own fasta file?
from pathlib import Path
import re
from Bio import SeqIO

raw_lines = """
EXPA7 (AT1G12560) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPA11 (AT1G20190) | mRNA: 2 | CDS: 5 | exon: 5 | expansin GFF hits: 13
EXPA10 (AT1G26770) | mRNA: 2 | CDS: 6 | exon: 7 | expansin GFF hits: 16
EXPA18 (AT1G62980) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPB2 (AT1G65680) | mRNA: 1 | CDS: 4 | exon: 4 | expansin GFF hits: 10
EXPB6 (AT1G65681) | mRNA: 1 | CDS: 5 | exon: 5 | expansin GFF hits: 12
EXPA1 (AT1G69530) | mRNA: 5 | CDS: 19 | exon: 22 | expansin GFF hits: 47
EXPA15 (AT2G03090) | mRNA: 1 | CDS: 4 | exon: 4 | expansin GFF hits: 10
PNP-A (AT2G18660) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 4
EXPB1 (AT2G20750) | mRNA: 2 | CDS: 7 | exon: 7 | expansin GFF hits: 17
EXPA6 (AT2G28950) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXP3 (AT2G37640) | mRNA: 2 | CDS: 5 | exon: 5 | expansin GFF hits: 4
EXPA4 (AT2G39700) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPA8 (AT2G40610) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPB4 (AT2G45110) | mRNA: 1 | CDS: 4 | exon: 4 | expansin GFF hits: 10
EXPA13 (AT3G03220) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXPA12 (AT3G15370) | mRNA: 2 | CDS: 5 | exon: 5 | expansin GFF hits: 13
EXPA5 (AT3G29030) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXLA3 (AT3G45960) | mRNA: 2 | CDS: 5 | exon: 5 | expansin GFF hits: 13
EXLA1 (AT3G45970) | mRNA: 2 | CDS: 5 | exon: 5 | expansin GFF hits: 13
EXPA16 (AT3G55500) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPB5 (AT3G60570) | mRNA: 2 | CDS: 7 | exon: 7 | expansin GFF hits: 17
EXPA17 (AT4G01630) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXLB1 (AT4G17030) | mRNA: 1 | CDS: 4 | exon: 4 | expansin GFF hits: 10
EXPB3 (AT4G28250) | mRNA: 4 | CDS: 15 | exon: 16 | expansin GFF hits: 36
AT4G30380 (AT4G30380) | mRNA: 2 | CDS: 6 | exon: 6 | expansin GFF hits: 4
EXPA20 (AT4G38210) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXLA2 (AT4G38400) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPA9 (AT5G02260) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPA2 (AT5G05290) | mRNA: 1 | CDS: 3 | exon: 3 | expansin GFF hits: 8
EXPA21 (AT5G39260) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXPA22 (AT5G39270) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXPA23 (AT5G39280) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXP26 (AT5G39290) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXPA25 (AT5G39300) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXPA24 (AT5G39310) | mRNA: 1 | CDS: 2 | exon: 2 | expansin GFF hits: 6
EXPA14 (AT5G56320) | mRNA: 3 | CDS: 10 | exon: 12 | expansin GFF hits: 26
"""

# Parse both symbol and locus ID from each line: "<SYMBOL> (<LOCUS>) | ..."
gene_entries = []
for line in raw_lines.strip().splitlines():
    m = re.match(r"^\s*([A-Za-z0-9_-]+)\s+\((AT[1-5MC]G\d+)\)", line.strip())
    if m:
        symbol, locus = m.group(1).upper(), m.group(2).upper()
        # Collect distinct search terms (locus + symbol if different)
        terms = {locus}
        if symbol != locus:
            terms.add(symbol)
        gene_entries.append({"locus": locus, "symbol": symbol, "terms": terms})

print(f"Parsed {len(gene_entries)} genes")

data_dir = Path("arabidopsis_refseq") / "ncbi_dataset" / "data" / "GCF_000001735.4"
input_fasta = data_dir / "rna.fna"  # or data_dir / "cds_from_genomic.fna"
output_fasta = Path("expansin_sequences.fasta")

# Build word-boundary regexes so e.g. EXP3 does not match EXP30 or EXPA3
term_patterns = {}
for entry in gene_entries:
    for t in entry["terms"]:
        term_patterns[t] = re.compile(rf"(?<![A-Z0-9_]){re.escape(t)}(?![A-Z0-9_])")

selected_records = []
matched_loci = set()

for rec in SeqIO.parse(input_fasta, "fasta"):
    header_upper = f"{rec.id} {rec.description}".upper()
    hit_loci = []
    for entry in gene_entries:
        if any(term_patterns[t].search(header_upper) for t in entry["terms"]):
            hit_loci.append(entry["locus"])

    if hit_loci:
        matched_loci.update(hit_loci)
        rec.description = f"[{' ,'.join(hit_loci)}] {rec.description}"
        selected_records.append(rec)

SeqIO.write(selected_records, output_fasta, "fasta")
print(f"Saved {len(selected_records)} FASTA sequences to {output_fasta.resolve()}")
print(f"Matched {len(matched_loci)} / {len(gene_entries)} unique loci")

missing = [e for e in gene_entries if e["locus"] not in matched_loci]
if missing:
    print("Still unmatched loci:")
    for e in missing:
        print(f"  - {e['symbol']} ({e['locus']})")
