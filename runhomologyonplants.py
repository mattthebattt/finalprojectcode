#!/usr/bin/env python3
#makes functions to run homology on sequences
import os
import shutil
import subprocess
import time
from pathlib import Path
import pandas as pd

query_fasta = Path(r"C:\Users\matth\CSB\expansin_sequences.fasta")
blast_db_dir = Path("blast_dbs")
blast_out_dir = Path("blast_results")
blast_db_dir.mkdir(parents=True, exist_ok=True)
blast_out_dir.mkdir(parents=True, exist_ok=True)

if "BLAST_BIN_DIR" not in globals() or BLAST_BIN_DIR is None:
    BLAST_BIN_DIR = Path(
        r"C:\Users\matth\CSB\ncbi-blast-2.17.0+-x64-win64\ncbi-blast-2.17.0+\bin"
    )

EVALUE_CUTOFF = 1e-2
MAX_TARGET_SEQS = 50
NUM_THREADS = max(1, (os.cpu_count() or 4) - 2)  # uses available cores safely

OUTFMT_COLS = [
    "qseqid", "sseqid", "pident", "length", "mismatch",
    "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"
]
outfmt_str = "6 " + " ".join(OUTFMT_COLS)


def resolve_tool(tool_name: str) -> str:
    if BLAST_BIN_DIR:
        for exe_name in (f"{tool_name}.exe", tool_name):
            candidate = Path(BLAST_BIN_DIR) / exe_name
            if candidate.exists():
                return str(candidate)
    found = shutil.which(tool_name)
    if found:
        return found
    raise FileNotFoundError(f"Could not find '{tool_name}' in {BLAST_BIN_DIR}.")


makeblastdb_exe = resolve_tool("makeblastdb")
tblastx_exe = resolve_tool("tblastx")


def run_genome_homology(
    common_name: str,
    scientific_name: str,
    accession: str,
    fasta_file: str,
    skip_if_exists: bool = True,
) -> pd.DataFrame:
    fasta_path = Path(fasta_file)
    if not fasta_path.exists() or fasta_path.stat().st_size == 0:
        raise FileNotFoundError(f"FASTA missing or empty: {fasta_path}")

    slug = fasta_path.stem
    db_prefix = blast_db_dir / slug
    tsv_out = blast_out_dir / f"{slug}_expansin_tblastx.tsv"

    t0 = time.perf_counter()

    # Build DB if neither single-volume (.nhr) nor multi-volume (.nal / .00.nhr) exists
    db_exists = (
        Path(f"{db_prefix}.nhr").exists()
        or Path(f"{db_prefix}.nal").exists()
        or Path(f"{db_prefix}.00.nhr").exists()
    )
    if not db_exists:
        print(f"[{common_name}] Building BLAST DB...")
        mkdb_res = subprocess.run(
            [makeblastdb_exe, "-in", str(fasta_path), "-dbtype", "nucl", "-out", str(db_prefix)],
            capture_output=True, text=True, check=False,
        )
        if mkdb_res.returncode != 0:
            raise RuntimeError(f"makeblastdb failed for {common_name}: {mkdb_res.stderr.strip()}")

    # Run tblastx unless cached output is present
    if not (skip_if_exists and tsv_out.exists() and tsv_out.stat().st_size > 0):
        print(f"[{common_name}] Running tblastx ({NUM_THREADS} threads)...")
        blast_res = subprocess.run(
            [
                tblastx_exe,
                "-query", str(query_fasta),
                "-db", str(db_prefix),
                "-out", str(tsv_out),
                "-evalue", str(EVALUE_CUTOFF),
                "-max_target_seqs", str(MAX_TARGET_SEQS),
                "-num_threads", str(NUM_THREADS),
                "-outfmt", outfmt_str,
            ],
            capture_output=True, text=True, check=False,
        )
        if blast_res.returncode != 0:
            raise RuntimeError(f"tblastx failed for {common_name}: {blast_res.stderr.strip()}")
    else:
        print(f"[{common_name}] Loaded existing output: {tsv_out}")

    elapsed = time.perf_counter() - t0

    if not tsv_out.exists() or tsv_out.stat().st_size == 0:
        print(f"[{common_name}] No hits found ({elapsed:.1f}s).")
        return pd.DataFrame(columns=["common_name", "scientific_name", "accession"] + OUTFMT_COLS)

    hits_df = pd.read_csv(tsv_out, sep="\t", names=OUTFMT_COLS)
    hits_df.insert(0, "common_name", common_name)
    hits_df.insert(1, "scientific_name", scientific_name)
    hits_df.insert(2, "accession", accession)

    print(
        f"[{common_name}] Done in {elapsed:.1f}s | "
        f"HSPs: {len(hits_df):,} | "
        f"Unique Queries: {hits_df['qseqid'].nunique()} | "
        f"Unique Subject Seqs: {hits_df['sseqid'].nunique()} | "
        f"Best E-value: {hits_df['evalue'].min():.2e} | "
        f"Max Bitscore: {hits_df['bitscore'].max():.1f}"
    )
    return hits_df
quercus_alba_hits = run_genome_homology(
    common_name="White oak",
    scientific_name="Quercus alba",
    accession="GCA_036321655.1",
    fasta_file=r"fasta_files\Quercus_alba.fna",
)
quercus_alba_hits.head()
quercus_rubra_hits = run_genome_homology(
    common_name="Northern Red oak",
    scientific_name="Quercus rubra",
    accession="GCA_035136125.1",
    fasta_file=r"fasta_files\Quercus_rubra.fna",
)
quercus_rubra_hits.head()
fraxinus_hits = run_genome_homology(
    common_name="Green Ash",
    scientific_name="Fraxinus pennsylvanica",
    accession="GCA_051941005.1",
    fasta_file=r"fasta_files\Fraxinus_pennsylvanica.fna",
)
fraxinus_hits.head()
populus_hits = run_genome_homology(
    common_name="Lombardy Poplar",
    scientific_name="Populus nigra 'Italica'",
    accession="GCA_951802175.1",
    fasta_file=r"fasta_files\Populus_nigra.fna",
)
populus_hits.head()

eucalyptus_hits = run_genome_homology(
    common_name="Eucalyptus",
    scientific_name="Eucalyptus spp.",
    accession="GCA_046226855.1",
    fasta_file=r"fasta_files\Eucalyptus.fna",
)
eucalyptus_hits.head()

salix_hits = run_genome_homology(
    common_name="Weeping Willow",
    scientific_name="Salix babylonica",
    accession="GCA_040801835.1",
    fasta_file=r"fasta_files\Salix_babylonica.fna",
)
salix_hits.head()

urtica_hits = run_genome_homology(
    common_name="Stinging Nettle",
    scientific_name="Urtica dioica",
    accession="GCA_054948205.1",
    fasta_file=r"fasta_files\Urtica_dioica.fna",
)
urtica_hits.head()

chenopodium_hits = run_genome_homology(
    common_name="Fat Hen",
    scientific_name="Chenopodium album",
    accession="GCA_948465745.1",
    fasta_file=r"fasta_files\Chenopodium_album.fna",
)
chenopodium_hits.head()

solanum_hits = run_genome_homology(
    common_name="Bittersweet Nightshade",
    scientific_name="Solanum dulcamara",
    accession="GCA_947179165.2",
    fasta_file=r"fasta_files\Solanum_dulcamara.fna",
)
solanum_hits.head()

douglas_fir_hits = run_genome_homology(
    common_name="Douglas Fir",
    scientific_name="Pseudotsuga menziesii",
    accession="GCA_001517045.1",
    fasta_file=r"fasta_files\Pseudotsuga_menziesii.fna",
)
douglas_fir_hits.head()
species_meta = {
    "Quercus_alba": ("White oak", "Quercus alba", "GCA_036321655.1"),
    "Quercus_rubra": ("Northern Red oak", "Quercus rubra", "GCA_035136125.1"),
    "Pseudotsuga_menziesii": ("Douglas Fir", "Pseudotsuga menziesii", "GCA_001517045.1"),
    "Fraxinus_pennsylvanica": ("Green Ash", "Fraxinus pennsylvanica", "GCA_051941005.1"),
    "Populus_nigra": ("Lombardy Poplar", "Populus nigra 'Italica'", "GCA_951802175.1"),
    "Eucalyptus": ("Eucalyptus", "Eucalyptus spp.", "GCA_046226855.1"),
    "Salix_babylonica": ("Weeping Willow", "Salix babylonica", "GCA_040801835.1"),
    "Urtica_dioica": ("Stinging Nettle", "Urtica dioica", "GCA_054948205.1"),
    "Chenopodium_album": ("Fat Hen", "Chenopodium album", "GCA_948465745.1"),
    "Solanum_dulcamara": ("Bittersweet Nightshade", "Solanum dulcamara", "GCA_947179165.2"),
}

summary_rows = []
frames = []

for slug, (common, sci, acc) in species_meta.items():
    tsv = blast_out_dir / f"{slug}_expansin_tblastx.tsv"
    if not tsv.exists():
        summary_rows.append({"Common Name": common, "Scientific Name": sci, "Accession": acc, "Status": "Not run yet"})
        continue
    if tsv.stat().st_size == 0:
        summary_rows.append({"Common Name": common, "Scientific Name": sci, "Accession": acc, "Status": "No hits", "Total HSPs": 0})
        continue

    df = pd.read_csv(tsv, sep="\t", names=OUTFMT_COLS)
    df.insert(0, "common_name", common)
    df.insert(1, "scientific_name", sci)
    df.insert(2, "accession", acc)
    frames.append(df)

    summary_rows.append({
        "Common Name": common,
        "Scientific Name": sci,
        "Accession": acc,
        "Status": "Completed",
        "Total HSPs": len(df),
        "Unique Queries": df["qseqid"].nunique(),
        "Unique Subject Seqs": df["sseqid"].nunique(),
        "Best E-value": df["evalue"].min(),
        "Max Bitscore": df["bitscore"].max(),
    })

homology_summary_df = pd.DataFrame(summary_rows)
all_hits_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

# Save homology_summary_df to CSV
blast_out_dir.mkdir(parents=True, exist_ok=True)
output_csv = blast_out_dir / "homology_summary.csv"
homology_summary_df.to_csv(output_csv, index=False)
print(f"Saved summary to {output_csv}", flush=True)

homology_summary_df

print((blast_out_dir / "homology_summary.csv").resolve())
