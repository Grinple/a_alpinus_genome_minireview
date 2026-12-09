from src.loaders.load_data import NRange, Dummy, parse_desc, load_genome, load_translated
from src.loaders.install_ncbi_datasets_cli import get_datasets
from src.loaders.install_blast import get_blast
from src.general import BASE_DIR, TAXON_ID, ACCESSION

from Bio import SeqIO
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

import pandas as pd
import numpy as np
import subprocess
import zipfile
import json
import os
from pathlib import Path
import hashlib


DATA_DIR = BASE_DIR / "data"# / f"blastdata_from{TAXON_ID}"
ART_DIR = BASE_DIR / "artifacts" / "task2"
DB_DIR = BASE_DIR / "artifacts" / "db"

(BASE_DIR / "artifacts").mkdir(exist_ok=True)

DATA_DIR.mkdir(exist_ok=True)
ART_DIR.mkdir(exist_ok=True)
DB_DIR.mkdir(exist_ok=True)

DSET_BIN, DFORM_BIN = get_datasets()
BLASTX = get_blast("blastx")
BLASTP = get_blast("blastp")
MAKEBLAST = get_blast("makeblastdb")


ADD_STOPS = True # Decides if stop codons are added into the blast query
WINDOW_NUCL = 300 # Length of windows for 3' and 5',3'-partials


cds_from_genomic, genomic = load_genome()
proteins = load_translated()

proteins = proteins.rename(columns={"_seq": "translated"})
proteins["name"] = proteins["name"].str.slice(4).str.replace({"prot": "cds"})

cds_from_genomic["name"] = cds_from_genomic["name"].str.slice(4)
cds_from_genomic = cds_from_genomic.merge(proteins, on="name", how="left")

cds_from_genomic.drop("locus_tag", axis=1).to_csv(DATA_DIR/"check.csv")

cds_from_genomic.index = cds_from_genomic["name"]
genomic.index = genomic["name"]

chromosome, plasmid = "NZ_CP013745.1", "NZ_CP013746.1"


def fetch_accessions(taxon: str=TAXON_ID, *, force: bool=False) -> Path:
    """
    Pulls metadata about taxon and extracts accesions, excluding ACCESSION. If "force" flag is true, overrides existing accession list.
    """
    acc_file = ART_DIR / "accession_list.txt"

    if acc_file.exists() and not force:
        return acc_file

    print(f"Quering other Arthrobacter genomes (taxon {taxon})...")
    
    summary = subprocess.run(
        f'"{DSET_BIN}" summary genome taxon "{taxon}" --reference --annotated --as-json-lines',
        shell=True,
        capture_output=True,
        text=True,
    ).stdout
    
    accessions = []
    for line in summary.strip().split("\n"):
        if not line.strip():
            continue
        record = json.loads(line)
        acc = record.get("accession")
        if acc and acc != ACCESSION:
            accessions.append(acc)
        elif acc == ACCESSION:
            print(f"Excluded {ACCESSION}")
    
    acc_file.write_text("\n".join(accessions))
    print(f"Found {len(accessions)} accessions, excluded {ACCESSION}.")
    return acc_file


def compile_proteins(acc_file: Path, *, force: bool=False) -> Path:
    """
    Downloads every accession and compiles proteins into .fasta file. If "force" flag is true, overrides existing protein compilation.
    """

    extract_dir = DATA_DIR / "Arthrobacter"
    zip_path = DATA_DIR / "arthrobacter_proteins.zip"
    merged_faa = DB_DIR / "arthrobacter_proteins.fasta"

    if merged_faa.exists() and not force:
        return merged_faa

    needs_prot = (not extract_dir.exists()) or (not any(extract_dir.iterdir()))

    if needs_prot and not zip_path.exists():
        print("Downloading proteins...")
        subprocess.run(
            f'"{DSET_BIN}" download genome accession --inputfile "{acc_file}" --include protein --filename "{zip_path}"',
            check=True,
            shell=True,
        )
    
    print("Downloaded. Extracting...")
    extract_dir.mkdir(exist_ok=True)

    if needs_prot: # Checks if extract_dir is empty or is not present
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(extract_dir)
    
    protein_files = list(extract_dir.rglob("protein.faa"))
    print(f"Extraction finished. Found {len(protein_files)} protein.faa files. Cleaning up and compiling...")

    # Merged file requires cleanup (contains duplicates and other partials).
    
    unique_records, hash_set = [], set()
    for pf in protein_files:
        for rec in SeqIO.parse(pf, "fasta"):
            desc = rec.description
            if ("partial" in desc) or ("hypothetical protein" in desc):
                continue
            seq_hash = hashlib.md5(str(rec.seq).encode()).hexdigest()
            if seq_hash in hash_set:
                continue
            hash_set.add(seq_hash)
            unique_records.append(rec)

    SeqIO.write(unique_records, merged_faa, "fasta")
    print(f"Total amount of unique records: {len(hash_set)}")

    # with open(merged_faa, "w") as out_fh:
    #     for pf in protein_files:
    #         with open(pf) as in_fh:
    #             file_data = in_fh.read()
    #             out_fh.write(file_data)
    #             if not file_data.endswith("\n"):
    #                 out_fh.write("\n")
    
    print(f"Clear FASTA: {merged_faa.relative_to(BASE_DIR)} ({merged_faa.stat().st_size / 1e6:.1f} MB)")
    return merged_faa


def compile_and_run(merged_faa: Path, query_fasta: Path, *, force=False):
    """
    1) makeblastdb -dbtype prot
    2) blastx on CDS in query_fasta
    """
    db_name = DB_DIR / "arthrobacter_prot_db"
    if (not (DB_DIR / "arthrobacter_prot_db.pdb").exists()) or force:
        print("Creating BLAST-database...")
        subprocess.run(
            f'"{MAKEBLAST}" -in "{merged_faa}" -dbtype prot -out "{db_name}" -parse_seqids',
            shell=True,
            check=True,
        )
        print("Done.", end=" ")
    else:
        print("Found BLAST-database.", end=" ")
    
    print("Running BLASTX (time-consuming step)...")
    xml_out = ART_DIR / "blastx_results.xml"
    subprocess.run(
        f'"{BLASTX}" -query "{query_fasta}" -db "{db_name}" -out "{xml_out}" -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads {os.cpu_count() or 1}',
        shell=True,
        check=True,
    )
    
    print(f"Done. Results are saved in {xml_out.relative_to(BASE_DIR)}.")
    return xml_out


def compose_partials(*, force=False) -> Path:
    """
    Takes all CDSs with tag [partial=True] and saves them into a query file.
    """
    parts = cds_from_genomic[cds_from_genomic["partial"] != ""]
    OUT_FILE = ART_DIR / "a_alpinus_partials.fasta"

    if OUT_FILE.exists() and not force:
        return OUT_FILE

    print("Composing partials...")
    records = []
    for idx, row in parts.iterrows():
        records.append(SeqRecord(
            seq=row["_seq"],
            id=idx,
        ))

    SeqIO.write(records, OUT_FILE, "fasta")
    print(f"Partials saved into file {OUT_FILE.relative_to(BASE_DIR)}")

    return OUT_FILE


def translate_past_stop(nt_seq: Seq, *, start: int, end: int, strand: int, skip: int=1) -> Seq:
    """
    Translates from start (`strand=1`) / end (`strand=-1`), skipping first `skip`
    stop codons and stopping on the `skip+1`-th one. Returns result of the translation.
    """
    coding = nt_seq[start:] if strand == 1 else nt_seq[:end].reverse_complement()
    parts = str(coding.translate(to_stop=False)).split('*')
    n_passed = min(skip, len(parts) - 1)
    prot = "".join(parts[:n_passed + 1])
    n_codons = sum(len(p) for p in parts[:n_passed + 1]) + n_passed
    return prot, n_codons


def compose_ext_partials(*, force=False) -> tuple[Path, Path]:
    """
    Takes all CDSs with tag [partial=True], EXTENDS them to a limit and saves them into a query file.
    Extension works as following:
    1) 3'-partials are simply extended until the nearest stop codon, then checked for matches
    2) 5'- and 5',3'-partials are BLASTed raw due to variability of start codons
    """
    parts5 = cds_from_genomic[cds_from_genomic["partial"] == "5'"]
    parts3 = cds_from_genomic[cds_from_genomic["partial"] == "3'"]
    parts53 = cds_from_genomic[cds_from_genomic["partial"] == "5',3'"]

    OUT_FILE_3 = ART_DIR / "a_alpinus_partials_3_ext.fasta"
    OUT_FILE_5 = ART_DIR / "a_alpinus_partials_5_ext.fasta"
    OUT_FILE_53 = ART_DIR / "a_alpinus_partials_53_ext.fasta"

    print("Composing partials...")

    if (not OUT_FILE_3.exists()) or force:
        records_3 = []
        for idx, row in parts3.iterrows():
            start, end, snd = row["location.start"], row["location.end"], row["location.strand"]
            replicone = genomic["_seq"][chromosome] if idx.startswith(chromosome) else genomic["_seq"][plasmid]

            if snd == 1:
                prot = replicone[start:].translate(to_stop=True)
                length = len(prot) * 3 + 3 * int(ADD_STOPS)
                seq = replicone[start:start+length]
            else:
                prot = replicone[:end].reverse_complement().translate(to_stop=True)
                length = len(prot) * 3 + 3 * int(ADD_STOPS)
                seq = replicone[end-length:end].reverse_complement()

            print(f"\nFor 3'-partial {idx}, strand {snd}:\nStart of seq: {row["_seq"]}\nPredicted:    {seq}\nTranslated:   {prot}\n")
            
            records_3.append(SeqRecord(
                seq=prot,
                id=idx,
                description=row["protein"]
            ))

        SeqIO.write(records_3, OUT_FILE_3, "fasta")
        print(f"3'-partials saved into file {OUT_FILE_3.relative_to(BASE_DIR)}")

    if (not OUT_FILE_5.exists()) or force:
        records_5 = []
        for idx, row in parts5.iterrows():
            start, end, snd = row["location.start"], row["location.end"], row["location.strand"]
            replicone = genomic["_seq"][chromosome] if idx.startswith(chromosome) else genomic["_seq"][plasmid]

            if snd == 1:
                seq = replicone[start-WINDOW_NUCL:end]
            else:
                seq = replicone[start:end+WINDOW_NUCL].reverse_complement()

            # print(f"\nFor 5'-partial {idx}, strand {snd}:\nStart of seq: {row["_seq"]}\nPredicted:    {seq}\nTranslated:   {prot}\n")
            
            records_5.append(SeqRecord(
                seq=seq,
                id=idx,
                description=row["protein"]
            ))

        SeqIO.write(records_5, OUT_FILE_5, "fasta")
        print(f"5'-partials saved into file {OUT_FILE_5.relative_to(BASE_DIR)}")
    
    return OUT_FILE_3, OUT_FILE_5


def run_blastp(merged_faa: Path, query_fasta: Path, exit_file: str|Path, *, force=False) -> Path:
    """
    1) makeblastdb -dbtype prot (if not already)
    2) blastp on CDS in query_fasta
    3) save into ART_DIR / exit_file
    """
    db_name = DB_DIR / "arthrobacter_prot_db"
    if (not (DB_DIR / "arthrobacter_prot_db.pdb").exists()) or force:
        print("Creating BLAST-database...")
        subprocess.run(
            f'"{MAKEBLAST}" -in "{merged_faa}" -dbtype prot -out "{db_name}" -parse_seqids',
            shell=True,
            check=True,
        )
        print("Done.", end=" ")
    else:
        print("Found BLAST-database.", end=" ")
    
    print("Running BLASTP (time-consuming step)...")
    xml_out = ART_DIR / exit_file
    subprocess.run(
        f'"{BLASTP}" -query "{query_fasta}" -db "{db_name}" -out "{xml_out}" -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads {os.cpu_count() or 1}',
        shell=True,
        check=True,
    )
    
    print(f"Done. Results are saved in {xml_out.relative_to(BASE_DIR)}.")
    return xml_out


def run_blastx(merged_faa: Path, query_fasta: Path, exit_file: str|Path, *, force=False) -> Path:
    """
    1) makeblastdb -dbtype prot (if not already)
    2) blastp on CDS in query_fasta
    3) save into ART_DIR / exit_file
    """
    db_name = DB_DIR / "arthrobacter_prot_db"
    if (not (DB_DIR / "arthrobacter_prot_db.pdb").exists()) or force:
        print("Creating BLAST-database...")
        subprocess.run(
            f'"{MAKEBLAST}" -in "{merged_faa}" -dbtype prot -out "{db_name}" -parse_seqids',
            shell=True,
            check=True,
        )
        print("Done.", end=" ")
    else:
        print("Found BLAST-database.", end=" ")
    
    print("Running BLASTX (time-consuming step)...")
    xml_out = ART_DIR / exit_file
    subprocess.run(
        f'"{BLASTX}" -query "{query_fasta}" -db "{db_name}" -out "{xml_out}" -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads {os.cpu_count() or 1}',
        shell=True,
        check=True,
    )
    
    print(f"Done. Results are saved in {xml_out.relative_to(BASE_DIR)}.")
    return xml_out


def main(query_fasta: Path|None=None):
    acc_file = fetch_accessions()
    merged_faa = compile_proteins(acc_file)
    if query_fasta is None:
        return None
    compile_and_run(merged_faa, query_fasta)


def main_3_ext(query_fasta: Path|None=None) -> Path:
    acc_file = fetch_accessions()
    merged_faa = compile_proteins(acc_file)
    if query_fasta is None:
        return None
    return run_blastp(merged_faa, query_fasta, "blastp_on_3.xml")


def main_5_ext(query_fasta: Path|None=None) -> Path:
    acc_file = fetch_accessions()
    merged_faa = compile_proteins(acc_file)
    if query_fasta is None:
        return None
    return run_blastx(merged_faa, query_fasta, "blastx_on_5.xml")


if __name__ == "__main__":
    query3, query5 = compose_ext_partials(force=True)
    main_3_ext(query3)