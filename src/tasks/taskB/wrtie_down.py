from src.loaders.load_data import NRange, Dummy, parse_desc, load_genome, load_translated
from src.loaders.install_ncbi_datasets_cli import get_datasets
from src.loaders.install_blast import get_blast
from src.general import BASE_DIR, TAXON_ID, ACCESSION
from src.tasks.taskB.locate_pseudos import main_3_ext, main_5_ext, compose_ext_partials, WINDOW_NUCL

from Bio import SeqIO
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation, FeatureLocation
from Bio.SeqRecord import SeqRecord
from Bio.Blast import NCBIXML

import pandas as pd
import numpy as np
from pathlib import Path
from typing import Generator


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


def parse_results():
    pass


def parse_blastp_partials(
    *xml_paths: Path,
    cds_df: pd.DataFrame,
    ext_fasta: Path,
    min_identity: float=50.0,
    top_n: int=1,
) -> pd.DataFrame:
    """
    Разбирает BLASTP XML по partial CDS, собирает метрики HSP,
    выбирает лучшие хиты и возвращает таблицу с предложениями по координатам.

    Параметры
    ----------
    xml_path : Path
        Путь к blastp_on_3.xml.
    cds_df : pd.DataFrame
        cds_from_genomic (должен содержать location.start, location.end, location.strand, _seq).
    min_identity : float
        Минимальная identity (в %), ниже которой хит не рассматривается как значимый.
    top_n : int
        Сколько лучших HSP на запрос сохранять в итоговой таблице.

    Возвращает
    ----------
    pd.DataFrame
        Колонки: query, hit_id, evalue, bits, identity, coverage,
                 query_start, query_end, sbjct_start, sbjct_end,
                 suggested_start, suggested_end, strand, note.
    """
    query_lengths = {rec.id: len(rec.seq) for rec in SeqIO.parse(ext_fasta, "fasta")}
    rows = []

    for xml_path in xml_paths:
        with open(xml_path, "r") as fin:
            records: Generator[NCBIXML.Blast] = NCBIXML.parse(fin)

            for record in records:
                query_id, query_desc = record.query.split()[0], ' '.join(record.query.split()[1:])

                cds_row = cds_df.loc[query_id]
                start, end, snd = cds_row["location.start"], cds_row["location.end"], cds_row["location.strand"]
                query_len = len(cds_row["_seq"]) // 3  # длина белка запроса

                orig_prot_len = (
                    len(cds_row["translated"]) if "translated" in cds_row
                    else len(cds_row["_seq"]) // 3
                )

                ext_prot_len = query_lengths[query_id]
                ext_nt_len = 3 * ext_prot_len

                # Координаты продлённой версии в геноме
                if snd == 1:
                    ext_start, ext_end = start, start + ext_nt_len
                    ext_3p, orig_3p = ext_end, end
                else:
                    ext_start, ext_end = end - ext_nt_len, end
                    ext_3p, orig_3p = ext_start, start
                ext_delta_nt = abs(ext_3p - orig_3p)

                base = {
                    "query": query_id,
                    "description": query_desc,
                    "strand": snd,
                    "orig_start": start, "orig_end": end,
                    "ext_start": ext_start, "ext_end": ext_end,
                    "orig_prot_len": orig_prot_len,
                    "ext_prot_len": ext_prot_len,
                    "ext_delta_nt": ext_delta_nt,
                }

                hits: list[dict] = []
                aligns: list[NCBIXML.Alignment] = record.alignments
                
                for alignment in aligns:
                    for hsp in alignment.hsps:
                        if hsp.align_length == 0:
                            continue
                        identity = 100.0 * hsp.identities / hsp.align_length
                        if identity < min_identity:
                            continue
                        hits.append({
                            "hit_id": alignment.hit_id,
                            "hit_def": alignment.hit_def,
                            "evalue": hsp.expect,
                            "bits": hsp.bits,
                            "identity": identity,
                            "positives": 100.0 * hsp.positives / hsp.align_length,
                            "coverage": 100.0 * hsp.align_length / ext_prot_len,
                            "gaps": hsp.gaps,
                            "query_start": hsp.query_start,
                            "query_end": hsp.query_end,
                            "sbjct_start": hsp.sbjct_start,
                            "sbjct_end": hsp.sbjct_end,
                            "align_length": hsp.align_length,
                        })

                if not hits:
                    rows.append({
                        **base, "hit_id": None, "hit_def": None, "evalue": None, "bits": None,
                        "identity": None, "positives": None, "coverage": None,
                        "gaps": None, "query_start": None, "query_end": None,
                        "sbjct_start": None, "sbjct_end": None,
                        "ext_supported_nt": 0,
                        "suggested_start": ext_start, "suggested_end": ext_end,
                        "note": "no significant hits; extension NOT validated",
                    })
                    continue

                # Сортировка: e-value ↑, bits ↓, identity ↓
                hits.sort(key=lambda h: (h["evalue"], -h["bits"], -h["identity"]))

                for h in hits[:top_n]:
                    q_s, q_e = h["query_start"], h["query_end"]

                    # Сколько нт продления реально попало в это выравнивание.
                    # q_e/q_s трактуем как позиции в продлённом белке (0- или
                    # 1-based — на результат влияет незначительно, см. ниже).
                    overlap = max(0, min(q_e, ext_prot_len) - max(q_s, orig_prot_len))
                    ext_supported_nt = 3 * overlap

                    full_support = (ext_delta_nt == 0) or (ext_supported_nt >= ext_delta_nt - 3)
                    sbjct_extends = h["sbjct_end"] > q_e

                    notes = []
                    if ext_delta_nt == 0:
                        notes.append("extension=0 (stop); hit validates original CDS")
                    elif full_support:
                        notes.append(
                            f"extension validated ({ext_supported_nt}/{ext_delta_nt} nt covered)"
                        )
                    else:
                        notes.append(
                            f"only {ext_supported_nt}/{ext_delta_nt} nt of extension "
                            f"covered; {ext_delta_nt - ext_supported_nt} nt unsupported"
                        )
                    if sbjct_extends:
                        notes.append(
                            f"subject extends past query_end by ~{(h['sbjct_end'] - q_e) * 3} nt - "
                            f"found stop codon might be premature"
                        )

                    rows.append({
                        **base,
                        "hit_id": h["hit_id"], "hit_def": h["hit_def"],
                        "evalue": h["evalue"], "bits": h["bits"],
                        "identity": h["identity"], "positives": h["positives"],
                        "coverage": h["coverage"], "gaps": h["gaps"],
                        "query_start": q_s, "query_end": q_e,
                        "sbjct_start": h["sbjct_start"], "sbjct_end": h["sbjct_end"],
                        "ext_supported_nt": ext_supported_nt,
                        "suggested_start": ext_start, "suggested_end": ext_end,
                        "note": "; ".join(notes),
                    })

    df = pd.DataFrame(rows)
    return df


START_CODONS = {"ATG", "GTG", "TTG"}
STOP_CODONS  = {"TAA", "TAG", "TGA"}


def parse_blastx_5partials(
    *xml_paths: Path,
    cds_df: pd.DataFrame,
    ext_fasta: Path,
    window_nucl: int=WINDOW_NUCL,   # должен совпадать с WINDOW_NUCL в compose_ext_partials
    min_identity: float=50.0,
    top_n: int=1,
) -> pd.DataFrame:
    """
    Parse BLASTX XML for 5'-partial CDS and propose new 5' boundaries.

    For each query (nucleotide window in coding orientation):
      1. Take top-N HSPs by (evalue ↑, bits ↓, identity ↓).
      2. If the alignment starts upstream of the annotated CDS start,
         scan upstream in-frame for a start codon (before hitting a stop).
      3. Report the farthest upstream start codon as the new 5' boundary.
    """
    windows = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(ext_fasta, "fasta")}
    rows = []

    for xml_path in xml_paths:
        with open(xml_path, 'r') as fin:
            for record in NCBIXML.parse(fin):
                query_id = record.query.split()[0]
                if query_id not in windows or query_id not in cds_df.index:
                    continue

                cds_row   = cds_df.loc[query_id]
                orig_start = int(cds_row["location.start"])
                orig_end   = int(cds_row["location.end"])
                snd        = int(cds_row["location.strand"])

                window_seq = windows[query_id]
                # Восстанавливаем границы окна из РЕАЛЬНОЙ длины (устойчиво к клэмпу)
                if snd == 1:
                    w_start = max(0, orig_start - window_nucl)
                    w_end   = w_start + len(window_seq)
                else:
                    w_start = orig_start
                    w_end   = w_start + len(window_seq)

                base = {
                    "query": query_id,
                    "description": record.query,
                    "strand": snd,
                    "orig_start": orig_start, "orig_end": orig_end,
                    "w_start": w_start, "w_end": w_end,
                }

                hits = []
                for alignment in record.alignments:
                    for hsp in alignment.hsps:
                        if hsp.align_length == 0:
                            continue
                        identity = 100.0 * hsp.identities / hsp.align_length
                        if identity < min_identity:
                            continue

                        q_start_nt = hsp.query_start - 1   # 0-based
                        q_end_nt   = hsp.query_end

                        # 5'-граница в геномных координатах
                        if snd == 1:
                            aln_5p = w_start + q_start_nt
                            extends_upstream = aln_5p < orig_start
                        else:
                            aln_5p = w_end - q_start_nt
                            extends_upstream = aln_5p > orig_end

                        hits.append({
                            "hit_id": alignment.hit_id,
                            "hit_def": alignment.hit_def,
                            "evalue": hsp.expect,
                            "bits": hsp.bits,
                            "identity": identity,
                            "positives": 100.0 * hsp.positives / hsp.align_length,
                            "q_start_nt": q_start_nt, "q_end_nt": q_end_nt,
                            "sbjct_start": hsp.sbjct_start, "sbjct_end": hsp.sbjct_end,
                            "aln_5p": aln_5p,
                            "extends_upstream": extends_upstream,
                            "at_window_edge": q_start_nt < 5,
                        })

                if not hits:
                    rows.append({
                        **base, "hit_id": None, "evalue": None, "bits": None,
                        "identity": None, "positives": None,
                        "q_start_nt": None, "q_end_nt": None,
                        "sbjct_start": None, "sbjct_end": None, "aln_5p": None,
                        "suggested_start": orig_start, "suggested_end": orig_end,
                        "note": "no significant hits; 5' boundary kept",
                    })
                    continue

                hits.sort(key=lambda h: (h["evalue"], -h["bits"], -h["identity"]))

                for h in hits[:top_n]:
                    notes = []
                    proposed_start, proposed_end = orig_start, orig_end

                    if h["at_window_edge"]:
                        notes.append(
                            f"alignment starts at window pos {h['q_start_nt']}; "
                            f"true 5' end may be beyond window — increase WINDOW_NUCL"
                        )

                    if not h["extends_upstream"]:
                        notes.append("alignment does not reach upstream of annotated start; kept")
                    else:
                        # Ищем in-frame старт-кодон, идя вверх от начала выравнивания
                        scan_pos = h["q_start_nt"]
                        best_pos, best_codon = None, None
                        hit_window_start = False
                        while scan_pos >= 0:
                            codon = window_seq[scan_pos:scan_pos + 3]
                            if codon in STOP_CODONS:
                                break
                            if codon in START_CODONS:
                                best_pos, best_codon = scan_pos, codon  # farthest upstream
                            if scan_pos - 3 < 0:
                                hit_window_start = True
                                break
                            scan_pos -= 3

                        if best_pos is not None:
                            if snd == 1:
                                new_boundary = w_start + best_pos
                                proposed_start = new_boundary
                                extension = orig_start - new_boundary
                            else:
                                new_boundary = w_end - best_pos
                                proposed_end = new_boundary
                                extension = new_boundary - orig_end

                            if extension > 0:
                                notes.append(
                                    f"5' extended by {extension} nt; start codon {best_codon} "
                                    f"at genome pos {new_boundary}"
                                )
                            else:
                                notes.append(
                                    f"start codon {best_codon} found, but no net extension"
                                )

                            if hit_window_start and best_pos == 0:
                                notes.append(
                                    "start codon at window start; may be further upstream"
                                )
                        else:
                            if hit_window_start:
                                notes.append(
                                    "no in-frame start codon found before window start; "
                                    "extend WINDOW_NUCL"
                                )
                            else:
                                notes.append(
                                    "in-frame stop hit before any start codon; "
                                    "no upstream extension possible"
                                )

                    rows.append({
                        **base,
                        "hit_id": h["hit_id"], "hit_def": h["hit_def"],
                        "evalue": h["evalue"], "bits": h["bits"],
                        "identity": h["identity"], "positives": h["positives"],
                        "q_start_nt": h["q_start_nt"], "q_end_nt": h["q_end_nt"],
                        "sbjct_start": h["sbjct_start"], "sbjct_end": h["sbjct_end"],
                        "aln_5p": h["aln_5p"],
                        "suggested_start": proposed_start, "suggested_end": proposed_end,
                        "note": "; ".join(notes),
                    })

    return pd.DataFrame(rows)


if __name__ == "__main__":
    query, q5 = compose_ext_partials(force=True)
    result_3 = main_3_ext(query)
    result_5 = main_5_ext(q5)
    print("Analyzing the results (3'-partials)...")
    table3 = parse_blastp_partials(
        result_3,
        cds_df=cds_from_genomic,
        ext_fasta=query,
        top_n=1,
    )
    print("Done!")
    print(table3.head())
    table3.to_csv(ART_DIR / "partials_summary.csv")
    
    print("Analyzing the results (5'-partials)...")
    table5 = parse_blastx_5partials(
        result_5,
        cds_df=cds_from_genomic,
        ext_fasta=q5,
        top_n=1,
    )
    print("Done!")
    print(table5.head())
    table5.to_csv(ART_DIR / "partials5_summary.csv")
    print(len(genomic["_seq"][plasmid]), len(genomic["_seq"][chromosome]))

