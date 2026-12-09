from src.loaders.load_data import load_genome, load_rnas
from src.general import BASE_DIR

from Bio.Seq import Seq
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation
from RNA import duplexfold

import pandas as pd
import numpy as np
# from pomegranate.hmm import DenseHMM
# from pomegranate.distributions import Categorical

from itertools import product
from operator import itemgetter
from random import sample
from typing import Iterable, Any
from copy import deepcopy


OBS_LENGTH = 20 # Length of a window for finding Shine-Dalgarno sequence (SD)
BINDING_SITE = 22 # 16S rRNA uses its 3' end to bind with SD and other CDS-starting motifs.
                  # This constant determines the length of 3' terminus participating in
                  # this process.
ENCODER = {"A": 0, "C": 1, "G": 2, "T": 3}
DECODER = "ACGT"


ART_DIR = BASE_DIR / "artifacts" / "task3"
(BASE_DIR / "artifacts").mkdir(exist_ok=True)

cds_from_genomic, genomic = load_genome()
rna_from_genomic = load_rnas()

cds_from_genomic["name"] = cds_from_genomic["name"].str.slice(4)
cds_from_genomic.index = cds_from_genomic["name"]
genomic.index = genomic["name"]

rna_from_genomic["name"] = rna_from_genomic["name"].str.slice(4)
rna_from_genomic.index = rna_from_genomic["name"]

chromosome, plasmid = "NZ_CP013745.1", "NZ_CP013746.1"
rrna_16s = "NZ_CP013745.1_rrna_MB46_RS00005_1"

seq_16s = str(rna_from_genomic["_seq"][rrna_16s])[-BINDING_SITE:]


def get_precdss(
    table: pd.DataFrame,
    seq: Seq,
    *,
    length: int = 40,
    skip_wrapped: bool = True,
) -> list[Seq]:
    """
    Returns upstream cuts of `length` nt ending with the start codon of each CDS.

    For + strand: [start - (length-3), start + 3) of the genome.
    For - strand: [end - 3, end + (length-3)) reverse-complemented.
    Wrapped CDSs (start > end) are skipped.

    A cut is kept only if it does not overlap any other CDS in `table`.
    """
    n = len(seq)
    offset = length - 3
    dtt = table.reset_index(drop=True)

    # 1. Drop wrapped CDSs and collect all CDS intervals for overlap checks
    intervals: list[tuple[int, int]] = []
    for _, row in dtt.iterrows():
        s, e = int(row["location.start"]), int(row["location.end"])
        if skip_wrapped and s > e:
            continue
        intervals.append((s, e))

    intervals.sort()
    res: list[Seq] = []

    for idx, row in dtt.iterrows():
        s, e = int(row["location.start"]), int(row["location.end"])
        snd = int(row["location.strand"])
        if skip_wrapped and s > e:
            continue

        if snd == 1:
            lo, hi = s - offset, s + 3
        else:
            lo, hi = e - 3, e + offset
            if hi > n:
                continue

        if lo < 0 or hi > n:
            continue

        overlaps = False
        for (os_, oe_) in intervals:
            if (os_, oe_) == (s, e):
                continue
            if lo < oe_ and hi > os_:
                overlaps = True
                break
        if overlaps:
            continue

        loc = SimpleLocation(lo, hi, strand=snd)
        res.append(loc.extract(seq))
    return res


def get_precdss_with_names(
    table: pd.DataFrame,
    seq: Seq,
    *,
    length: int = 40,
    skip_wrapped: bool = True,
) -> tuple[list[Seq], list[str]]:
    """
    Returns upstream cuts of `length` nt ending with the start codon of each CDS
    and names of unskipped CDSs.

    For + strand: [start - (length-3), start + 3) of the genome.
    For - strand: [end - 3, end + (length-3)) reverse-complemented.
    Wrapped CDSs (start > end) are skipped.

    A cut is kept only if it does not overlap any other CDS in `table`.
    """
    n = len(seq)
    offset = length - 3
    dtt = table.reset_index(drop=True)

    # 1. Drop wrapped CDSs and collect all CDS intervals for overlap checks
    intervals: list[tuple[int, int]] = []
    for _, row in dtt.iterrows():
        s, e = int(row["location.start"]), int(row["location.end"])
        if skip_wrapped and s > e:
            continue
        intervals.append((s, e))

    intervals.sort()
    res: list[Seq] = []
    names: list[str] = []

    for idx, row in dtt.iterrows():
        s, e = int(row["location.start"]), int(row["location.end"])
        snd = int(row["location.strand"])
        if skip_wrapped and s > e:
            continue

        if snd == 1:
            lo, hi = s - offset, s + 3
        else:
            lo, hi = e - 3, e + offset
            if hi > n:
                continue

        if lo < 0 or hi > n:
            continue

        overlaps = False
        for (os_, oe_) in intervals:
            if (os_, oe_) == (s, e):
                continue
            if lo < oe_ and hi > os_:
                overlaps = True
                break
        if overlaps:
            continue

        loc = SimpleLocation(lo, hi, strand=snd)
        res.append(loc.extract(seq))
        names.append(row["name"])
    return res, names


class MarkovChainUnused:
    """
    Generates encoded sequences by the occurence matrices from scratch.
    Sequences are encoded **from left to right**.
    It is necessary for encoder to have values from `0` to `len(encoder)-1`,
    otherwise errors might occur.
    """
    def encode(self, seq: Iterable[Any]) -> int:
        return sum((self.K ** idx) * self.encoder[val] for idx, val in enumerate(seq))

    def __init__(self, *occ_matrices: dict[Iterable[Any],int], encoder: dict[Any,int] | list[int]):
        assert {i for om in occ_matrices for entry in om.keys() for i in entry} \
            <= set(encoder.keys()), "all values in the occurence matrix must be present in the encoder"
        assert all(len(set(len(entry) for entry in om.keys())) == 1 for om in occ_matrices), \
            "all entries in each occurence matrix must be of same length"
        assert all(len(om.keys()[0]) == idx + 1 for idx, om in enumerate(occ_matrices)), \
            "occurence matrices have to have entry sizes 1, 2, 3, ..."
        
        self.D: int = len(encoder)
        self.K: int = len(occ_matrices[-1].keys()[0])

        assert sorted(list(encoder.values())) == list(range(self.D)), \
            "encoder has to have values from 0, 1, 2, ..."

        self.encoder: dict[Any, int] | list[int] = encoder
        if type(encoder) == dict:
            self.decoder: dict[int, Any] | None = {v: k for k, v in encoder.items()} \
                if len(set(encoder.values())) == len(encoder.values()) else None
        else:
            self.decoder: dict[int, int] | None = {v: k for k, v in enumerate(encoder)} \
                if len(set(encoder)) == len(encoder) else None
        self.matrices: list[np.ndarray] = [np.zeros(self.D ** i, self.D) for i in range(self.K)]

        for idx, matrix in enumerate(occ_matrices):
            for entry, occ in matrix.items():
                self.matrices[idx][self.encode(entry[:-1]), self.encode(entry[-1])] = occ
            self.matrices[idx] /= np.expand_dims(self.matrices[idx].sum(axis=1), axis=-1)

    def sample(self, *, n: int=1000, k: int=OBS_LENGTH, seed: int=42):
        pass


# In the middle of writing the class above, the author came up with a brilliant
# idea that adding 2 more nucleotides of context would turn out even better for
# generating samples than generating them from scratch, while also removing the
# need for complex logic of generating first, second, e.g. nucleotides.


class MarkovChain:
    """
    Generates encoded sequences by the occurence matrices with a certain "primer".
    Sequences are encoded **from left to right**.
    It is necessary for encoder to have values from `0` to `len(encoder)-1`,
    otherwise errors might occur.
    """
    def encode(self, seq: Iterable[Any]) -> int:
        return sum((self.D ** idx) * self.encoder[val] for idx, val in enumerate(seq))

    def decode_one(self, cidx: int) -> Any:
        return self.decoder[cidx]

    def __init__(self, occ_matrix: dict[Iterable[Any],int], encoder: dict[Any,int] | list[int]):
        assert {i for entry in occ_matrix.keys() for i in entry} \
            <= set(encoder.keys()), "all values in the occurence matrix must be present in the encoder"
        assert len(set(len(entry) for entry in occ_matrix.keys())) == 1, \
            "all entries in each occurence matrix must be of same length"
        
        self.D: int = len(encoder)
        self.K: int = len(next(iter(occ_matrix)))

        assert sorted(list(encoder.values())) == list(range(self.D)), \
            "encoder has to have values from 0, 1, 2, ..."

        self.encoder: dict[Any, int] | list[int] = encoder
        if type(encoder) == dict:
            self.decoder: dict[int, Any] | None = {v: k for k, v in encoder.items()} \
                if len(set(encoder.values())) == len(encoder.values()) else None
        else:
            self.decoder: dict[int, int] | None = {v: k for k, v in enumerate(encoder)} \
                if len(set(encoder)) == len(encoder) else None
        self.matrix: np.ndarray = np.zeros((self.D ** (self.K - 1), self.D))

        for entry, occ in occ_matrix.items():
            self.matrix[self.encode(entry[:-1]), self.encode(entry[-1])] = occ
        self.matrix /= np.expand_dims(self.matrix.sum(axis=1), axis=-1)
        self.matrix = self.matrix.cumsum(axis=1)

    def sample(self, primer: Iterable[Any], *, N: int=1000, K: int=OBS_LENGTH, seed: int | None=42) -> Iterable[Any]:
        """
        Randomly extends `N` sequences starting with `primer` by `K` elements.
        Choose `seed` if you need to replicate the results precisely.
        """
        assert len(primer) >= self.K - 1, "primer is too short for this chain"

        rnd = np.random.default_rng(seed=seed if seed is not None else np.random.randint(0, 500))
        seqs = [deepcopy(primer) for i in range(N)]
        cur = np.array([self.encode(primer[-self.K+1:]) for i in range(N)], dtype=int)

        for i in range(K):
            res = np.argmax(np.take(self.matrix, cur, axis=0) > rnd.random((N, 1)), axis=1)
            seqs = list(map(type(primer).__add__, seqs, map(self.decode_one, res)))
            cur = cur // self.D + res * (self.D ** (self.K - 2))

        return seqs


def exclude_cdss_and_get_trimers(
    replicon: str,
    *,
    include_partial: bool = True,
    upstream_exclude: int = 0,
) -> dict[str, int]:
    """
    Returns trimer counts of non-coding DNA in the given replicon.

    Parameters
    ----------
    replicon : str
        Replicon name, e.g. "NZ_CP013745.1" (saved as `chromosome`).
    include_partial : bool
        If True (default), partial CDSs are masked as full ones.
    upstream_exclude : int
        If > 0, additionally masks `upstream_exclude` nt immediately upstream
        of every CDS (in coding orientation). Set to e.g. 20 to remove
        SD-like signals from the background.

    Returns
    -------
    dict[str, int]
        Trimer count dict, e.g. {"AAA": 1234, ...}. Includes all entries.

    Warning
    -------
    Wrapping CDSs are dropped due to poorly implemented logic of
    composing `cds_from_genomic` table. If the damage to statistics caused by
    this approach is considered too high, fixing it might require writing another
    CDS table parser.
    """
    seq = str(genomic["_seq"][replicon])
    n = len(seq)

    # --- 1. Build coding mask ---
    mask = np.zeros(n, dtype=bool)
    cds = cds_from_genomic[cds_from_genomic["name"].str.startswith(replicon)]
    if not include_partial:
        cds = cds[cds["partial"] == ""]

    for _, row in cds.iterrows():
        start, end, snd = row["location.start"], row["location.end"], row["location.strand"]
        if start == 0 and end == n:
            print(f"Warning: met CDS spanning from 0 to {n} (size of replicone). "
                  f"Might be a result of bad annotation of wrapping CDS. "
                  f"Inspect manually.")
            continue
        elif start < end:
            mask[start:end] = True
        else:
            mask[:end] = True
            mask[start:] = True

        if upstream_exclude > 0:
            if snd == 1:
                mask[max(0, start - upstream_exclude):start] = True
            else:
                mask[end:min(n, end + upstream_exclude)] = True

    # --- 2. Encode sequence (fast, vectorized) ---
    lookup = np.full(256, -1, dtype=np.int8)
    for c, i in ENCODER.items():
        lookup[ord(c)] = i
    arr = lookup[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]

    # --- 3. Valid trimer positions: all 3 positions non-coding and ACGT ---
    valid = (arr[:-2] >= 0) & (arr[1:-1] >= 0) & (arr[2:] >= 0)
    valid &= ~mask[:-2] & ~mask[1:-1] & ~mask[2:]

    # --- 4. Count trimers (vectorized) ---
    trimer_idx = (
        arr[:-2][valid].astype(np.int64) * 16
        + arr[1:-1][valid].astype(np.int64) * 4
        + arr[2:][valid].astype(np.int64)
    )
    counts = np.bincount(trimer_idx, minlength=64)

    # --- 5. Convert to dict ---
    result = {}
    for idx, cnt in enumerate(counts):
        trimer = DECODER[(idx >> 4) & 3] + DECODER[(idx >> 2) & 3] + DECODER[idx & 3]
        result[trimer] = int(cnt)
    return result


def run_against(seq1: Seq|str, seq2: Seq|str=seq_16s) -> float:
    return duplexfold(str(seq1), str(seq2)).energy


def build_distr(sample: list[Iterable[Any]]) -> np.ndarray[float]:
    """
    For `sample` returns an ndarray of negative Gibbs energy
    (so the more the better).
    """
    return np.sort(-np.array(list(map(run_against, sample))))


def build_db(sample: list[Iterable[Any]]) -> np.ndarray[float]:
    """
    For `sample` returns an ndarray of negative Gibbs energy
    (so the more the better) **and does not sort it**.
    """
    return -np.array(list(map(run_against, sample)))


def main1():
    print("Counting trimers...")
    chr, pld = exclude_cdss_and_get_trimers(chromosome), exclude_cdss_and_get_trimers(plasmid)
    # print(chr, pld)
    total_occ = {k: chr[k] + pld[k] for k in chr.keys()}
    print("Done!", total_occ, sep='\n')
    chain = MarkovChain(total_occ, ENCODER)
    R = chain.sample("AT", N=1000000, K=20, seed=42)
    for idx, val in enumerate(chain.sample("AT", N=20, K=30, seed=42)):
        print(idx, val, sep=': ')


def main():
    print("Counting trimers...")
    chr, pld = exclude_cdss_and_get_trimers(chromosome), exclude_cdss_and_get_trimers(plasmid)
    total_occ = {k: chr[k] + pld[k] for k in chr.keys()}

    print("Done! Generating samples...")
    chain = MarkovChain(total_occ, ENCODER)
    _N = 10000
    R = {(i+j): chain.sample(i+j, N=_N, seed=42) for i in DECODER for j in DECODER}
    print(f"Done! Generated {_N} samples of length {OBS_LENGTH+2} "
          f"for every DNA dimer.")
    
    print(f"Building distributions on these samples...")
    distr = {k: build_distr(v) for k, v in R.items()}

    print(f"Done! Loading sites before non-partial CDSs of length {OBS_LENGTH}...")
    sites = [
        seq for replicone in [chromosome, plasmid]
        for seq in get_precdss(
            cds_from_genomic[cds_from_genomic["name"].str.startswith(replicone)],
            genomic["_seq"][replicone],
            length=OBS_LENGTH + 2, # +2 to add the "primer"
        )
    ]
    print("Done! Calculating P-values...")
    
    opp_values = []
    by_dimers = {(i+j): [x for x in sites if x.startswith(i+j)] for i in DECODER for j in DECODER}

    for primer, targets in by_dimers.items():
        tdist = build_distr(targets)
        opp_values.extend(distr[primer].searchsorted(tdist, side="left") / distr[primer].shape[0])

    p_values = 1 - np.array(opp_values)

    print("Done! Statistics of P-values:")
    print(f"Mean:   {p_values.mean():.3f}")
    print(f"Range:  {p_values.min():.3f} - {p_values.max():.3f}")
    print(f"Median: {np.percentile(p_values, 50.0):.3f}")
    print(f"Out of the confidence interval (p-value < 0.05): {(p_values < 0.05).sum()} / {p_values.shape[0]}")


def alt_main():
    print("Counting trimers...")
    chr, pld = exclude_cdss_and_get_trimers(chromosome), exclude_cdss_and_get_trimers(plasmid)
    total_occ = {k: chr[k] + pld[k] for k in chr.keys()}

    print("Done! Generating samples...")
    chain = MarkovChain(total_occ, ENCODER)
    _N = 10000
    R = {(i+j): chain.sample(i+j, N=_N, seed=42) for i in DECODER for j in DECODER}
    print(f"Done! Generated {_N} samples of length {OBS_LENGTH+2} "
          f"for every DNA dimer.")
    
    print(f"Building distributions on these samples...")
    distr = {k: build_distr(v) for k, v in R.items()}

    print(f"Done! Loading sites before non-partial CDSs of length {OBS_LENGTH}...")
    sites = [
        (seq, idx) for replicone in [chromosome, plasmid]
        for seq, idx in zip(*get_precdss_with_names(
            cds_from_genomic[cds_from_genomic["name"].str.startswith(replicone)],
            genomic["_seq"][replicone],
            length=OBS_LENGTH + 2, # +2 to add the "primer"
        ))
    ]
    print("Done! Calculating P-values...")
    
    opp_values = []
    p_names = []
    by_dimers = {(i+j): [(x, y) for x, y in sites if x.startswith(i+j)] for i in DECODER for j in DECODER}

    for primer, targets in by_dimers.items():
        tdist = build_db([x for x, y in targets])
        opp_values.extend(distr[primer].searchsorted(tdist, side="left") / distr[primer].shape[0])
        p_names.extend([y for x, y in targets])

    p_values = 1 - np.array(opp_values)

    print("Done! Statistics of P-values:")
    print(f"Mean:   {p_values.mean():.3f}")
    print(f"Range:  {p_values.min():.3f} - {p_values.max():.3f}")
    print(f"Median: {np.percentile(p_values, 50.0):.3f}")
    print(f"Out of the confidence interval (p-value < 0.05): {(p_values < 0.05).sum()} / {p_values.shape[0]}")

    ART_DIR.mkdir(exist_ok=True)
    file_path = ART_DIR / "cdss_p_values.csv"

    pd.DataFrame({
        "name": p_names,
        "p_value": p_values,
    }).to_csv(file_path)
    print(f"Results saved in {file_path.relative_to(BASE_DIR)}")


if __name__ == "__main__":
    alt_main()
    print(seq_16s)
    # print(duplexfold("AAATTT", "AAATTT").energy)