print("Loading modules...")
from src.loaders.load_data import load_genome, parse_desc
from src.general import BASE_DIR

from Bio.Seq import Seq
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation

import pandas as pd
import numpy as np
import torch
from pomegranate.hmm import DenseHMM
from pomegranate.distributions import Categorical

from itertools import product
from operator import itemgetter
from random import sample
print("All modules loaded\n")


ORDER = ['A', 'C', 'G', 'T']
K_MERS = 3
HIDDEN_STATES = 4


def get_precdss(table: pd.DataFrame, seq: Seq, *, length: int=40) -> list[Seq]:
    """
    Given the CDSs table, returns cuts from the original genome of given length ending with a start codon of corresponding of a non-partial (but possibly pseudo) CDS, so that the cuts don't intersect with a previous CDS.
    """
    offset = length - 3
    print(table.shape[0])
    dtt = table.reset_index(drop=True)
    col, rolled = dtt["location.start"] - offset, dtt["location.end"].cummax().shift(1, fill_value=0)
    tt = dtt[(col >= rolled) & (dtt["partial"] == "")]
    res = []
    for idx, row in tt.iterrows():
        sl = SimpleLocation(
            int(row["location.start"] - offset),
            int(row["location.start"] + 3),
            strand=int(row["location.strand"])
        )
        res.append(sl.extract(seq))
    return res


def seq2encoded_triplets(sequences: list[Seq | str]) -> list[np.array]:
    """
    For every sequence in the list returns an np.array of the encoded intersecting triplets.
    """
    res = []
    for seq in sequences:
        res.append(np.array([[ORDER.index(a)*16 + ORDER.index(b)*4 + ORDER.index(c)]
                             for a, b, c in zip(seq[:-2], seq[1:-1], seq[2:])]))
    return res


# Constructing sparse tensor
base = torch.tensor([
    [1, 2, 3, 4],
    [5, 6, 7, 8],
    [9, 10, 11, 12],
    [13, 14, 15, 16],
])
assert tuple(base.shape) == (HIDDEN_STATES, HIDDEN_STATES)
def construct_edges() -> torch.tensor:
    _R = 4 ** K_MERS
    columns = torch.tensor(range(_R), dtype=int).reshape(1, -1)
    rows = torch.tensor(range(_R), dtype=int).reshape(-1, 1)
    likes = ((rows & (_R // 4 - 1)) == (columns >> 2)).to(dtype=int)
    return torch.repeat_interleave(likes, HIDDEN_STATES, dim=0).repeat_interleave(HIDDEN_STATES,
                dim=1) * base.repeat((_R, _R))


starts = [1, 0, 0, 0]
edges = [
    [.9, .1, 0, 0], # Ordinary zone
    [0, .6, .4, 0], # Shine-Dalgarno sequence
    [0, 0, .3, .7], # Spacer
    [0, 0, 0, 0],   # Start of CDS (start codon)
]
ends = [0, 0, 0, 1] # We assume that all non-partial CDSs are correctly annotated,
                    # therefore start codon always marks the start of a CDS
d1 = Categorical([[1/65]*63+[2/65]]) # Ordinary zone /AND spacer
d2 = Categorical([[1/64]*64]) # SD
d3 = Categorical([[1/65]*63+[2/65]]) # Start
d4 = Categorical([[1/64]*64]) # Spacer

model = DenseHMM(
    distributions=[d1, d2, d4, d3],
    starts=starts,
    ends=ends,
    edges=edges, 
    verbose=True,
    inertia=0.1,
)
model.starts.frozen = True
model.ends.frozen = True

cds_from_genomic, genomic = load_genome()
cds_from_genomic["name"] = cds_from_genomic["name"].str.slice(4)
cds_from_genomic.index = cds_from_genomic["name"]
genomic.index = genomic["name"]

chromosome, plasmid = "NZ_CP013745.1", "NZ_CP013746.1"


def main1():
    # samples = [
    #     "ACGATCGATCGATCGATCGTAGCTAAGGAGGATCGTATG",  # SD=AGGAGG, sp=ATCGT, start=ATG
    #     "GCATCGATCGATCGATCGTAGCTAGAGGAGGTCAATATG",   # sp=TCAAT
    #     "ATCGATCGATCGTAGCTAGCTAGCTAGGAGGTTGATGTG",   # start=GTG
    #     "CGTAGCTAGCTAGCTAGCTAGCTAGGGAGGTTAACGATG",   # SD=GGAGG, sp=TTAACG
    #     "GCTAGCTAGCTAGCTAGCTAGCTAGAGGAGGATTGCATG",   # sp=ATTGC
    #     "TAGCTAGCTAGCTAGCTAGCTAGCAGGAGGTATGTAATG",   # SD=AGGAGGT, sp=ATGTA
    #     "GATCGATCGATCGATCGATCGATAGGAGGTGAATCGATG",  # sp=TGAATCG
    #     "ATCGATCGATCGATCGATCGATCGAAGGAGGGTTCGTTG",   # start=TTG
    #     "ACGATCGTAGCTAGCTAGCTAGCTAGGAGGTTAATCATG",  # sp=TTAATC
    #     "CTAGCTAGCTAGCTAGCTAGCTAGCAGGAGGATCCAATG",  # sp=ATCCA
    #     "GCATCGATCGATCGATCGATCGATAGGAGGTGCATTATG", # sp=GCATT
    #     "GTAGCTAGCTAGCTAGCTAGCTAGCAGGAGGTTAGCATG",  # sp=TTAGC
    #     "TCGATCGATCGATCGATCGATCGAAGGAGGTCAAGCATG", # sp=TCAAG
    #     "AGCTAGCTAGCTAGCTAGCTAGCTAAGGAGGGTTACATG",  # sp=GTTAC
    #     "TCGATCGATCGATCGATCGATCGAAGGAGGTTAAGCATG",  # sp=TTAAG
    #     "GATCGATCGATCGATCGATCGATCGAGGAGGTATCGATG",  # sp=TATCG
    #     "CATCGATCGATCGATCGATCGATCGAGGAGGGTTAAATG",  # sp=GTTAA
    #     "ACGATCGATCGATCGATCGATCGATAGGAGGATTCGTTG",  # start=TTG
    #     "CTAGCTAGCTAGCTAGCTAGCTAGCAGGAGGTGATTATG",  # sp=TGATT
    #     "TCGATCGATCGATCGATCGATCGAAGGAGGTATGAAATG",  # sp=TATGA
    # ]
    # total = seq2encoded_triplets(samples)
    total = []
    for seq, strand in product([chromosome, plasmid], [1, -1]):
        print(f"Encoding sequence {seq}, strand {strand}...")
        encoded = seq2encoded_triplets(get_precdss(
            cds_from_genomic[cds_from_genomic["name"].str.startswith(seq) & (cds_from_genomic["location.strand"] == strand)],
            genomic["_seq"][seq],
            length=10,
        ))
        print(f"Encoded. Updating samples...")
        total.extend(encoded)
        print(f"Done with {seq}, strand {strand}\n")
    input(f"All samples ({len(total)}) are loaded. Continue?")
    print("Fitting model...")
    # print(total[:10])
    model.fit(total)
    print("Model fitted succesfully!")
    # print("Mapping for original sequences:")
    # for seq, pred in zip(samples, model.predict(total)):
    #     print(f"sequence:  {seq}")
    #     print(f"predicted: {''.join([str(int(i)) for i in list(pred)])}", end="\n\n")
    # print("Sampling...")
    # X = model.sample(10)
    # print(X.to(int))
    # for seq, pred in zip(X, model.predict(X)):
    #     print(f"sequence:  {seq}")
    #     print(f"predicted: {''.join([str(int(i)) for i in list(pred)])}", end="\n\n")


def main2():
    total = []
    for seq, strand in product([chromosome, plasmid], [1, -1]):
        print(f"Encoding sequence {seq}, strand {strand}...")
        encoded = seq2encoded_triplets(get_precdss(
            cds_from_genomic[cds_from_genomic["name"].str.startswith(seq) & (cds_from_genomic["location.strand"] == strand)],
            genomic["_seq"][seq],
            length=10,
        ))
        print(f"Encoded. Updating samples...")
        total.extend(encoded)
        print(f"Done with {seq}, strand {strand}\n")
    print(len(total))


def main3():
    samples, total = [], []
    for seq, strand in product([chromosome, plasmid], [1, -1]):
        print(f"Encoding sequence {seq}, strand {strand}...")
        raw = get_precdss(
            cds_from_genomic[cds_from_genomic["name"].str.startswith(seq) & (cds_from_genomic["location.strand"] == strand)],
            genomic["_seq"][seq],
            length=20,
        )
        encoded = seq2encoded_triplets(raw)

        print(f"Encoded. Updating samples...")
        samples.extend(raw)
        total.extend(encoded)
        print(f"Done with {seq}, strand {strand}\n")
    
    input(f"All samples ({len(total)}) are loaded. Continue?")

    print("Fitting model...")
    model.fit(total)
    print("Model fitted succesfully!")

    K = 20
    get = itemgetter(*tuple(sample(range(len(samples)), k=K)))

    print(f"Mapping for first {K} original sequences:")
    for seq, pred in zip(get(samples), model.predict(np.array(get(total)))):
        print(f"sequence:  {seq}")
        print(f"predicted: {''.join([str(int(i)) for i in list(pred)])}", end="\n\n")
    # print("Sampling...")
    # X = model.sample(10)
    # print(X.to(int))
    # for seq, pred in zip(X, model.predict(X)):
    #     print(f"sequence:  {seq}")
    #     print(f"predicted: {''.join([str(int(i)) for i in list(pred)])}", end="\n\n")


def main4():
    print(construct_edges().shape)


if __name__ == "__main__":
    main4()