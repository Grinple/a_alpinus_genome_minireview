from src.loaders.load_data import NRange, Dummy, parse_desc, load_genome, BASE_DIR
from src.pseudos.calc import multi_align, transfrom_list

from Bio import Seq
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation

import pandas as pd
import numpy as np

cds_from_genomic, genomic = load_genome()
cds_from_genomic["name"] = cds_from_genomic["name"].str.slice(4)
cds_from_genomic.index = cds_from_genomic["name"]
genomic.index = genomic["name"]

for name in genomic.index:
    arr = {i: [genomic.loc[name, "_seq"].count_overlap(j+i) for j in "ACTG"] for i in "ACTG"}
    total = np.array(list(arr.values())).sum()
    print(f"In sequence {name} (both strands):")
    A = pd.DataFrame(arr, index=list("ACTG")) / total
    B = np.array([genomic.loc[name, "_seq"].count_overlap(j) for j in "ACTG"])
    B = B / B.sum()
    print(A, B, f"GC-content: {B[1] + B[3]}", sep='\n')
    print("Dimers' distributions in relation to independence of nucleotides:")
    print(A / (B.reshape(1, 4).T @ B.reshape(1, 4)), end='\n\n')