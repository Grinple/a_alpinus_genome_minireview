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

cds_from_genomic[cds_from_genomic["partial"] != ""].drop(["_seq"], axis=1, inplace=False).reset_index(drop=True).to_csv(BASE_DIR / "outputs" / "partial_genes.csv")
# for row in cds_from_genomic[cds_from_genomic["partial"] != ""].iterrows():
#     print(row)