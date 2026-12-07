from src.loaders.load_data import load_genome, parse_desc
from src.general import BASE_DIR

from Bio.Seq import Seq
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation

import pandas as pd
import numpy as np
from pomegranate.hmm import DenseHMM
from pomegranate.distributions import Categorical

# cds_from_genomic, genomic = load_genome()
# cds_from_genomic["name"] = cds_from_genomic["name"].str.slice(4)
# cds_from_genomic.index = cds_from_genomic["name"]
# genomic.index = genomic["name"]

test = Seq("ATACTAGTATGCTATAGGACCGCGTGCATGCCGGCTAGATGTGAC")
X = np.array([[[['A', 'C', 'G', 'T'].index(char)] for char in test]])

d1 = Categorical([[0.25, 0.25, 0.25, 0.25]])
d2 = Categorical([[0.10, 0.40, 0.40, 0.10]])

edges = [[0.85, 0.1], [0.05, 0.95]]
starts = [0.5, 0.5]
ends = [0.05, 0.0]

model = DenseHMM(distributions=[d1, d2], edges=edges, starts=starts, ends=ends)
res = model.predict(X)
# print(res)

print(f"sequence:  {test}")
print(f"predicted: {''.join([str(int(i)) for i in list(res[0])])}")

samples = model.sample(5)
for sample in samples:
    print(''.join([['A', 'C', 'G', 'T'][int(i)] for i in sample]))