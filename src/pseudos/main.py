from src.loaders.load_data import NRange, Dummy, parse_desc, load_genome, BASE_DIR
from src.pseudos.calc import multi_align, transfrom_list

from Bio import Seq
from Bio.Align import Alignment, PairwiseAligner
from Bio.SeqFeature import SimpleLocation

import pandas as pd
import numpy as np


def get_proms(table: pd.DataFrame, *, sq: Seq, target: str, thr: int=10, offset: int=40):
    dtt = table.reset_index(drop=True)
    col = dtt["location.start"] - offset
    rolled = pd.Series(np.roll(dtt["location.end"].values, 1), index=dtt["location.end"].index)
    rolled[0] = 0
    tt = dtt[["location.start", "location.strand"]][rolled <= col]
    # print(tt)
    res, tgt = [], [target] * tt.shape[0]
    for idx, row in tt.iterrows():
        sl = SimpleLocation(
            int(row["location.start"] - offset),
            int(row["location.start"]),
            strand=int(row["location.strand"])
        )
        res.append(str(sl.extract(sq)))
    scores = multi_align(transfrom_list(res), transfrom_list(tgt), gap=0.5)
    return scores, np.array(res)[scores == scores.min()]


cds_from_genomic, genomic = load_genome()
cds_from_genomic["name"] = cds_from_genomic["name"].str.slice(4)
cds_from_genomic.index = cds_from_genomic["name"]
genomic.index = genomic["name"]

rplD, arc = "NZ_CP013745.1_cds_MB46_RS13430_2678", "NZ_CP013745.1_cds_MB46_RS05395_1076"
sucB, sucB_working = "NZ_CP013745.1_cds_MB46_RS14860_2959", "NZ_CP013745.1_cds_WP_044577828.1_1602"

chromosome, plasmid = "NZ_CP013745.1", "NZ_CP013746.1"

target = "TTGACA" + 18 * "N" + "TATAAT"
scores, strs = get_proms(cds_from_genomic, sq=genomic["_seq"][chromosome], target="TTG", offset=40)
print(scores.min(), scores.max())
print(*tuple(strs[:10]), sep="\n")