from src.loaders.load_data import NRange, Dummy, parse_desc, load_genome, BASE_DIR
from src.pseudos.calc import multi_align, transfrom_list

from Bio import Seq
from Bio.Align import Alignment, PairwiseAligner


iter_cds, iter_genome = load_genome()
cds_from_genomic, genome = [i for i in iter_cds], [i for i in iter_genome]
cdss = [(parse_desc(rec.description).location, hasattr(parse_desc(rec.description), "partial"),
         rec.name) for rec in cds_from_genomic]

cds_dict = {i.name: i for i in cds_from_genomic}

rplD, arc = "NZ_CP013745.1_cds_MB46_RS13430_2678", "NZ_CP013745.1_cds_MB46_RS05395_1076"
sucB, sucB_working = "NZ_CP013745.1_cds_MB46_RS14860_2959", "NZ_CP013745.1_cds_WP_044577828.1_1602"

# print(cds_dict["lcl|" + rplD], parse_desc(cds_dict["lcl|" + rplD].description), sep='\n')
aligner = PairwiseAligner()

def check(tgt: str, offset: int=0):
    X_seq, X_desc = cds_dict["lcl|" + tgt].seq, parse_desc(cds_dict["lcl|" + tgt].description)
    if X_desc.location.compliment:
        X_seq = X_seq.reverse_complement()
    print(X_desc.partial)
    print(X_desc.location.right - X_desc.location.left + 1)
    in_genome = genome[0].seq[X_desc.location.left-1 : X_desc.location.right+offset]

    print(X_seq.translate(to_stop=True))
    print(in_genome.translate(to_stop=True))
    print(len(in_genome.translate(to_stop=True)))
    print(X_desc.location.right+offset)

check(arc, 0)