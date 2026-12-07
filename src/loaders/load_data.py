from Bio import SeqIO
from Bio.SeqFeature import Location, LocationParserError
from pathlib import Path
import pandas as pd

from operator import attrgetter
from copy import deepcopy
import subprocess
import sys
import re

import gzip
import shutil

from src.general import BASE_DIR

desc_item_rgx = re.compile("\[(?P<key>\w+)=(?P<value>[^=\]]*)\]")
# range_rgx = "<?(?P<left>\d+)..>?(?P<right>\d+)"
# crange_rgx = "complement\(<?(?P<left>\d+)..>?(?P<right>\d+)\)"

DATA_DIR = BASE_DIR / "data"
SPECIES_LINK = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/755/585/GCF_000755585.2_ASM75558v2/GCF_000755585.2_ASM75558v2_{}"

cds_from_genomic_path = DATA_DIR / "GCF_000755585.2_ASM75558v2_cds_from_genomic.fna"
genomic_path = DATA_DIR / "GCF_000755585.2_ASM75558v2_genomic.fna"
feature_table_path = DATA_DIR / "GCF_000755585.2_ASM75558v2_feature_table.txt"
proteins_path = DATA_DIR / "GCF_000755585.2_ASM75558v2_translated_cds.faa"
rna_from_genomic_path = DATA_DIR / "GCF_000755585.2_ASM75558v2_rna_from_genomic.fna"

to_install = [
    (cds_from_genomic_path, "cds_from_genomic.fna.gz"),
    (genomic_path, "genomic.fna.gz"),
    (feature_table_path, "feature_table.txt.gz"),
    (proteins_path, "translated_cds.faa.gz"),
    (rna_from_genomic_path, "rna_from_genomic.fna.gz"),
]

# Todo: if files not found, load them from the internet
def get_A_alpinus_files():
    """
    Downloads every required file for A. alpinus from the SPECIES_LINK.
    """
    DATA_DIR.mkdir(exist_ok=True)
    
    for path, addr in to_install:
        if path.exists():
            print(f"File {path.relative_to(BASE_DIR)} already installed")
            continue
        print(f"File {path.relative_to(BASE_DIR)} was not found. Downloading...")
        link = SPECIES_LINK.format(addr)
        subprocess.run(
            f"curl -sS -o {DATA_DIR/addr} {link}",
            shell=True,
        )
        print("Done! Unpacking...")
        with gzip.open(DATA_DIR/addr, "rb") as fin:
            with open(path, "wb") as fout:
                shutil.copyfileobj(fin, fout)
        subprocess.run(
            f"{"del" if sys.platform.startswith("win") else "rm"} {DATA_DIR/addr}",
            shell=True,
        )
        print("Done!")


class NRange:
    def __init__(self, left: int, right: int, complement: bool=False):
        self.left: int = left
        self.right: int = right
        self.complement: bool = complement

    def __iter__(self):
        return iter(range(self.left, self.right-1+2*(self.left<=self.right), int(self.left<=self.right)))

    def __repr__(self):
        return f"NuclRange({'complement(' if self.complement else ''}{self.left}..{self.right}{')' if self.complement else ''})"


class Dummy:
    """
    A dummy class to parse SeqRecord descriptions (and potentially other things) into a dotted structure.
    """
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    def __repr__(self):
        items = ",\n    ".join(f"{k}={v!r}" for k, v in self.__dict__.items())
        return f"{self.__class__.__name__}(\n    {items}\n)"


def parse_desc(desc: str, *, defaults : dict=None) -> object:
    """
    Parses description string (in format "[key1=value1] [key2=value2]") into a Dummy class.
    """
    result = dict()

    for match in desc_item_rgx.finditer(' '.join(desc.split()[1:])):
        if match:
            if match.group("value") in ["true", "false"]:
                result[match.group("key")] = (match.group("value") == "true")
            else:
                try:
                    result[match.group("key")] = Location.fromstring(match.group("value"))
                except LocationParserError:
                    result[match.group("key")] = match.group("value")
        else:
            raise Warning("in string \'"+ desc + "\':\nCouldn't fit the string into the description tag pattern. Ignored")
    if defaults is None:
        defaults = dict()
    defaults.update(result)
    return Dummy(**defaults)


def parse_pd(path, tp: str, *, attrs: list[str],
             mainattr: str=None, defaults: dict=dict(), do_parse_desc=True) -> pd.DataFrame:
    assert (mainattr is None or mainattr in attrs), f"attribute {mainattr} is not in the list of attributes"

    prep = {key: [] for key in (attrs + list(defaults.keys()))}
    getter = attrgetter(*tuple(attrs), *tuple(defaults.keys()))

    for idx, rec in enumerate(SeqIO.parse(path, tp)):
        all_props = Dummy(**(deepcopy(defaults)))
        if do_parse_desc:
            all_props.__dict__.update(parse_desc(rec.description).__dict__)

        if set(all_props.__dict__.keys()).isdisjoint(rec.__dict__.keys()):
            all_props.__dict__.update(rec.__dict__)
        else:
            raise AttributeError(f"record and its description share some keys")
        
        try:
            for key, value in zip(attrs + list(defaults.keys()), getter(all_props)):
                prep[key].append(value)
        except AttributeError as AE:
            raise AttributeError(*tuple(AE.args), f"not all keys were found;\navailable keys: {all_props.__dict__}")

    if mainattr is not None:
        return pd.DataFrame(prep).set_index(mainattr)
    else:
        return pd.DataFrame(prep)


# As no features are loaded automatically in SeqRecord, we're parsing them manually
# using regex patterns and class structure, which is later loaded into pd.DataFrame.
#   cdss_attrs - attributes of interest. If no such tag is found in the description,
#               raises an error.
#   cdss_defs - 
def load_genome():
    cdss_attrs = ["name", "location.start", "location.end", "location.strand", "locus_tag", "_seq"]
    cdss_defs = {
        "pseudo": False,
        "partial": "",
        "protein": "n/a",
        "gene": "n/a",
    }

    genome_attrs = ["name", "description", "_seq"]
    genome_defs = {}

    yield parse_pd(cds_from_genomic_path, "fasta",
            attrs=cdss_attrs, defaults=cdss_defs)
    yield parse_pd(genomic_path, "fasta",
            attrs=genome_attrs, defaults=genome_defs, do_parse_desc=False)


def load_features():
    pass


def load_translated():
    prots_attrs = ["name", "_seq"]
    prots_defs = {}

    return parse_pd(proteins_path, "fasta",
            attrs=prots_attrs, defaults=prots_defs, do_parse_desc=False)


def load_rnas():
    rna_attrs = ["name", "_seq"]
    rna_defs = {}

    return parse_pd(rna_from_genomic_path, "fasta",
            attrs=rna_attrs, defaults=rna_defs, do_parse_desc=False)


get_A_alpinus_files()
if __name__ == "__main__":
    cds_from_genomic, genomic = load_genome()
    translated = load_translated()
    print(cds_from_genomic.head())
    print(translated.head())