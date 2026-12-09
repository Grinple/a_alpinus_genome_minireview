from pathlib import Path
from typing import Literal
import sys
import subprocess
import tarfile

from src.general import BASE_DIR

BIN_DIR = BASE_DIR / "bin"
BIN_DIR.mkdir(exist_ok=True)

BLAST_VERSION = "2.17.0" # NCBI BLAST+ version (preferrably latest)

DOWNLOAD_LINK = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/{version}/ncbi-blast-{version}+-{suffix}"
blast_path = "blast_{version}"
archive_path = "blast_{version}+-{suffix}"

sup_tools = [ # Supported tools and how are they stored in the /bin/blast_{version} folder
    (f"ncbi-blast-{BLAST_VERSION}+/bin/blastp", "blastp"),
    (f"ncbi-blast-{BLAST_VERSION}+/bin/blastx", "blastx"),
    (f"ncbi-blast-{BLAST_VERSION}+/bin/makeblastdb", "makeblastdb"),
]
win_tools = [
    (f"ncbi-blast-{BLAST_VERSION}+/bin/nghttp2.dll", "nghttp2.dll"),
    (f"ncbi-blast-{BLAST_VERSION}+/bin/ncbi-vdb-md.dll", "ncbi-vdb-md.dll"),
]

def get_fillers() -> tuple[str, str]:
    """
    Returns fillers to substitute into the download link/path to BLAST programs.
    """
    if sys.platform.startswith("win"):
        return "x64-win64.tar.gz", ".exe"
    elif sys.platform.startswith("linux"):
        return "x64-linux.tar.gz", ""
    elif sys.platform.startswith("darwin"):
        return "x64-macosx.tar.gz", ""
    else:
        raise OSError("unsupported OS")


def get_blast(mode: Literal["blastp", "blastx", "makeblastdb"]) -> Path:
    """
    Returns path to a certain BLAST+ tool and installs the tools locally if absent and not available in the global environment.
    """
    suffix, ext = get_fillers()
    archive_path_act = BIN_DIR / archive_path.format(version=BLAST_VERSION, suffix=suffix)
    blast_path_act = BIN_DIR / blast_path.format(version=BLAST_VERSION)
    complete_url = DOWNLOAD_LINK.format(version=BLAST_VERSION, suffix=suffix)
    # Todo: look for the path in the global environment
    
    if not blast_path_act.exists(): # Why do we have to delete the whole folder in order to reinstall some missing files?
        print("BLAST+ folder of set version not found. Downloading...")
        if not archive_path_act.exists():
            subprocess.run(
                f"curl -o {archive_path_act} {complete_url}"
            )
            print("Downloaded. Scanning for available tools...")
        else:
            print("Archive already downloaded. Scanning for available tools...")

        with tarfile.open(archive_path_act, "r:gz") as tar:
            print(f"\n{"Size, b":>10} {"Name"}")
            for member in tar:
                print(f"{member.size:10} {member.name}")

            print("\nScanning done. Installing required tools...")
            blast_path_act.mkdir(exist_ok=True)

            for tool, out in sup_tools:
                pout = blast_path_act / (out + ext)
                if pout.exists():
                    continue
                contents = tar.extractfile(tool + ext).read()
                with open(pout, "wb") as fout:
                    fout.write(contents)

            if sys.platform.startswith("win"):
                for tool, out in win_tools:
                    pout = blast_path_act / out
                    if pout.exists():
                        continue
                    contents = tar.extractfile(tool).read()
                    with open(pout, "wb") as fout:
                        fout.write(contents)
        
        print("Installation completed.")

    return blast_path_act / (mode + ext)
            

if __name__ == "__main__":
    print(get_blast("blastp"))