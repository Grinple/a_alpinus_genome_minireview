from src.general import BASE_DIR
from pathlib import Path

import sys
import platform
import subprocess

BASE_LINK_DS = "https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/{}/datasets{}"
BASE_LINK_DF = "https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/{}/dataformat{}"


def get_platform() -> tuple[str, str]:
    """
    Returns the platform and extenstion to be put into a download link.
    """
    plat, arch = sys.platform, platform.machine().lower()
    if plat.startswith("win") and arch == "amd64":
        return "win64", ".exe"
    elif plat.startswith("linux") and arch == "amd64":
        return "linux-amd64", ""
    elif plat.startswith("linux") and arch in ["arm64", "aarch64"]:
        return "linux-arm64", ""
    elif plat.startswith("linux") and arch.startswith("arm"):
        return "linux-arm", ""
    elif plat.startswith("darwin"):
        return "mac", ""
    else:
        raise OSError(f"OS ({plat}) and architecture {arch} do not support our automatic NCBI Datasets CLI installation. Consider installing them manually (as bin/datasets and bin/dataformat).")


def get_datasets(bin_dir: Path = BASE_DIR/"bin") -> tuple[Path, Path]:
    """
    Returns paths to CLI components and installs them if absent.
    """
    bin_dir.mkdir(parents=False, exist_ok=True)
    plat, ext = get_platform()

    tools = {
        "datasets": BASE_LINK_DS.format(plat, ext),
        "dataformat": BASE_LINK_DF.format(plat, ext),
    }

    for name, url in tools.items():
        path = bin_dir / (name + ext)
        if path.exists():
            print(f"{name.capitalize()} already installed")
        else:
            print(f"Component {name!r} ({path.relative_to(BASE_DIR)}) not found; installing...")
            subprocess.run(
                f"curl -o {path} {url}",
                check=True,
                shell=True,
            )
            print("Installation completed")

            if plat != "win64":
                print(f"Changing file {path.relative_to(BASE_DIR)} permissions to executable")
                subprocess.run(
                    f"chmod +x {path}",
                    check=True,
                    shell=True,
                )
                print("Permissions changed")

    return tuple([(bin_dir / (name + ext)) for name in tools.keys()])


if __name__ == "__main__":
    print(get_datasets())