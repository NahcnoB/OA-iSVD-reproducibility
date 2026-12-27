"""Acquire the original data from their providers, never from this repository."""
import argparse
import hashlib
import ipaddress
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

# Filename, provider endpoint, SHA-256. All choices are pinned by content.
SOURCES = {
    "piv": ("Ex_5_TR_PIV_Cylinder.zip", "https://osf.io/download/47ftd/?revision=1",
            "cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908"),
    "cfd": ("cylinder_nektar_wake.mat",
            "https://raw.githubusercontent.com/maziarraissi/PINNs/"
            "932f50a2d8ef4e80d1456bbae6887a73ff5166ef/main/Data/cylinder_nektar_wake.mat",
            "99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0"),
    "channel": ("Hl_pPIV.mat",
                "https://zenodo.org/records/10426148/files/Hl_pPIV.mat?download=1",
                "3e39e1b7015fbd7260d6bab12e509764ddc765b7fb9d7f8881394cd16c744e8b"),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def outside_checkout(path):
    path = Path(path).expanduser().resolve()
    if path.is_relative_to(Path(__file__).resolve().parent):
        raise ValueError("Choose a destination outside this checkout.")
    return path


def resolver(key):
    # Opt-in workaround for a failed lookup of the public OSF storage host.
    # Send only its public hostname, never the redirect URL or query string.
    if key != "piv" or os.environ.get("OSF_PUBLIC_DNS") != "1":
        return []
    host = "idvyorynw6xy.compat.objectstorage.eu-frankfurt-1.oraclecloud.com"
    url = "https://dns.google/resolve?name=" + host + "&type=A"
    answer = json.loads(subprocess.check_output(
        ["curl", "-q", "--fail", "-sS", "--max-time", "20", url]))
    ips = [ipaddress.IPv4Address(r["data"]) for r in answer.get("Answer", [])
           if r["type"] == 1]
    ip = next((a for a in ips if a.is_global), None)
    if ip is None:
        raise ConnectionError("No public IPv4 address for OSF storage.")
    return ["--resolve", f"{host}:443:{ip}"]


def fetch(folder, channel=False, offline=False):
    folder = outside_checkout(folder)
    folder.mkdir(mode=0o700, exist_ok=True, parents=True)
    files, details = {}, {}
    for key, (name, url, checksum) in SOURCES.items():
        if key == "channel" and not channel:
            continue
        dest = folder / name
        if dest.is_symlink():
            raise ValueError(f"Unexpected symbolic link: {dest}")
        downloaded = not dest.exists()
        if downloaded:
            if offline:
                raise FileNotFoundError(dest)
            print("Downloading", name, flush=True)
            with TemporaryDirectory(dir=folder) as work:
                tmp = Path(work) / "download"
                subprocess.run(["curl", "-q", *resolver(key), "--proto", "=https", "--proto-redir", "=https",
                                "--show-error", "--silent", "--location", "--fail",
                                "--retry", "3", "--connect-timeout", "30", "--max-time", "900",
                                "--output", tmp, url], check=True)
                if sha(tmp) != checksum:
                    raise ValueError(f"Unexpected source bytes for {name}. No file installed.")
                dest.hardlink_to(tmp)
        if sha(dest) != checksum:
            raise ValueError(f"Checksum mismatch. Existing file preserved at {dest}")
        files[key] = dest
        details[key] = dict(name=name, url=url, bytes=dest.stat().st_size, sha256=checksum,
                            source="download" if downloaded else "local")
        print("Verified", name, checksum, flush=True)
    return files, details


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--channel", action="store_true")
    p.add_argument("--offline", action="store_true")
    a = p.parse_args()
    fetch(a.directory, a.channel, a.offline)
