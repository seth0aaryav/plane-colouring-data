"""Fetch only named research inputs. Never execute files from a seed archive."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "third_party/downloads"
SHUKLA = ROOT / "data/shukla_2611.06269/anc"
HEULE = ROOT / "data/heule_przybocki_2611.28518"
DRAT = "2e3b2dc0ecf938addbd779d42877b6ed69d9a985"
G449 = "125bfda97ed1d336f84694de04dedcfb349c5164"
SHUKLA_HASHES = {
    "g5713.txt": "83d95c17b42b62b3782ddfc749f21567fb9bee1454589715ad2f0e21d635b51f",
    "g5713_5colouring.txt": "24bf4a02140634bb2b27e00cd570ead0ce06db851c3942cbf0aa67129a9863e9",
    "g773.txt": "e756b890a49fd5e7fc748f07f695c84888ca9b4b41398964ad6df15f15a47dcb",
    "g773_5colouring.txt": "66f1810435af0df30bd55a6d8392ce0a87c91b41f85fd11c0846e2801565abc4",
    "g8168.txt": "b56f0bf90d323f0fbe135493d11327a21a793e882004f968c24e210bf6ff61a3",
    "g8168_5colouring.txt": "c9034a9786288173d60461b867ba777df299182291c83b156bae5fb19cb80acb",
}


def checked(data, digest, path):
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}. Existing files left in place.")
    return data


def install(path, data, digest):
    checked(data, digest, path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        checked(path.read_bytes(), digest, path)
    else:
        with tempfile.TemporaryDirectory(dir=path.parent) as folder:
            tmp = Path(folder) / "input"
            tmp.write_bytes(data)
            path.hardlink_to(tmp)
    print("verified", path.name)
    return path


def download(url, name, digest):
    path = CACHE / name
    if path.exists():
        checked(path.read_bytes(), digest, path)
        return path
    data = subprocess.check_output(["curl", "--fail", "--silent", "--show-error", "--location",
                                    "--proto", "=https", "--max-time", "120", "--retry", "2", url])
    return install(path, data, digest)


def seeds():
    archive = download("https://arxiv.org/src/2611.06269v1", "shukla.tar.gz",
                       "dec032c120b2b12e4c3f2404dc575c2c3e37264375ff77d2a9b60833874260ea")
    with tarfile.open(archive, "r:gz") as source:
        for name, digest in SHUKLA_HASHES.items():
            member = source.getmember("anc/" + name)
            if not member.isfile():
                raise ValueError(name)
            install(SHUKLA / name, source.extractfile(member).read(), digest)
    digest = "58a45c4e653ff63e0218e1dec988e0a532905969dda3fc7bf84a3c83874a3848"
    raw = download(f"https://raw.githubusercontent.com/bprzybocki/G449/{G449}/G449.k21",
                   "G449.k21", digest)
    install(HEULE / raw.name, raw.read_bytes(), digest)
    rows = raw.read_bytes().splitlines()[1:]
    points = b"".join(b" ".join(row.split()[:12]) + b"\n" for row in rows)
    install(HEULE / "g449_exact_points.txt", points,
            "e1000c81d25ee97d375517d1ff7cf5e5d7cfcf9305d2c0288df0d8063b0772ab")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=("seeds", "drat-trim"))
    if parser.parse_args().target == "seeds":
        seeds()
    else:
        download(f"https://raw.githubusercontent.com/marijnheule/drat-trim/{DRAT}/drat-trim.c",
                 "drat-trim.c", "d834b649f437e091597f5347f259b9f681087f89ca0844d0cee250a1a1a0c2ee")
