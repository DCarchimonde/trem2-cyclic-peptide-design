"""Fetch the pinned Linux x86-64 smina executable and verify its SHA-256."""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from io import BytesIO
from tarfile import open as taropen
from urllib.request import urlopen
ap=ArgumentParser(description=__doc__)
ap.add_argument("destination",type=Path)
dest=ap.parse_args().destination
url="https://conda.anaconda.org/bioconda/linux-64/smina-2017.11.9-0.tar.bz2"
binary_digest="51ddc911695df49db5ff52d0826a580171bf9a6ebd30547f92d2f844f59ad739"
if not (dest.exists() and sha256(dest.read_bytes()).hexdigest()==binary_digest):
    with urlopen(url,timeout=45) as response:archive=response.read()
    assert sha256(archive).hexdigest()=="cd5b64705d2d1d77b39b914fa14cb32548fc48a2b844ca639dd2bcaddb49d3b9"
    with taropen(fileobj=BytesIO(archive),mode="r:bz2") as package:binary=package.extractfile("bin/smina").read()
    assert sha256(binary).hexdigest()==binary_digest
    dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(binary);dest.chmod(0o755)
print(dest)
