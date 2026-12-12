"""Fetch the 33 pixel files and their matching light curves from MAST."""
import hashlib
import shutil
import sys
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits

here = Path(__file__).resolve().parent
data = here.parent / "data"
out = here.parent / "output" / "pixel33"
out.mkdir(parents=True, exist_ok=True)
manifest = {}
for path in (here.parent / "inputs.tsv", here / "inputs.tsv"):
    for line in path.read_text().splitlines():
        name, digest, url = line.split("\t")
        if name.endswith(".fits"):
            filename = Path(name).name
            dest = data / (name if "/" in name else "pixel33/" + name)
            if filename in manifest and manifest[filename][1] != digest:
                raise ValueError(filename)
            manifest.setdefault(filename, (dest, digest, url))
names = sorted(n for n in manifest if n.endswith("_tp.fits"))
if len(names) != 33 or len(manifest) != 66:
    raise ValueError("Expected 33 pairs of FITS files")


def get(name):
    dest, digest, url = manifest[name]
    dest.parent.mkdir(parents=True, exist_ok=True)
    path = dest
    if not dest.exists():
        if "--offline" in sys.argv:
            raise FileNotFoundError(dest)
        path = dest.with_suffix(".part")
        with urlopen(url, timeout=180) as response, path.open("wb") as f:
            shutil.copyfileobj(response, f)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("SHA-256 mismatch for " + name)
    with fits.open(path) as h:
        if h[0].header["TICID"] != 300013489 or h[0].header["SECTOR"] != int(name.split("-")[1][1:]):
            raise ValueError(name)
        for hd in h:
            if "CHECKSUM" in hd.header:
                info = hd.fileinfo()
                block = memoryview(raw)[info["hdrLoc"]:info["datLoc"] + info["datSpan"]]
                if int(np.frombuffer(block, dtype=">u4").sum(dtype=np.uint64)) % 4294967295:
                    raise ValueError("FITS checksum mismatch for " + name)
    if path != dest:
        path.replace(dest)
    print(name)


if __name__ == "__main__":
    for name in manifest:
        get(name)
