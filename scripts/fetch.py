"""Retrieve the published inputs or validate an existing local copy."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
from shutil import copyfileobj
import sys

root = Path(__file__).resolve().parents[1]
for line in (root / "inputs.tsv").read_text().splitlines():
    name, checksum, url = line.split("\t")
    dest = root / "data" / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    missing = not dest.exists()
    path = dest.with_suffix(".part") if missing else dest
    if missing and "--offline" in sys.argv:
        raise FileNotFoundError(name)
    if missing:
        with urlopen(url, timeout=120) as response, path.open("wb") as stream:
            copyfileobj(response, stream)
    if checksum == "-":
        if "RowsRetrieved" not in path.read_text() or "w1mpro" not in path.read_text():
            raise ValueError("Unexpected IRSA response for " + name)
    elif sha256(path.read_bytes()).hexdigest() != checksum:
        raise ValueError("Check the MAST product version for " + name)
    if missing:
        path.replace(dest)
    print(name)
