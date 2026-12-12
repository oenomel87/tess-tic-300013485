"""Fetch the exact PRF grids used in the analysis."""
from pathlib import Path
import hashlib, sys, subprocess
import numpy as np
from astropy.io import fits

here = Path(__file__).resolve().parent
data = here.parent / 'data'
cache = data / 'tess-prf'
out = here.parent / 'output' / 'prf33'
out.mkdir(exist_ok=True, parents=True)

if __name__ == '__main__':
    cache.mkdir(parents=True, exist_ok=True)
    for line in (here / 'models.tsv').read_text().splitlines():
        name, digest, url = line.split('\t')
        f = cache / name
        if not f.exists():
            if '--offline' in sys.argv:
                raise FileNotFoundError(name)
            content = subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','90',url])
        else:
            content = f.read_bytes()
        if hashlib.sha256(content).hexdigest() != digest:
            raise ValueError(name)
        if not f.exists():
            f.write_bytes(content)
        if fits.getdata(f,0).shape != (117,117):
            raise ValueError(name)
        print(name)
