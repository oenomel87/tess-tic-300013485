"""Check both PRF and injection output tables against the reference run."""
from pathlib import Path
root = Path(__file__).resolve().parents[1]
tables = [f for group in ('prf33','injection') for f in (root/group/'results').glob('*.csv')]
if len(tables) != 7:
    raise ValueError("Expected seven reference tables")
for f in tables:
    rerun = root / 'output' / f.parent.parent.name / f.name
    if rerun.read_bytes() != f.read_bytes():
        raise ValueError(f'Check numerical or version differences in {f.name}')
print('All seven reference tables reproduced.')
