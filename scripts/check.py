"""Compare rerun products to the frozen CSVs without modifying either."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
tables = sorted((root / "results").glob("*.csv"))
if len(tables) != 9:
    raise SystemExit("Expected nine reference tables")
failed = []
for table in tables:
    folder = root / "output"
    if table.stem not in ("events", "pixels"):
        folder /= "validation"
    actual = folder / table.name
    if not actual.exists() or actual.read_bytes() != table.read_bytes():
        failed.append(table.name)
if failed:
    raise SystemExit("Missing or different tables: " + ", ".join(failed))
print("All nine tables match byte for byte.")
