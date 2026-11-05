from itertools import product
from pathlib import Path

script_dir = Path(__file__).resolve().parent

with open(script_dir / "CB1_384.txt") as f:
    cb1 = [x.strip() for x in f if x.strip()]
with open(script_dir / "CB2_384.txt") as f:
    cb2 = [x.strip() for x in f if x.strip()]
with open(script_dir / "CB3_384.txt") as f:
    cb3 = [x.strip() for x in f if x.strip()]

assert len(cb1) == len(cb2) == len(cb3) == 384

with open(script_dir / "whitelist_bd_combined.txt", "w") as out:
    for a, b, c in product(cb1, cb2, cb3):
        out.write(a + b + c + "\n")

print("Whitelist generated successfully!")
print(f"Total barcode combinations: {len(cb1) * len(cb2) * len(cb3):,}")