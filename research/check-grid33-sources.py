"""Compare the lightweight modules with a local Counting Room checkout."""
from argparse import ArgumentParser
from pathlib import Path

parser = ArgumentParser(description=__doc__)
parser.add_argument("counting_room", type=Path)
args = parser.parse_args()
base = Path(__file__).resolve().parents[1]
prices = base / "lean/EthFollowup/Barriers/Grid33Prices"
grid = args.counting_room / "research/tulsyan"
modules = [prices / f"{name}.lean" for name in ("Prices", "Model", "Plane", "Polygon", "Theorem")]
modules.append(base / "research/Grid33TwoCuts.lean")
for local in modules:
    source = local.read_bytes()
    normalized = b"".join(
        line.replace(b"import EthFollowup.Barriers.Grid33Prices.", b"import ", 1)
        if line.startswith(b"import ") else line
        for line in source.splitlines(keepends=True)
    )
    if normalized != (grid / local.name).read_bytes():
        raise SystemExit(f"Source mismatch in {local.name}")
    print(f"Matched {local.name}")
