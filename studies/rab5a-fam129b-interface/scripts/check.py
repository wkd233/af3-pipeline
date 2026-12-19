"""Recalculate the main tables from the published exports. Python 3.10+."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import statistics
from collections import Counter, defaultdict

root = Path(__file__).resolve().parents[1]
data = root / "data"
for line in (root / "SHA256SUMS").read_text().splitlines():
    digest, path = line.split("  ", 1)
    assert hashlib.sha256((root / path).read_bytes()).hexdigest() == digest, path

def rows(name):
    with (data / name).open(newline="") as f:
        return list(csv.DictReader(f))

full = rows("full.csv")
assert len(full) == len({(r["state"], r["seed"], r["sample"]) for r in full}) == 200
for state, expected in [("gtp", [67, 68, 68, 63, 63]), ("gdp", [75, 76, 77, 73, 70])]:
    group = [r for r in full if r["state"] == state]
    assert Counter(r["seed"] for r in group) == {str(i): 5 for i in range(2, 22)}
    contacts = [[int(r[k]) for k in ("366-55", "366-89", "370-89", "374-74")] for r in group]
    counts = list(map(sum, zip(*contacts))) + [sum(map(all, contacts))]
    assert counts == expected
    print(state, counts, statistics.median(float(r["pair_ipTM"]) for r in group))

scores = defaultdict(list)
for r in rows("variants.csv"):
    scores[r["case"], r["sequence"]].append(float(r["pair_ipTM"]))
assert len(scores) == 12 and all(len(v) == 20 for v in scores.values())
for name in sorted({k[0] for k in scores}):
    print(name, *(statistics.median(scores[name, k]) for k in ("wild_type", "variant")))

groups = defaultdict(list)
with gzip.open(data / "docking.csv.gz", "rt") as f:
    for r in csv.DictReader(f):
        groups[r["condition"]].append(r)
clear = set()
for key, expected in [("full", (0, 0)), ("A", (5, 3)), ("B", (0, 0)), ("AB", (5, 3))]:
    g = groups[key]
    assert len(g) == len({(r["model"], r["rank"]) for r in g}) == 8000
    assert set(Counter(r["model"] for r in g).values()) == {1000}
    hits = [r for r in g if r["contact_count"] == "4"]
    clean = [r for r in hits if int(r["clashes"]) == 0]
    assert (len(hits), len(clean)) == expected
    clear.update(r["model"] for r in clean)
    print(key, len(hits), len(clean))
assert len(clear) == 3
controls = json.loads((data / "controls.json").read_text())
assert len(controls["overlaps"]) == 40 and min(controls["overlaps"]) > 0
print("Checks passed")

