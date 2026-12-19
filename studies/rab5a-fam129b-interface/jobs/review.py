"""Compare independent docking predictions with measured or predicted contacts."""
import json
import re
import subprocess
import sys

from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
case = sys.argv[2]
source = root / "inputs" / case
control = case.startswith("1TU3")

decoygen = root / "tools/MEGADOCK-master/decoygen"


def read(path):
    lines = [line for line in path.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    positions = np.array([[float(line[i:i+8]) for i in (30, 38, 46)] for line in lines])
    ids = np.array([int(line[22:26]) + (1000 if line[21] == "C" else 0) for line in lines])
    return lines, positions, ids


rec, a, aid = read(source / "rec.pdb")
lig, b, bid = read(source / "lig.pdb")
_, cof, _ = read(source / "cof.pdb")
ca = np.array([line[12:16].strip() == "CA" for line in lig])



def contacts(points, residue_ids):
    pairs = set()
    clashes = 0
    mask = np.all((a >= points.min(0)-5) & (a <= points.max(0)+5), axis=1)
    ids = np.flatnonzero(mask)
    for start in range(0, len(ids), 96):
        idx = ids[start:start+96]
        delta = a[idx, None, :] - points[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", delta, delta)
        clashes += int(np.count_nonzero(d2 < 4))
        i, j = np.where(d2 <= 25)
        pairs.update(zip(aid[idx[i]].tolist(), residue_ids[j].tolist()))
    return pairs, clashes


native, crystal, native_ids = read(source / "native.pdb")
reference, native_clashes = contacts(crystal, native_ids)
assert len(reference) > 0
native_ca = {int(native_ids[i]): crystal[i] for i, line in enumerate(native) if line[12:16].strip() == "CA"}
common = np.array([i for i in np.where(ca)[0] if int(bid[i]) in native_ca])
target = np.array([native_ca[int(bid[i])] for i in common])
assert len(common) >= 80
info = {"case": case, "reference_kind": "crystal" if case.endswith("_swap") else "AF3", "shared_CA": len(common),
        "reference_contacts": sorted(reference), "reference_clashes": native_clashes,
         "poses": []}
scores = [float(row.split()[-1]) for row in Path("dock.out").read_text().splitlines()[4:] if row.strip()]
assert len(scores) == 1000
for rank in range(1, 1001):
    name = f"pose{rank:04d}"
    subprocess.run([str(decoygen), name+".pdb", "lig.pdb", "dock.out", str(rank)], check=True)
    lines, moved, moved_ids = read(Path(name+".pdb"))
    assert np.array_equal(moved_ids, bid)
    u, _, v = np.linalg.svd((b-b.mean(0)).T @ (moved-moved.mean(0)))
    rotation = u @ v
    assert np.linalg.det(rotation) > 0.99
    closest = None
    if len(cof):
        shifted = (cof-b.mean(0)) @ rotation + moved.mean(0)
        closest = np.linalg.norm(a[:, None, :] - shifted[None, :, :], axis=2).min()
    pairs, clashes = contacts(moved, bid)
    info["poses"].append({
        "rank": rank, "candidate_pairs": sorted(pairs & {(366,55),(366,89),(370,89),(374,74)}) if not case.endswith("_swap") else [], "MEGADOCK": scores[rank-1], 
        "reference_recall": len(pairs & reference)/max(len(reference), 1),
        "ligand_CA_RMSD": float(np.sqrt(np.mean(np.sum((moved[common]-target)**2, axis=1)))),
        "cofactor_min_distance": None if closest is None else float(closest), "protein_atom_pairs_under_2A": clashes,
        "contacts": sorted(pairs)})
    if rank % 100 == 0:
        Path("review.json").write_text(json.dumps(info, indent=2))
assert len(info["poses"]) == 1000
print(case, len(scores), len(info["poses"]), flush=True)
