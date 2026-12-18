"""Recompute E2 contacts, Table 2 and optional Figure S13 geometry from raw zipped PDBs."""
import argparse
from collections import defaultdict
import hashlib
import itertools
import math
from pathlib import Path
from zipfile import ZipFile

from replay import check, read


def contacts(pdb):
    grid, xyz, distances = defaultdict(list), {}, {}
    for line in pdb.decode("ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        chain, residue, atom = line[21], int(line[22:26]), line[12:16].strip()
        if atom.lstrip("0123456789").startswith("H") or line[17:20].strip() in ("ACE", "CT3", "NME"):
            continue
        point = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        xyz[chain, residue, atom] = point
        if chain == "A":
            grid[tuple(math.floor(x/5) for x in point)].append((residue, point))
    for (chain, b, _), point in xyz.items():
        if chain != "B":
            continue
        axes = [range(math.floor(x/5)-1, math.floor(x/5)+2) for x in point]
        for cell in itertools.product(*axes):
            for a, other in grid.get(cell, ()):
                length = math.dist(point, other)
                if length <= 5:
                    distances[a, b] = min(length, distances.get((a, b), math.inf))
    return xyz, distances


def structure(payload, chains):
    """Non-hydrogen protein atoms, preserving PDB order and the first conformer."""
    return [s for s in payload.decode("ascii").splitlines() if s.startswith("ATOM  ")
            and s[21] in chains and s[16] in " A" and s[17:20].strip() != "CA"
            and not s[12:16].strip().lstrip("0123456789").startswith("H")]


def superposition(folder, data, output):
    """Apply the saved US-align transform without a second least-squares fit."""
    import csv
    import io
    import json
    import numpy as np

    def coords(lines):
        return np.array([[float(s[i:i+8]) for i in (30, 38, 46)] for s in lines])

    def ca(lines):
        return [s for s in lines if s[12:16].strip() == "CA"]

    def display(name, lines, points):
        with (output/name).open("x", encoding="ascii", newline="\n") as f:
            for s, point in zip(lines, points, strict=True):
                f.write(s[:30]+"".join(f"{x:8.3f}" for x in point)+s[54:]+"\n")
            f.write("END\n")

    with ZipFile(folder/"01_reference_context.zip") as z:
        raw = z.read("context/5O32.pdb")
        matrix = np.loadtxt(io.BytesIO(z.read("context/5O32_matrix.txt")), skiprows=2, max_rows=3)
    rot, offset = matrix[:, 2:].T, matrix[:, 1]
    check(np.allclose(rot.T@rot, np.eye(3), atol=1e-8) and abs(np.linalg.det(rot)-1) < 1e-8, "Rotation")
    c3b, fi = structure(raw, "AB"), structure(raw, "DI")
    with ZipFile(folder/"01_structures.zip") as z:
        c4b = structure(z.read("global/inputs/C4b_receptor_A.pdb"), "A")
    moved, transferred = coords(c3b)@rot+offset, coords(fi)@rot+offset
    with ZipFile(folder/"10_views.zip") as z:
        alignment = z.read("S13/5O32_alignment.txt").decode().splitlines()
        start = next(i for i, line in enumerate(alignment) if "denotes residue pairs" in line)
        seq1, marks, seq2 = alignment[start+1:start+4]
        a, b = [np.array(list(seq)) != "-" for seq in (seq1, seq2)]
        check(a.sum() == 1543 and b.sum() == 1618 and len(a) == len(b) == len(marks), "US-align lengths")
        ref = [coords(structure(z.read("S13/"+name+"_CA.pdb"), "A")) for name in ("5O32_C3b", "C4b")]
        check(np.array_equal(ref[0], coords(ca(c3b))) and np.array_equal(ref[1], coords(ca(c4b))), "CA order")
        left, right = [np.cumsum(mask)[a & b]-1 for mask in (a, b)]
        aligned = ref[0]@rot+offset
        distances = np.linalg.norm(aligned[left]-ref[1][right], axis=1)
        rmsd = float(np.sqrt(np.mean(distances**2)))
        check(len(left) == 1494 and round(rmsd, 2) == 3.98 and
              np.array_equal(distances < 5, np.array(list(marks))[a & b] == ":"), "S13f")
        for name, points in (("C3b", aligned), ("C4b", ref[1]), ("FI", coords(ca(fi))@rot+offset)):
            with np.load(io.BytesIO(z.read("S13/"+name+"_ribbon.npz")), allow_pickle=False) as mesh:
                check(np.allclose(mesh["pos"], points, atol=.00055, rtol=0), "Cartoon coordinates "+name)

    # Both the 5 A receptor footprint and the <2 A steric test use unrounded coordinates.
    grid = defaultdict(list)
    for p in transferred:
        grid[tuple(np.floor(p/5).astype(int))].append(p)

    def neighbours(points, cutoff):
        for i, p in enumerate(points):
            cell = np.floor(p/5).astype(int)
            for k in itertools.product(*(range(v-1, v+2) for v in cell)):
                for q in grid.get(k, ()):
                    d = math.dist(p, q)
                    if d <= cutoff:
                        yield i, d

    footprint = {int(c4b[i][22:26]) for i, _ in neighbours(coords(c4b), 5)}
    check(footprint == {int(r["C4b_precursor_number"]) for r in read(data/"C4b_footprints.csv")
                        if r["FI_proximity_transferred_5O32"] == "1"} and len(footprint) == 34, "S13c")
    ref_ca = {int(s[22:26]): xyz for s, xyz in zip(ca(c4b), ref[1])}
    rebuilt = {i for lo, hi in [(671,675), (1231,1255), (1414,1427), (1454,1463)] for i in range(lo, hi+1)}
    clashes = {}
    for row in read(data/"FI_screen.csv"):
        with ZipFile(folder/("03_regional_"+row["run"]+".zip")) as z:
            model = z.read("regional/"+row["run"]+"/"+row["model"])
        receptor = ca(structure(model, "A"))
        dock = dict(zip((int(s[22:26]) for s in receptor), coords(receptor)))
        ids = sorted((ref_ca.keys() & dock.keys()) - rebuilt)
        x, y = (np.array([group[i] for i in ids]) for group in (dock, ref_ca))
        u, _, vt = np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)))
        fit = u@vt
        error = np.sqrt(np.mean(np.sum(((x-x.mean(0))@fit+y.mean(0)-y)**2, axis=1)))
        check(len(ids) == 1564 and np.linalg.det(fit) > 0 and abs(error-float(row["C4b_fit_RMSD_A"])) < .0001,
              "C4b scaffold "+row["pose"])
        ligand = (coords(structure(model, "B"))-x.mean(0))@fit+y.mean(0)
        count = sum(d < 2 for _, d in neighbours(ligand, 2))
        check(count == int(row["CSMD1_FI_heavy_atom_pairs_below_2A"]), row["pose"])
        clashes[row["pose"]] = count
    check(clashes == {"C01": 0, "C02": 0, "E1": 286}, "S13g")
    output.mkdir(parents=True, exist_ok=False)
    display("C3b.pdb", c3b, moved)
    display("FI.pdb", fi, transferred)
    display("C4b.pdb", c4b, coords(c4b))
    with (output/"aligned_pairs.csv").open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["C3b_chain", "C3b_residue", "C4b_precursor", "distance_A"])
        source, target = ca(c3b), ca(c4b)
        for i, j, d in zip(left, right, distances, strict=True):
            w.writerow([source[i][21], int(source[i][22:26]), int(target[j][22:26]), d])
    report = dict(aligned_pairs=len(left), rmsd_A=rmsd, FI_footprint=sorted(footprint), FI_clashes=clashes)
    (output/"S13.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print("Figure S13", len(left), "aligned CA pairs, RMSD (angstrom)", rmsd, "FI clashes", clashes)


def main(folder, data):
    poses = list(read(data/"pose_lineage.csv"))
    check([r["pose"] for r in poses] == ["C01", "C02"], "pose lineage")
    for row, count in zip(poses, (48, 61)):
        pose = row["pose"]
        run = row["source"].split("/")[0]
        with ZipFile(folder/("03_regional_"+run+".zip")) as z:
            payload = z.read("regional/"+row["source"])
        check(hashlib.sha256(payload).hexdigest() == row["source_sha256"], pose)
        xyz, pairs = contacts(payload)
        ref = {(int(r["C4b"]), int(r["CSMD1"])): float(r["distance_A"])
               for r in read(data/"pose_contacts.csv") if r["pose"] == pose}
        check(len(pairs) == count and pairs.keys() == ref.keys()
              and all(abs(d-ref[k]) < 1e-9 for k, d in pairs.items()), pose)
        distances = []
        for r in read(data/"atom_distances.csv"):
            if r["PDB_source"] == row["display"]:
                points = [xyz[chain, int(r[p+"_residue"][3:]), r[p+"_atom"]]
                          for p, chain in (("C4b", "A"), ("CSMD1", "B"))]
                length = math.dist(*points)
                check(abs(length-float(r["distance_A"])) < 5.1e-7
                      and round(length, 2) == float(r["Table2_A"]), r["panel"])
                distances.append(f"{r['panel']} {length:.6f}")
        check(len(distances) == 3, pose)
        print(pose, len(pairs), "pairs. Distances (angstrom)", *distances)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1]/"examples")
    p.add_argument("--s13", type=Path, help="Write Figure S13 structures, alignment and FI results to a new folder")
    args = p.parse_args()
    main(args.record, args.data)
    if args.s13:
        superposition(args.record, args.data, args.s13)
