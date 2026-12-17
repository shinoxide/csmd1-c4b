"""Recalculate selected docking and MM/PBSA results using only the standard library."""
import argparse
import csv
import math
import statistics as st
from collections import defaultdict
from pathlib import Path


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def footprints(records, contacts, atoms):
    sets = defaultdict(set)
    for row in records:
        for col, flag in row.items():
            if flag == "1":
                sets[col].add(int(row["C4b_precursor_number"]))
    a, b, c, d = [sets[k] for k in ("CSMD1_C01_E2", "CSMD1_C02_E2", "C3_9QK2", "C2_resolved_9QJ5")]
    check((len(c), len(d), len(sets["FI_proximity_transferred_5O32"])) == (65, 53, 34), "Figure S13 footprints")
    check((len(a & b), len(a | b)) == (15, 37), "S1a overlap")
    pairs = defaultdict(set)
    for r in contacts:
        check(0 < float(r["distance_A"]) <= 5, "Contact cutoff")
        pairs[r["pose"]].add((int(r["C4b"]), int(r["CSMD1"])))
    for pose, receptor, n, shared in [("C01", a, 48, 7), ("C02", b, 61, 14)]:
        check(len(pairs[pose]) == n and {i for i, j in pairs[pose]} == receptor, pose)
        check(len(receptor & c) == shared and not receptor & d, "C3/C2 overlap")
        print(f"{pose}   {n} pairs   {len(receptor)} receptor residues   C3 shared {shared}   resolved C2 shared 0")
    print(f"Shared C4b residues {len(a & b)}/{len(a | b)}   Jaccard {len(a & b)/len(a | b):.6f}")
    labels = []
    for r in atoms:
        distance = math.dist(*[[float(r[p+"_"+axis]) for axis in "xyz"] for p in ("C4b","CSMD1")])
        check(abs(distance-float(r["distance_A"])) <= 5.1e-7 and
              round(distance, 2) == float(r["Table2_A"]), r["panel"])
        labels.append(r["panel"])
    check(sorted(labels) == "b1 b2 b3 d1 d2 d3".split(), "Table 2 panels")
    print("Table 2   six atom distances agree")


def endpoints(records, reference):
    groups = defaultdict(list)
    for row in records:
        groups[row["replica"]].append(row)
    means = defaultdict(list)
    check(set(groups) == {f"C0{i}_R{j}" for i in (1, 2) for j in (1, 2, 3)}, "Replica set")
    for rep, rs in sorted(groups.items()):
        check([int(r["production_index"]) for r in rs] == list(range(0, 20000, 25)), rep)
        check(all(abs(float(r["time_ns"])-.005-.25*i) < 1e-8 for i, r in enumerate(rs)), rep)
        e = [float(r["kcal_mol"]) for r in rs]
        counts = [int(r["pairs_4p5A"]) for r in rs]
        keep = [x for x, r in zip(e, rs) if int(r["image_pairs"]) == int(r["cap_pairs"]) == 0]
        m = st.fmean(e)
        check(abs(m-reference[rep]) < 1e-8, rep+" mean differs")
        means[rep[:3]].append(m)
        if rep == "C02_R2":
            check(sum(int(r["image_pairs"]) > 0 for r in rs[400:]) == 228 and
                  all(int(r["image_pairs"]) > 0 for r in rs[600:]), "C02 R2 flags")
        print(f"{rep}   {m:9.5f}   second minus first {st.fmean(e[400:])-st.fmean(e[:400]):8.4f}"
              f"   r {st.correlation(e, counts):7.4f}   screened {st.fmean(keep):9.5f} ({len(keep)}/800)")
    for name, x in means.items():
        print(f"{name}   {st.fmean(x):.5f} +/- {st.stdev(x):.5f} kcal/mol   n = 3 replica means")
    return means


def main(data):
    footprints(read(data/"C4b_footprints.csv"), read(data/"pose_contacts.csv"), read(data/"atom_distances.csv"))
    ref = {r["replica"]: float(r["mean"]) for r in read(data/"reference_means.csv")}
    return endpoints(read(data/"endpoints.csv"), ref)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1]/"examples")
    main(parser.parse_args().data)
