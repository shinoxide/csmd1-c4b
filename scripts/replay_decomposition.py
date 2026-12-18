"""Check all snapshot dimensions and reaggregate archived residue allocations without sander."""
import argparse
import csv
import gzip
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from replay import check
from verify_trajectories import REPLICAS


def reference(z, rep):
    first = rep.startswith("C01")
    member = rep[:3]+("/residue_summary.csv" if first else "/residue_means.csv")
    rows = [r for r in csv.DictReader(io.StringIO(z.read(member).decode("utf-8-sig")))
            if r["window"] == "full200" and r.get("replicate", r.get("replica")) == rep]
    index = "residue" if first else "residue_1based"
    rows.sort(key=lambda r: int(r[index]))
    identities = [(r[index], r["chain"], r["biological_residue"], r["resname"], r["cap_atoms"]) for r in rows]
    totals = np.array([float(r["mean_total_kcal_mol" if first else "mean_total"]) for r in rows])
    return identities, totals


def allocations(z, rep, ids):
    n = len(ids)
    if rep.startswith("C01"):
        with np.load(io.BytesIO(z.read(rep+"/residue_data_"+rep[-2:]+".npz")), allow_pickle=False) as d:
            check(d["terms"].tolist() == ["internal","vdw","eel","polar","nonpolar"], rep)
            check(np.array_equal(d["production_indices"], np.arange(0, 20000, 25)), rep)
            check(np.array_equal(d["residue_identity"][:, :5], np.array(ids)), rep)
            a = d["allocations_kcal_mol"]
            check(a.shape == (800, n, 5), rep)
            return a.sum(axis=2).mean(axis=0)
    sums = np.zeros(n)
    count = 0
    with z.open(rep+"/binding_residues.csv.gz") as compressed, gzip.open(compressed, "rt") as f:
        reader = csv.reader(f)
        check(next(reader)[-5:] == ["internal","vdw","eel","polar","nonpolar"], rep)
        for r in reader:
            frame, i = divmod(count, n)
            check(int(r[1]) == 25*frame and tuple(r[3:8]) == ids[i], (rep, count))
            sums[i] += sum(map(float, r[-5:]))
            count += 1
    check(count == n*800, rep)
    return sums/800


def validate_coordinates(folder, rep):
    atoms = 29284 if rep.startswith("C01") else 28420
    with ZipFile(folder/("09_coordinates_"+rep+".zip")) as z:
        check(len(z.namelist()) == 800, rep)
        for i in range(0, 20000, 25):
            with np.load(io.BytesIO(z.read(f"snapshots/{rep}/p{i:05}.npz")), allow_pickle=False) as d:
                x, box = d["coordinates_A"], d["physical_box_A"]
                check(x.shape == (atoms, 3) and box.shape == (3, 3)
                      and np.isfinite(x).all() and np.linalg.det(box) > 0, (rep, i))


def main(folder, coordinates=False):
    with ZipFile(folder/"09_endpoints.zip") as ref, ZipFile(folder/"09_decomposition.zip") as z:
        for rep in REPLICAS:
            ids, expected = reference(ref, rep)
            check(len(ids) == (1913 if rep.startswith("C01") else 1853), rep)
            computed = allocations(z, rep, ids)
            err = np.max(np.abs(computed-expected))
            check(err < 1e-7, (rep, err))
            if coordinates:
                validate_coordinates(folder, rep)
            print(rep, len(ids), "residue means, maximum absolute difference", f"{err:.3g}",
                  "kcal/mol", "and 800 coordinate arrays checked" if coordinates else "", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", type=Path)
    p.add_argument("--coordinates", action="store_true")
    args = p.parse_args()
    main(args.record, args.coordinates)
