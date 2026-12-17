"""Verify six processed XTCs offline. No SSH, scientific libraries or topology needed."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import struct

MANIFEST = Path(__file__).resolve().parents[1] / "manifests/trajectories.csv"
REPLICAS = tuple(f"C0{i}_R{j}" for i in (1, 2) for j in (1, 2, 3))


def inventory(path=MANIFEST):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if sorted(r["replica"] for r in rows) != list(REPLICAS):
        raise ValueError("Expected exactly six distinct replicas")
    for r in rows:
        rep = r["replica"]
        batch = "C01_200ns_structural_preprocessing_2026-11-21_01" if rep.startswith("C01") else (
            "C02_200ns_structural_preprocessing_2026-11-23_01")
        if (r["member"] != rep+"/protein_unfitted.xtc" or r["source_member"] != batch+"/"+r["member"]
                or not re.fullmatch("[0-9a-f]{64}", r["sha256"]) or int(r["bytes"]) < 1
                or int(r["atoms"]) != (29284 if rep.startswith("C01") else 28420)
                or [float(r[k]) for k in ("frames", "precision_nm", "first_ns", "last_ns", "spacing_ps")]
                != [20000, 0.0001, 0.005, 199.995, 10]):
            raise ValueError("Invalid trajectory inventory for "+rep)
    return rows


def filename(r):
    return "07_"+r["replica"]+"_protein_unfitted.xtc"


def frame_headers(path, row):
    # GROMACS compressed XTC (magic 1995, >9 atoms). Skip padded XDR
    # coordinate payloads. The digest independently checks the entire file.
    header = struct.Struct(">iiif9fif8i")
    with path.open("rb") as f:
        for i in range(int(row["frames"])):
            fields = header.unpack(f.read(header.size))
            magic, atoms, step, ps = fields[:4]
            box = fields[4:13]
            if (magic != 1995 or atoms != int(row["atoms"]) or fields[13] != atoms
                    or step != 1190000+5000*i or abs(ps-(2380+10*i)) > 0.02
                    or fields[14] != 10000 or min(box[::4]) <= 0 or fields[-1] <= 0):
                raise ValueError(f"Unexpected XTC header at frame {i}")
            f.seek((fields[-1]+3)//4*4, 1)
        if f.tell() != path.stat().st_size:
            raise ValueError("Unexpected XTC end position")


def state(path, row):
    if not path.is_file() or path.is_symlink():
        return "missing or linked"
    if path.stat().st_size != int(row["bytes"]):
        return "wrong byte count"
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != row["sha256"]:
            return "wrong SHA-256"
    try:
        frame_headers(path, row)
    except (ValueError, struct.error) as exc:
        return str(exc)
    return "OK"


def verify(folder, manifest=MANIFEST, flat=False):
    failures = []
    for row in inventory(manifest):
        path = folder / (filename(row) if flat else row["member"])
        status = state(path, row)
        if status != "OK":
            failures.append(row["replica"])
        print(f"{row['replica']}\t{status}\t{path.name}")
    return failures


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--flat", action="store_true", help="Use the final record filenames")
    args = parser.parse_args()
    raise SystemExit(int(bool(verify(args.folder, args.manifest, args.flat))))
