"""Check a complete record or a selected download against the reviewed archive hashes."""
import argparse
from collections import Counter
import hashlib
import fnmatch
from pathlib import Path, PurePosixPath
import re
import stat
from zipfile import ZipFile

from replay import check, read
from verify_trajectories import filename, inventory, verify

ROOT = Path(__file__).resolve().parents[1]
SIDECARS = {"README.md", "ATTRIBUTION.md", "file_manifest.csv", "model_manifest.csv",
            "figure_table_index.csv", "asset_checksums.csv", "snapshot_index.csv",
            "trajectory_inventory.csv", "excluded_topologies.csv", "SHA256SUMS"}
HISTORY = "11_historical_sources.zip"
REPLAY = {"06_docking_analysis.zip", "08_md_analysis.zip", "09_endpoints.zip", "10_source_data.zip"}


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def safe(name):
    parts = name.split("/")
    return (all(p not in ("", ".", "..") and not p.endswith((" ", ".")) for p in parts)
            and not any(c in name for c in "\\:\0") and not PurePosixPath(name).is_absolute())


def sums(folder):
    entries = {}
    for line in (folder/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        sha, sep, name = line.partition("  ")
        check(sep and re.fullmatch("[0-9a-f]{64}", sha) and name not in entries
              and safe(name) and "/" not in name and name != "SHA256SUMS", "Bad checksum list")
        entries[name] = sha
    return entries


def audit_archive(path, expected, deep=False, destination=None):
    with ZipFile(path) as z:
        actual = set()
        for info in z.infolist():
            m = info.filename
            check(safe(m) and m.casefold() not in actual and not info.is_dir()
                  and not stat.S_ISLNK(info.external_attr >> 16), m)
            check(not m.lower().endswith((".tpr", ".top", ".itp", ".prmtop", ".psf", ".cxs", ".log",
                                          ".docx", ".maegz", ".edr", ".xtc", ".trr", ".cpt")), m)
            actual.add(m.casefold())
            row = expected[m]
            check(info.file_size == int(row["bytes"]) and row["decision"] == "include", m)
            if deep or destination:
                with z.open(info) as reader:
                    data = reader.read()
                check(hashlib.sha256(data).hexdigest() == row["sha256"], m)
                if destination:
                    out = destination/m
                    check(out.resolve().is_relative_to(destination.resolve()), m)
                    out.parent.mkdir(parents=True, exist_ok=True)
                    with out.open("xb") as f:
                        f.write(data)
        check(len(actual) == len(expected), path.name)


def verify_history(folder, members):
    """Cross-check archive membership with the provenance table supplied in Git."""
    ledger = ROOT/"manifests/source_files.csv"
    expected = {"README.md", "LICENSE", "manifests/source_files.csv"}
    with ZipFile(folder/HISTORY) as z:
        check(z.read("manifests/source_files.csv") == ledger.read_bytes(), "Source inventory differs")
        check(z.read("LICENSE") == (ROOT/"LICENSE").read_bytes(), "Software licence differs")
        for row in read(ledger):
            name = row["file"]
            check(safe(name), name)
            if row["location"] == "repository":
                check(name.startswith("configs/") and digest(ROOT/name) == row["distributed_sha256"], name)
            else:
                check(row["location"] == HISTORY and name.startswith("workflows/reference/"), name)
                check(members[HISTORY][name]["sha256"] == row["distributed_sha256"], name)
                expected.add(name)
        check(expected == set(z.namelist()), "Unexpected historical source files")


def validate_metadata(folder, members, present):
    verify_history(folder, members)
    models = list(read(folder/"model_manifest.csv"))
    check(len(models) == len({r["sha256"] for r in models}) == 11025, "Duplicated or missing models")
    check(Counter(r["stage"] for r in models) == {"02_global": 5850, "03_regional": 4346,
          "04_boundary": 197, "05_centres": 632}, "Model counts")
    for r in models:
        if r["stage"] == "05_centres":
            check(r["decision"] == "hold-rights" and not r["archive"] and not r["member"], r["model"])
        else:
            check(members[r["archive"]][r["member"]]["sha256"] == r["sha256"], r["model"])
    snapshots = list(read(folder/"snapshot_index.csv"))
    check(len(snapshots) == 4800, "Snapshot count")
    for r in snapshots:
        i = int(r["production_index"])
        check(int(r["absolute_ps"]) == 2380+10*i and int(r["source_index"]) == 225+i
              and abs(float(r["production_time_ns"])-(.005+.01*i)) < 1e-8, r["member"])
        check(members[r["archive"]][r["member"]]["sha256"] == r["sha256"], r["member"])
    for r in inventory():
        group = [s for s in snapshots if s["replica"] == r["replica"]]
        check(sorted(int(s["production_index"]) for s in group) == list(range(0, 20000, 25)), r["replica"])
        expected = ({"earlier calculation": 400, "parallel800": 400} if r["replica"].startswith("C01")
                    else {"throughput checkpoint": 20, "parallel800": 780})
        check(Counter(s["evaluation"] for s in group) == expected, r["replica"])
    check(len(list(read(folder/"excluded_topologies.csv"))) == 26, "Topology inventory")
    for name in ("asset_checksums.csv", "figure_table_index.csv"):
        check((folder/name).read_bytes() == (ROOT/"manifests"/name).read_bytes(), name)
    for asset in read(folder/"asset_checksums.csv"):
        if asset["figure"].startswith("S"):
            image = members["10_views.zip"]["figures/"+asset["filename"]]
            check(image["sha256"] == asset["embedded_png_sha256"] == asset["source_sha256"], asset["figure"])
    for row in read(folder/"figure_table_index.csv"):
        for name in row["historical_members"].split("|"):
            if name:
                check(name in members[HISTORY], name)
        pool = []
        for name in row["archives"].split("|"):
            check(name in members, name)
            pool.extend(members[name])
        for pattern in row["members_or_pattern"].split(" | "):
            check(any(fnmatch.fnmatchcase(key, pattern) for key in pool), pattern)
    check(len(list(read(folder/"trajectory_inventory.csv"))) == 6, "Trajectory inventory")
    for expected, row in zip(inventory(), read(folder/"trajectory_inventory.csv"), strict=True):
        check(all(row[k] == v for k, v in expected.items()) and row["record_file"] == filename(expected)
              and row["status"] == ("verified" if present else "pending"), row["replica"])
    if present:
        check(not verify(folder, flat=True), "XTC verification")


def run(folder, deep=False, extract=None, subset=False, require_xtc=False):
    pins = {r["archive"]: r for r in read(ROOT/"manifests/archive_checksums.csv")}
    checksums = sums(folder)
    coord = {filename(r) for r in inventory()}
    found = {p.name for p in folder.iterdir()}
    present = found & coord
    if subset:
        check(not require_xtc, "Use --require-xtc only with a complete record")
        required = REPLAY | {"SHA256SUMS", "file_manifest.csv"}
        check(required <= found, "Missing replay downloads "+str(required-found))
    else:
        check(not present or present == coord, "Partial trajectory set")
        check(present or not require_xtc, "Six trajectories are still pending")
        required = set(pins) | SIDECARS | present
        check(found == required and set(checksums) == required-{"SHA256SUMS"}, "Unexpected or missing record files")
    for name in sorted(required):
        p = folder/name
        check(p.is_file() and not p.is_symlink(), name)
        if name == "SHA256SUMS":
            continue
        if name in pins:
            check(p.stat().st_size == int(pins[name]["bytes"]) and checksums[name] == pins[name]["sha256"], name)
        check(digest(p) == checksums[name], name)
    members = {name: {} for name in pins}
    for r in read(folder/"file_manifest.csv"):
        group = members[r["archive"]]
        check(r["member"] not in group, r["member"])
        group[r["member"]] = r
    if extract:
        check(not extract.exists(), "Choose a new extraction directory")
        extract.mkdir(parents=True)
    for name in sorted(required & set(pins)):
        check(len(members[name]) == int(pins[name]["members"]), name)
        audit_archive(folder/name, members[name], deep, extract if name in REPLAY else None)
    if not subset:
        validate_metadata(folder, members, present)
    print("Verified", len(required), "files.", "Replay subset." if subset else
          ("Six XTCs present." if present else "Six XTCs pending."))
    if deep:
        print("ZIP CRC and SHA-256 verified for every selected member.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--deep", action="store_true")
    parser.add_argument("--require-xtc", action="store_true")
    parser.add_argument("--subset", action="store_true", help="Only check the four numerical replay ZIPs and two indexes")
    parser.add_argument("--extract", type=Path, help="Extract the four numerical replay ZIPs into a new folder")
    args = parser.parse_args()
    run(args.folder, args.deep, args.extract, args.subset, args.require_xtc)
