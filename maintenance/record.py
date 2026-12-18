"""Assemble the local data record from verified ZIPs and private member inventories."""
import argparse
from collections import Counter, defaultdict
import csv
import io
import sys
from zipfile import ZipFile

from common import ROOT, STAGE, check, digest, guard, items, public_bytes, table

sys.path.insert(0, str(ROOT/"scripts"))
from verify_trajectories import inventory, filename, state

RECORD = STAGE/"record"
PRIVATE = STAGE/"private"
TEMPLATES = ROOT/"maintenance/templates"
TEXT = ("README.md", "ATTRIBUTION.md", "figure_table_index.csv", "asset_checksums.csv",
        "file_manifest.csv", "model_manifest.csv", "snapshot_index.csv", "trajectory_inventory.csv",
        "excluded_topologies.csv", "SHA256SUMS")


def inventory_models(members):
    rows = list(items(PRIVATE/"original_model_manifest.csv"))
    check(len(rows) == len({r["sha256"] for r in rows}) == 11025, "model identity")
    sizes = defaultdict(list)
    for r in rows:
        if r["stage"] == "05_centres":
            sizes[r["run"], r["mode"]].append(int(r["members"]))
    rationale = {
        "emref_185.pdb": "S3b alternative, rank 1. SCR26 contributes 55/58 pairs. C-terminal 3210 is 3.40 A from C4b.",
        "emref_393.pdb": "C02 selected to limit fragment-boundary sensitivity. SCR24 and SCR25 account for all 61 pairs. Mutually matching poses cleared the full screen in all three seeds."
    }
    for r in rows:
        r["selection_note"] = rationale.get(r["model"], "") if r["run"] == "E2_D4_s200917" else ""
        if r["stage"] == "05_centres":
            check(not r["archive"] and not r["member"] and r["decision"] == "hold-rights", r["model"])
            r["rank"] = 1+sum(n > int(r["members"]) for n in sizes[r["run"], r["mode"]])
            r["rank_basis"] = "derived: descending members within run and mode, ties share rank"
        else:
            check(members[r["archive"], r["member"]]["sha256"] == r["sha256"], r["model"])
            r["rank_basis"] = "within-run score rank from analysis"
    return table(rows)


def inventory_snapshots(members):
    energy = {}
    with ZipFile(RECORD/"09_endpoints.zip") as z:
        for c in ("C01", "C02"):
            for r in csv.DictReader(io.StringIO(z.read(c+"/endpoint_frames.csv").decode("utf-8-sig"))):
                rep = r.get("replica", r.get("replicate"))
                idx = int(r["production_index"])
                flag = r.get("reused", r.get("reuse_checkpoint"))
                check(flag in ("True", "False"), rep)
                check((rep, idx) not in energy, rep)
                energy[rep, idx] = flag == "True"
    result = []
    used = Counter()
    for r in items(PRIVATE/"snapshot_index.csv"):
        rep = r["replica"]
        idx = int(r["production_index"])
        check(int(r["absolute_ps"]) == 2380+10*idx and int(r["source_index"]) == 225+idx, rep)
        r["archive"] = "09_coordinates_"+rep+".zip"
        check(members[r["archive"], r["member"]]["sha256"] == r["sha256"], rep)
        previous = energy.pop((rep, idx))
        used[rep] += previous
        if rep.startswith("C01"):
            r["evaluation"] = "earlier calculation" if previous else "parallel800"
        else:
            check(previous == (r["origin"] == "C02 throughput"), rep)
            r["evaluation"] = "throughput checkpoint" if previous else "parallel800"
        result.append(r)
    check(not energy and len(result) == 4800 and len(used) == 6, "snapshot join")
    check(all(n == (400 if rep.startswith("C01") else 20) for rep, n in used.items()), used)
    return table(result)


def trajectories(import_files):
    rows = inventory()
    if import_files:
        for r in rows:
            dest = RECORD/filename(r)
            p = STAGE/"incoming"/r["member"]
            check(p.resolve() == p, "Invalid incoming path")
            status = state(dest if dest.exists() else p, r)
            check(status == "OK", r["replica"]+" "+status)
        for r in rows:
            dest = RECORD/filename(r)
            if dest.exists():
                continue
            # A same-filesystem rename avoids 17.5 GB of redundant copies.
            p = STAGE/"incoming"/r["member"]
            check(not dest.is_symlink() and not dest.exists(), dest.name)
            p.rename(dest)
    present = {p.name for p in RECORD.glob("*.xtc")}
    check(not present or present == {filename(r) for r in rows}, "Incomplete set. Resume with --import-xtc")
    for r in rows:
        r["record_file"] = filename(r)
        if present:
            check(state(RECORD/filename(r), r) == "OK", r["replica"])
        r["status"] = "verified" if present else "pending"
    return rows


def write(name, data):
    check(name in TEXT, name)
    public_bytes(data, name)
    temp = PRIVATE/(name+".tmp")
    check(not temp.is_symlink() and not (RECORD/name).is_symlink(), name)
    temp.write_bytes(data)
    temp.replace(RECORD/name)


def build(import_files=False):
    guard()
    archives = sorted(RECORD.glob("*.zip"))
    names = {p.name for p in archives}
    pins = {r["archive"]: r for r in items(ROOT/"manifests/archive_checksums.csv")}
    check(names == set(pins), "Review the archive identities")
    for path in archives:
        check(not path.is_symlink(), path)
        if import_files:
            check(digest(path) == pins[path.name]["sha256"], "Original archive changed: "+path.name)
    check(names == {p.stem for p in PRIVATE.glob("*.zip.csv")}, "Archive set")
    possible = names | set(TEXT) | {filename(r) for r in inventory()}
    for p in RECORD.iterdir():
        check(p.is_file() and not p.is_symlink() and p.name in possible, "Unexpected file "+p.name)
    members = {}
    for p in archives:
        rows = list(items(PRIVATE/(p.name+".csv")))
        with ZipFile(p) as z:
            check(z.namelist() == [r["member"] for r in rows], p.name)
            for r in rows:
                key = p.name, r["member"]
                check(r["archive"] == p.name and key not in members and r["decision"] == "include", key)
                check(z.getinfo(key[1]).file_size == int(r["bytes"]), key)
                members[key] = r
    check(len(members) == sum(int(pin["members"]) for pin in pins.values()), "Member count")
    payload = {"model_manifest.csv": inventory_models(members), "snapshot_index.csv": inventory_snapshots(members),
               "file_manifest.csv": table(members.values()),
               "excluded_topologies.csv": table({k: r[k] for k in ("member","run","origin","bytes","sha256","decision")}
                                                for r in items(PRIVATE/"held.csv"))}
    for name in ("asset_checksums.csv", "figure_table_index.csv"):
        payload[name] = (ROOT/"manifests"/name).read_bytes()
    payload["ATTRIBUTION.md"] = (TEMPLATES/"ATTRIBUTION.md").read_bytes()
    rows = trajectories(import_files)
    payload["trajectory_inventory.csv"] = table(rows)
    status = ("Six verified unfitted protein XTCs are included." if rows[0]["status"] == "verified" else
              "**Pending locally.** All six unfitted protein XTCs are absent. Expected identities are listed separately.")
    payload["README.md"] = (TEMPLATES/"README.md").read_bytes().replace(b"{{TRAJECTORIES}}", status.encode())
    for name, b in payload.items():
        write(name, b)
    files = sorted(p for p in RECORD.iterdir() if p.name != "SHA256SUMS")
    hashes = {p.name: digest(p) for p in files}
    for name, pin in pins.items():
        check(hashes[name] == pin["sha256"], "Unreviewed archive bytes: "+name)
    write("SHA256SUMS", "".join(f"{sha}  {name}\n" for name, sha in hashes.items()).encode())
    total = sum(p.stat().st_size for p in RECORD.iterdir())
    pending = [r for r in rows if r["status"] == "pending"]
    projected = total+sum(int(r["bytes"]) for r in pending)
    print(len(files)+1, "files,", total, "bytes; projected with XTCs before index changes:", projected)
    check(projected < 50_000_000_000 and len(files)+1+len(pending) <= 100, "Check record quota")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--import-xtc", action="store_true", help="Verify all six first, then move into record")
    build(parser.parse_args().import_xtc)
