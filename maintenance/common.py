"""Deterministic local ZIP builder. All writes stay below the ignored staging root."""
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / ".zenodo-staging"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def items(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(records):
    records = list(records)
    out = io.StringIO(newline="")
    w = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(records)
    return out.getvalue().encode()


def public_bytes(data, label):
    # Check textual content as bytes. Never publish raw submission logs or absolute paths.
    for token in (b"/cbio/", b"/mnt/c/", b":\\Users", b":/Users", b"/home/", b"/scratch/",
                  b"@uct.", b"SLURM_JOB", b"#SBATCH", b"BEGIN PRIVATE KEY", b"ghp_", b"github_pat_"):
        check(token not in data, f"Check private content in {label}")


def screen(data, name):
    if name.startswith("workflows/reference/") and name.endswith(".py"):
        # Allow only variable lookups in the archived code. Job values and logs stay private.
        data = re.sub(rb"""os\.environ(?:\.get\(|\[)\s*(['"])SLURM_JOB_(?:ID|END_TIME)\1""",
                      b"environment_lookup", data)
    if name.endswith(".npz"):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for member in z.namelist():
                check(member.endswith(".npy"), member)
                payload = z.read(member)
                public_bytes(payload[:512], name)
                if b"'descr': '<U" in payload[:128] or b"'descr': '|S" in payload[:128]:
                    public_bytes(payload.replace(b"\x00", b""), name)
    else:
        public_bytes(gzip.decompress(data) if name.endswith(".gz") else data, name)


def guard(git_root=ROOT, src=None):
    check(git_root == ROOT and (ROOT/".git").exists(), "Run from the intended clone")
    if src is not None:
        check((src / "MD_analysis_results").is_dir(), "Select the research workspace")
        check(not ROOT.is_relative_to(src) and not src.is_relative_to(ROOT), "Keep source and build separate")
    check(not STAGE.is_symlink() and STAGE.resolve().parent == ROOT, "Invalid staging root")
    git = ["git", "-C", str(ROOT)]
    env = dict(os.environ, GIT_OPTIONAL_LOCKS="0")
    ignore = subprocess.check_output(git + ["check-ignore", "-v", ".zenodo-staging/check.csv"], env=env)
    check(b"/.zenodo-staging/" in ignore, "Explicit ignore rule required before staging")
    check(not subprocess.check_output(git + ["ls-files", "--", ".zenodo-staging"], env=env),
          "Staging data must never be tracked")
    for part in ("record", "private", "incoming"):
        directory = STAGE / part
        check(not directory.is_symlink() and directory.resolve().parent == STAGE, directory)
        directory.mkdir(exist_ok=True, parents=True)


def entry(src, file, group, member, run="", origin="", status="include", sha="", size=None):
    check(not member.startswith("/") and ".." not in member.split("/") and "\\" not in member, member)
    if file is None:
        rel = "generated/" + member
    else:
        check(file.is_file() and file.resolve().is_relative_to(src), file)
        rel = file.relative_to(src).as_posix()
        size = file.stat().st_size
    return dict(archive=group+".zip" if group else "", member=member, run=run, origin=origin,
                bytes=size, sha256=sha, decision=status, source=rel)


def pack(src, records, generated=None):
    generated = generated or {}
    name = records[0]["archive"]
    check(all(r["archive"] == name and r["decision"] == "include" for r in records), name)
    check(len({r["member"] for r in records}) == len(records), name)
    target = STAGE / "record" / name
    partial = STAGE / "private" / (name+".partial")
    check(not target.exists() and not partial.exists(), f"Use a fresh staging directory for {name}")
    with zipfile.ZipFile(partial, "x", allowZip64=True) as z:
        for row in records:
            member = row["member"]
            data = generated[member] if row["source"].startswith("generated/") else (src/row["source"]).read_bytes()
            sha = hashlib.sha256(data).hexdigest()
            check(len(data) == row["bytes"] and (not row["sha256"] or row["sha256"] == sha), member)
            row["sha256"] = sha
            screen(data, member)
            info = zipfile.ZipInfo(member, (1980, 1, 1, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            method = zipfile.ZIP_STORED if member.endswith((".gz", ".npz", ".mp4")) else zipfile.ZIP_DEFLATED
            z.writestr(info, data, compress_type=method, compresslevel=5)
    with zipfile.ZipFile(partial) as z:
        check(z.namelist() == [r["member"] for r in records], name)
        for row in records:
            data = z.read(row["member"])
            check(hashlib.sha256(data).hexdigest() == row["sha256"], row["member"])
    partial.rename(target)
    (STAGE/"private"/(name+".csv")).write_bytes(table(records))
    print(name, len(records), target.stat().st_size, "verified", flush=True)


def dry_report(records, prefix, write=True):
    totals = {}
    for r in records:
        k = (r["decision"], r["archive"])
        count, size = totals.get(k, (0, 0))
        totals[k] = count+1, size+int(r["bytes"] or 0)
    report = [dict(decision=k[0], archive=k[1], files=v[0], bytes=v[1]) for k,v in sorted(totals.items())]
    free = shutil.disk_usage(ROOT).free
    selected = sum(r["bytes"] for r in report if r["decision"] == "include")
    print(prefix, "selected input bytes", selected, "free", free, flush=True)
    if write:
        (STAGE/"private"/(prefix+"_sizes.csv")).write_bytes(table(report))
    check(selected + 1_000_000_000 < free, "Insufficient space")
    return report
