"""Preview six approved transfers. Only --fetch invokes rsync, then verifies offline."""
import argparse
import os
import re
import shutil
import subprocess
import sys

from common import ROOT, STAGE, check, guard

sys.path.insert(0, str(ROOT/"scripts"))
from verify_trajectories import inventory, filename, verify


def remote_base():
    value = os.environ.get("CSMD_REMOTE")
    if not value:
        settings = STAGE/"private/transfer.env"
        check(settings.is_file() and not settings.is_symlink(),
              "Set CSMD_REMOTE to user@host:/absolute/results/directory")
        value = settings.read_text(encoding="utf-8").strip().removeprefix("export CSMD_REMOTE=")
    check(re.fullmatch(r"[A-Za-z0-9_][a-zA-Z0-9._-]*@[a-zA-Z0-9.-]+:/[a-zA-Z0-9_./-]+", value)
          and ".." not in value, "Invalid remote. Supply only the remote results directory.")
    return value.rstrip("/")


def transfer_plan(base):
    guard()
    source = STAGE/"incoming"
    for r in inventory():
        out = source/r["member"]
        check(out.resolve() == out and not out.is_symlink(), "Unexpected link")
        check(not (STAGE/"record"/filename(r)).exists(), "Already imported. Use record.py --import-xtc to resume.")
        out.parent.mkdir(exist_ok=True)
        yield ["rsync", "-rt", "--checksum", "--partial", "--progress", "--",
               base+"/"+r["source_member"], str(out)], r


def main(fetch):
    base = remote_base() if fetch else "REMOTE"
    plan = list(transfer_plan(base))
    if fetch:
        check(shutil.which("rsync"), "rsync is required in your Bash environment")
    for command, row in plan:
        print(row["source_member"], "->", row["member"], flush=True)
        if fetch:
            subprocess.run(command, check=True)
    if fetch:
        check(not verify(STAGE/"incoming"), "Correct the failed transfers before importing")
    else:
        print("Offline preview. No transfer requested.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    main(parser.parse_args().fetch)
