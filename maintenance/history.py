"""Assemble the reviewed historical sources without importing or executing them."""
import argparse
from pathlib import Path

from common import ROOT, STAGE, check, dry_report, entry, guard, items, pack

GROUP = "11_historical_sources"
LEDGER = "manifests/source_files.csv"


def build(source, write):
    guard()
    check(source.is_dir(), "Supply the parent of the curated workflows directory")
    records = []
    for row in items(ROOT/LEDGER):
        if row["location"] == "repository":
            continue
        name = row["file"]
        check(row["location"] == GROUP+".zip" and name.startswith("workflows/reference/")
              and name.endswith((".py", ".json")), name)
        records.append(entry(source, source/name, GROUP, name, origin="curated "+row["role"],
                             sha=row["distributed_sha256"]))
    check(len(records) == 120, "Incomplete historical source selection")
    generated = {"README.md": (ROOT/"maintenance/templates/history.md").read_bytes(),
                 "LICENSE": (ROOT/"LICENSE").read_bytes(), LEDGER: (ROOT/LEDGER).read_bytes()}
    for name, data in generated.items():
        records.append(entry(source, None, GROUP, name, origin="documentation and provenance", size=len(data)))
    dry_report(records, "history", write=write)
    if write:
        pack(source, records, generated)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=STAGE/"private/history",
                        help="Directory containing the reviewed workflows/reference tree")
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    build(args.source.resolve(), args.build)
