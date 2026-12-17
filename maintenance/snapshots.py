"""Assemble 800 protein snapshots per replica, preserving checkpoint provenance."""
from pathlib import Path
from common import ROOT, STAGE, check, digest, dry_report, entry, guard, items, load, pack, table
from examples import REVIEWS
import argparse
from collections import defaultdict


def coordinates(root):
    results=root/"MD_analysis_results"
    reviews=root/"reports/md_preparation"
    pins=load(reviews/REVIEWS["C01"]/"authenticated_inputs_sha256.json")
    checkpoint=results/"C02_mmpbsa_200ns_throughput_2026-12-01_01/calculations"
    for j in range(1,4):
        rep=f"C01_R{j}"
        for i in range(0,20000,25):
            p=results/f"C01_mmpbsa_200ns_parallel800_R{j}_2026-11-22_01"/"input_coordinates"/f"p{i:05}.npz"
            src=results/"C01_mmpbsa_200ns_parallel800_coordinates_2026-11-22_01"/rep/"frames"/p.name
            yield p,rep,i,"C01 coordinate export",pins[src.relative_to(root).as_posix()]
    for r in items(reviews/REVIEWS["C02"]/"endpoint_frames.csv"):
        rep=r["replica"]
        i=int(r["production_index"])
        used=r["reuse_checkpoint"]=="True"
        directory=checkpoint if used else results/f"C02_mmpbsa_200ns_parallel800_{rep[-2:]}_2026-12-02_01/calculations"
        p=directory/r["case_id"]/"coordinates.npz"
        yield p,rep,i,"C02 throughput" if used else "C02 production",r["sha256"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("--git-root",type=Path,default=ROOT)
    parser.add_argument("--build",action="store_true")
    args=parser.parse_args()
    src=args.source.resolve()
    guard(args.git_root.resolve(),src)
    groups=defaultdict(list)
    maps=[]
    for p,rep,i,origin,sha in coordinates(src):
        member=f"snapshots/{rep}/p{i:05}.npz"
        groups[rep].append(entry(src,p,"09_coordinates_"+rep,member,rep,origin,sha=sha))
        maps.append(dict(replica=rep,production_index=i,production_time_ns=f"{0.005+i*.01:.3f}",
                         source_index=i+225,absolute_ps=2380+10*i,origin=origin,member=member,sha256=sha))
    check(len(groups)==6 and len(maps)==4800,"snapshot counts")
    for rep,records in groups.items():
        check([r["production_index"] for r in maps if r["replica"]==rep]==list(range(0,20000,25)),rep)
    dry_report([r for group in groups.values() for r in group],"coordinates")
    if args.build:
        for group in groups.values():
            pack(src,group)
        (STAGE/"private/snapshot_index.csv").write_bytes(table(maps))


if __name__=="__main__":
    main()
