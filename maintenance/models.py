"""Identify the accepted docking outputs by model name and analysis record."""
import argparse
from collections import defaultdict
import hashlib
from pathlib import Path
from common import ROOT, STAGE, check, digest, dry_report, entry, guard, items, pack, table

CAMPAIGNS = ["haddock3_D1-D5", "haddock3_restraint_10k400_2026-10-20", "haddock3_SCR16-20"]
REPORTS = ["independent_full_audit_2026-10-14/all_models.csv",
           "restraint_final_results_2026-10-21/analysis/model_metrics.csv",
           "SCR16-20_results_2026-11-06/analysis/model_metrics.csv",
           "cluspro_selection_2026-10-18/all_models.csv"]
COUNTS = {
    "02_global": {f"D{i}":n for i,n in enumerate([975,980,968,986,969,972],1)},
    "03_regional": {f"{arm}_s{seed}": n for arm, counts in
                    [("E1_D4",(391,391,395)), ("E1_D6",(0,382,392)),
                     ("E2_D4",(400,399,400)), ("E2_D6",(399,398,399))]
                    for seed,n in zip((100917,200917,300917),counts)},
    "04_boundary": {"SCR16-20_F12":197},
    "05_centres": {f"D{i}":n for i,n in enumerate([100,113,110,101,110,98],1)}
}
POSES = {"E2_D6_s100917/emref_295.pdb":"C01", "E2_D4_s200917/emref_393.pdb":"C02",
         "E2_D6_s200917/emref_186.pdb":"S3a", "E2_D4_s200917/emref_185.pdb":"S3b",
         "E1_D4_s100917/emref_22.pdb":"S3c", "SCR16-20_F12/emref_113.pdb":"S4_113",
         "SCR16-20_F12/emref_136.pdb":"S4_136"}


def identify(src, centres):
    for i,(stage, counts) in enumerate(COUNTS.items()):
        metrics = {}
        for m in items(src/"reports/docking"/REPORTS[i]):
            run = m.get("job", m.get("run", "SCR16-20_F12"))
            key = run + "/" + m["model"]
            check(key not in metrics, key)
            metrics[key] = m
        for run, n in counts.items():
            folder = centres/run if i==3 else src/(CAMPAIGNS[i]+"_runs")/("run_"+run+"_full")/"4_emref"
            paths = sorted(folder.glob("model.*.pdb" if i==3 else "emref_*.pdb*"))
            check(len(paths)==n, (stage,run,n,len(paths)))
            for p in paths:
                key = run+"/"+p.name.removesuffix(".gz")
                m = metrics.pop(key)
                ref = m.get("source_sha256", m.get("sha256",""))
                status = "hold-rights" if i==3 else "include"
                name = stage+"_"+run
                member = stage[3:]+"/"+run+"/"+p.name
                row = entry(src,p,name,member,run,POSES.get(key,""),status,ref)
                record = dict(stage=stage,run=run,model=p.name,illustration=POSES.get(key,""),
                              score=m.get("score",m.get("center_score","")),
                              rank=m.get("rank",m.get("rank_all","")),cluster=m["cluster"],
                              mode=m.get("mode",""),members=m.get("members",""),
                              bytes=row["bytes"],sha256=ref,
                              comparison="prior SHA-256" if ref else "run and filename",
                              archive="" if i==3 else row["archive"],member="" if i==3 else member,
                              decision=status)
                yield row,record
        check(not metrics, (stage,len(metrics)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("centres",type=Path,help="Directory containing the six original ClusPro input groups")
    parser.add_argument("--git-root",type=Path,default=ROOT)
    parser.add_argument("--build",action="store_true")
    args = parser.parse_args()
    src = args.source.resolve()
    guard(args.git_root.resolve(),src)
    pairs = list(identify(src,args.centres.resolve()))
    check(len(pairs)==11025,"model count")
    dry_report([r for r,m in pairs],"models")
    if not args.build:
        return
    groups = defaultdict(list)
    for r,m in pairs:
        groups[r["archive"]].append(r)
    for name, group in groups.items():
        if group[0]["decision"]=="include":
            pack(src,group)
        else:
            for r in group:
                check(digest(src/r["source"])==r["sha256"],r["member"])
    for r,m in pairs:
        m["sha256"]=r["sha256"]
    check(len({m["sha256"] for r,m in pairs})==11025,"duplicate coordinate identity")
    (STAGE/"private/models.csv").write_bytes(table(r for r,m in pairs))
    (STAGE/"private/original_model_manifest.csv").write_bytes(table(m for r,m in pairs))


if __name__=="__main__":
    main()
