"""Curate the coordinate inputs, numerical analyses and compact figure data. No production jobs."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
from common import ROOT, STAGE, check, digest, dry_report, entry, guard, items, load, pack, table
from examples import MOTION, REVIEWS, dock_examples, endpoints, trajectory_inventory
from models import CAMPAIGNS


def select(root):
    md=root/"MD_analysis_results"
    sim=root/"MD_simulation"
    dock=root/"reports/docking"
    reviews=root/"reports/md_preparation"

    def mapped(name,base,sub,patterns,rep="",pins=None):
        for pattern in patterns.split():
            files=sorted(p for p in base.glob(pattern) if p.is_file())
            check(files,(base,pattern))
            for p in files:
                rel=p.relative_to(base).as_posix()
                pin=pins[rep+"/"+rel] if pins else ""
                yield entry(root,p,name,sub+"/"+rel,rep,"original",sha=pin)

    a="01_structures"
    yield from mapped(a,root/"data","alphafold","AF-Q96PZ7-F*-model_v6.pdb")
    yield from mapped(a,root/"prot_to_dock2","prepared","*prepared.pdb")
    yield from mapped(a,root/"prot_to_dock3","cluspro_input","C4b_ClusPro_TYR_from_prepared.pdb")
    yield from mapped(a,root/"fill_loops","rebuilding","5JTW_ABC.pdb C4b_BL0004_TYS.pdb modeller/out/summary.tsv modeller/out/c4b_fill.ali")
    for stage,folder in zip(("global","regional","boundary"),CAMPAIGNS):
        yield from mapped(a,root/folder,stage,"inputs/*.pdb audit/residue_mapping.csv restraints/C4b_keep_assembly.tbl")
    yield from mapped(a,root/CAMPAIGNS[1],"regional","restraints/E*.tbl restraints/E*.act-pass")
    yield from mapped(a,dock/"selection_explainer_2026-10-15","domains","domain_annotations.json")
    yield from mapped(a,dock/"SCR16-20_results_2026-11-06/analysis","domains","domain_definitions.json")
    a="06_docking_analysis"
    for sub,folder,patterns in [
        ("global","independent_full_audit_2026-10-14","all_models.csv context_metrics.csv all_contacts.jsonl.gz"),
        ("agreement","haddock_cluspro_agreement_2026-10-18","*screen.csv inventory.csv case_contacts.csv closest_pairs.csv mode_summary.csv motif_families.csv qualifying_pairs.csv residue_preferences.csv run_pair_summary.csv run_summary.csv threshold_sensitivity.csv"),
        ("restraints","restraint_docking_strategy_2026-10-18","*.csv"),
        ("regional","restraint_final_results_2026-10-21/analysis","model_metrics.csv domain_contacts.csv E?_D?_s??????.json E*_vs_*.npz candidate_checks.json candidate_prior_comparison.json"),
        ("boundary","SCR16-20_results_2026-11-06/analysis","*.csv contacts.json SCR16_within.npz")]:
        yield from mapped(a,dock/folder,sub,patterns)
    for c,date in [("C01","2026-11-21"),("C02","2026-11-23")]:
        review=reviews/REVIEWS[c]
        yield from mapped("07_md_setups",root/"schrodinger_MD_prep",c,c+"_*_prepared.pdb",c)
        v=next(md.glob(c+"_200ns_verification_*_01"))
        source_hashes=load(v/(c+"_R1")/"source_authentication_after.json")["original_input_sha256_verified"]
        setup=sim/(c+"_ilifu_workflow")/"inputs"
        for name in ("step3_input.gro","index.ndx"):
            yield entry(root,setup/name,"07_md_setups",c+"/"+name,c,"original",sha=source_hashes[name])
        batches={"verification":v,"physical_qc":md/f"{c}_200ns_physical_qc_{date}_01",
                 "structural_preprocessing":md/f"{c}_200ns_structural_preprocessing_{date}_01",
                 "motion_interface":md/MOTION[c]}
        hashes={}
        for stage,batch in batches.items():
            receipt=next(reviews.glob(f"{c}_200ns_{stage}_{batch.name[-2:]}_review_*"))
            hashes[stage]=load(receipt/"downloaded_files_sha256.json")
        for j in range(1,4):
            rep=f"{c}_R{j}"
            for p in sorted((v/rep/"metadata/run"/rep).glob("*/run.mdp")):
                yield entry(root,p,"07_md_setups",f"settings/{rep}/{p.parent.name}/run.mdp",rep,
                            "executed input",sha=hashes["verification"][p.relative_to(v).as_posix()])
            for key,sub,patterns in [("verification","verification","frames.csv coverage_blocks.csv active_tpr_decoded.json"),
                                     ("physical_qc","qc","*.csv"),
                                     ("structural_preprocessing","preprocessing","*.csv *.npz"),
                                     ("motion_interface","motion","*.csv *.csv.gz")]:
                yield from mapped("08_md_analysis",batches[key]/rep,sub+"/"+rep,patterns,rep,hashes[key])
            if c=="C02":
                replay=root/f"tmp/C02_200ns_parallel800_R{j}_final_replay_2026-12-05"
                pins=load(review/"summary.json")["audits"][rep]["input_sha256"]
                for f,h in pins.items():
                    check(digest(replay/f)==h,f)
                yield from mapped("09_decomposition",replay,rep,"binding_residues.csv.gz",rep)
            else:
                yield from mapped("09_decomposition",review,rep,f"residue_data_R{j}.npz",rep)
        for p in sorted(review.glob("*.csv")):
            if p.name.startswith(("historical_","technical_","energy_geometry_common","energy_geometry_matched","flag_context_")):
                continue
            yield entry(root,p,"09_endpoints",c+"/"+p.name,c,"accepted analysis")
        method=next(sim.glob("MD_"+c+"_mmpbsa_200ns_parallel800_2026-*_v1"))
        yield from mapped("09_endpoints",method/("accepted_mdin" if c=="C01" else "decomp_inputs"),c+"/sander","*.in",c)
    movies=md/"C01_C02_200ns_remote_movies_2026-12-07_01"
    manifest=load(movies/"output_files_sha256.json")
    for r in mapped("10_videos",movies,"videos","movies/*/*.mp4 inputs/*/frames.csv camera_bounds.json"):
        r["sha256"]=manifest[r["member"].removeprefix("videos/")]
        if r["member"].count("/")>1:
            r["run"]=r["member"].split("/")[2]
        yield r
    yield from mapped("10_views",root/"tmp/fig2_v2_dec15","fig2","mats2.npz")
    audit = root/"reports/input_reviews/thread_review_2026-10-13"
    yield from mapped("10_views",audit,"S13","5O32_C3b_CA.pdb C4b_CA.pdb")
    for name, payload in alignment(root).items():
        yield entry(root,None,"10_views",name,"5O32","US-align output with local directories removed",
                    sha=hashlib.sha256(payload).hexdigest(),size=len(payload))
    for row in items(ROOT/"manifests/asset_checksums.csv"):
        if row["figure"].startswith("S"):
            check(row["source_sha256"] == row["embedded_png_sha256"], row["figure"])
            yield entry(root,root/row["source_asset"],"10_views","figures/"+row["filename"],
                        row["figure"],"supplementary panel",sha=row["embedded_png_sha256"])
    art = root/"tmp/c4b_structural_context"
    yield from mapped("10_views",art,"S13","clashes.npz surf.npz C4b_ribbon.npz C3_ribbon.npz "
                      "C2_ribbon.npz FI_ribbon.npz E1_ribbon.npz")
    yield entry(root,root/"tmp/revision_pair_1217/ribbon.npz","10_views","S13/C3b_ribbon.npz",
                "5O32","transformed C3b cartoon")


def alignment(root):
    source = root/"reports/input_reviews/thread_review_2026-10-13/5O32_alignment.txt"
    lines = source.read_text(encoding="utf-8").splitlines()
    for i, name in enumerate(("5O32_C3b_CA.pdb","C4b_CA.pdb"),1):
        prefix = f"Name of Structure_{i}: "
        index, = [j for j, line in enumerate(lines) if line.startswith(prefix)]
        lines[index] = prefix + lines[index][lines[index].index(name):]
    return {"S13/5O32_alignment.txt": ("\n".join(lines)+"\n").encode()}


def held(src):
    for c in ("C01","C02"):
        sim=src/"MD_simulation"
        base=sim/(c+"_ilifu_workflow")/"inputs"
        for p in [base/"topol.top",*sorted(base.glob("toppar/*.itp"))]:
            yield entry(src,p,"07_topologies",c+"/"+p.relative_to(base).as_posix(),c,"CHARMM","hold-rights",digest(p))
        method=next(sim.glob("MD_"+c+"_mmpbsa_200ns_parallel800_2026-*_v1"))
        for p in sorted((method/"topologies").glob("*.prmtop")):
            yield entry(src,p,"09_topologies",c+"/"+p.name,c,"converted topology","hold-rights",digest(p))
        for p in sorted((src/"MD_analysis_results").glob(c+"_200ns_structural_preprocessing_*/C0?_R?/protein.tpr")):
            yield entry(src,p,"07_topologies",p.parent.name+"/protein.tpr",p.parent.name,"protein subset","hold-rights",digest(p))


def generate(src):
    files={**dock_examples(src),**endpoints(src),**trajectory_inventory(src)}
    d=src/"reports/docking/restraint_final_results_2026-10-21/analysis"
    panel=[{k:r[k] for k in ("id","key","panel","panel_metrics")} for r in load(d/"candidate_manifest.json")["candidates"]]
    files["seed_panels.json"]=(json.dumps(panel,indent=2)+"\n").encode()
    return files


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("--git-root",type=Path,default=ROOT)
    parser.add_argument("--build",action="store_true")
    args=parser.parse_args()
    src=args.source.resolve()
    guard(args.git_root.resolve(),src)
    generated=generate(src)
    records=list(select(src))
    for name,b in generated.items():
        records.append(entry(src,None,"10_source_data",name,origin="generated",sha=hashlib.sha256(b).hexdigest(),size=len(b)))
    restricted=list(held(src))
    dry_report(records+restricted,"data")
    if not args.build:
        return
    (STAGE/"private/held.csv").write_bytes(table(restricted))
    groups=defaultdict(list)
    for r in records:
        groups[r["archive"]].append(r)
    for name,group in groups.items():
        pack(src,group,alignment(src) if name == "10_views.zip" else generated)
    for name,b in generated.items():
        dest=ROOT/("manifests" if name in ("trajectories.csv","coordinate_scope.csv") else "examples")/name
        dest.parent.mkdir(exist_ok=True,parents=True)
        if dest.exists():
            check(dest.read_bytes()==b,"Changed reference data "+name)
        else:
            dest.write_bytes(b)


if __name__=="__main__":
    main()
