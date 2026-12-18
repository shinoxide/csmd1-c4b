"""Derive the compact examples from the two original poses, verification CSVs and matched MD times."""
import csv
import io
import itertools
import math
import zipfile
from collections import defaultdict
from pathlib import Path
from common import check, digest, items, load, table
from models import CAMPAIGNS, POSES

MOTION = {"C01":"C01_200ns_motion_interface_2026-11-21_01","C02":"C02_200ns_motion_interface_2026-12-04_02"}
REVIEWS = {"C01":"C01_200ns_parallel800_three_replica_review_2026-12-01",
           "C02":"C02_200ns_parallel800_analysis_2026-12-05"}


def read_bundle(root, bundle, member):
    with zipfile.ZipFile(root/"manuscript"/("CSMD1_C4b_Figure_"+bundle+".zip")) as z:
        return list(csv.DictReader(io.StringIO(z.read(member).decode("utf-8-sig").replace("\r",""))))


def dock_examples(root):
    campaign=root/"reports/docking/restraint_final_results_2026-10-21"
    footprint=read_bundle(root,"S12_ChimeraX","C4b_footprints.csv")
    distances=read_bundle(root,"2_ChimeraX_v2","Figure_2_contacts.csv")
    contacts=[]
    copies=[]
    for key,pose in POSES.items():
        if pose not in ("C01","C02"):
            continue
        run,model=key.split("/")
        p=root/(CAMPAIGNS[1]+"_runs")/("run_"+run+"_full")/"4_emref"/model
        q=next((campaign/"candidates").glob(pose+"_*"+model))
        expected=next(r for r in items(campaign/"analysis/MD_candidate_manifest.csv") if r["key"]==key)
        check(digest(q)==expected["copy_sha256"],q.name)
        prepared=next((root/"schrodinger_MD_prep").glob(pose+"_*_prepared.pdb"))
        review=root/"reports/md_preparation"
        ref=(load(review/"c01_prepared_validation_2026-10-22/audit.json")["prepared_sha256"] if pose=="C01"
             else load(review/"charmm_gui_C02_preparation_review_2026-10-27/source_profile.json")["source_PDB_sha256"])
        check(digest(prepared)==ref,prepared.name)
        copies.append(dict(pose=pose,source=key,source_sha256=digest(p),display=q.name,
                           display_sha256=digest(q),prepared=prepared.name,prepared_sha256=ref))
        def atoms(file):
            return [l for l in file.read_text().splitlines() if l.startswith(("ATOM  ","HETATM"))]
        original=atoms(p)
        check([l[30:54] for l in original]==[l[30:54] for l in atoms(q)],key)
        cells=defaultdict(list)
        xyz={}
        pairs={}
        for line in original:
            part=line[21]
            idx=int(line[22:26])
            name=line[12:16].strip()
            if name.lstrip("123").startswith("H") or line[17:20].strip() in ("ACE","NME","CT3"):
                continue
            point=tuple(float(line[x:x+8]) for x in (30,38,46))
            xyz[part,idx,name]=point
            cell=tuple(math.floor(x/5) for x in point)
            if part=="A":
                cells[cell].append((idx,point))
            elif part=="B":
                for near in itertools.product(*(range(x-1,x+2) for x in cell)):
                    for other,position in cells.get(near,()):
                        delta=math.dist(point,position)
                        if delta<=5:
                            pairs[other,idx]=min(delta,pairs.get((other,idx),math.inf))
        meta=load(campaign/"analysis"/(run+".json"))
        accepted={(r["r"],r["l"]):r["distance"] for r in meta["details"][model]["pairs"] if not r["cap"]}
        check(pairs.keys()==accepted.keys(),(key,pairs.keys()^accepted.keys()))
        for (a,b),dist in sorted(pairs.items()):
            check(abs(accepted[a,b]-dist)<1e-4,(key,a,b,dist))
            contacts.append(dict(pose=pose,C4b=a,CSMD1=b,distance_A=dist))
        for r in distances:
            if r["PDB_source"].startswith(pose):
                for protein,part in [("C4b","A"),("CSMD1","B")]:
                    idx=int(r[protein+"_residue"][3:])
                    point=xyz[part,idx,r[protein+"_atom"]]
                    for dim,x in zip("xyz",point):
                        r[protein+"_"+dim]=x
    return {"C4b_footprints.csv":table(footprint), "atom_distances.csv":table(distances),
            "pose_contacts.csv":table(contacts), "pose_lineage.csv":table(copies),
            "FI_screen.csv":table(read_bundle(root,"S12_ChimeraX","FI_screen.csv"))}


def endpoints(root):
    out=[]
    ref=[]
    for pose,rep,energy in [("C01","replicate","TOTAL"),("C02","replica","total")]:
        d=root/"reports/md_preparation"/REVIEWS[pose]
        for r in items(d/"endpoint_summary.csv"):
            if r["window"]=="full200":
                ref.append(dict(replica=r[rep],mean=r["mean"]))
        motion=root/"MD_analysis_results"/MOTION[pose]
        sample={}
        for j in range(1,4):
            run=pose+"_R"+str(j)
            count=0
            for t in items(motion/run/"motion_interface_timeseries.csv"):
                check(int(t["frame"])==count and abs(float(t["production_time_ns"])-.005-.01*count)<1e-8,run)
                if count%25==0:
                    sample[run,count]=t
                count+=1
            check(count==20000,run)
        for r in items(d/"endpoint_frames.csv"):
            run=r[rep]
            i=int(r["production_index"])
            t=sample.pop((run,i))
            check(abs(float(t["production_time_ns"])-float(r["production_time_ns"]))<1e-8,run)
            out.append(dict(replica=run,production_index=i,time_ns=r["production_time_ns"],kcal_mol=r[energy],
                            pairs_4p5A=t["contact_pairs_4p5A"],image_pairs=t["periodic_image_interpartner_residue_pairs_4p5A"],
                            cap_pairs=t["cap_contact_residue_pairs"]))
        check(not sample,pose)
    return {"endpoints.csv":table(out),"reference_means.csv":table(ref)}


def trajectory_inventory(root):
    selected=[]
    views=[]
    md=root/"MD_analysis_results"
    for c in ("C01","C02"):
        v=next(md.glob(c+"_200ns_verification_*_01"))
        s=next(md.glob(c+"_200ns_structural_preprocessing_*_01"))
        for j in range(1,4):
            rep=f"{c}_R{j}"
            request=load(v/rep/"reader_request.json")
            before=load(v/rep/"source_hashes_before.json")
            check(before==load(v/rep/"source_hashes_after.json"),rep)
            view=load(s/rep/"output_files_sha256.json")
            sizes=load(s/rep/"preprocessing_result.json")["output_bytes"]
            collection=load(v/rep/"metadata/collection.json")["inventory"]
            for k in ("xtc","tpr"):
                name=Path(request[k]).name
                views.append(dict(replica=rep,selection="full system",file=name,sha256=before[request[k]],
                                  bytes=collection[f"run/{rep}/production/{name}"]["size_bytes"],scope="excluded"))
            for k,filename in [("unfitted","protein_unfitted.xtc"),("MG15","protein_MG15_fit.xtc"),
                               ("scaffold","protein_scaffold_fit.xtc")]:
                views.append(dict(replica=rep,selection="protein",file=filename,sha256=view[filename],
                                  bytes=sizes[k],scope="planned" if k=="unfitted" else "derived view"))
            p=s/rep/"protein.tpr"
            check(digest(p)==view["protein.tpr"],rep)
            views.append(dict(replica=rep,selection="protein",file=p.name,sha256=digest(p),
                              bytes=p.stat().st_size,scope="rights review"))
            native=load(s/rep/"protein_unfitted_native_summary.json")
            check(native["frames"]==20000 and native["periodic_box_expected"],rep)
            selected.append(dict(replica=rep,source_member=f"{s.name}/{rep}/protein_unfitted.xtc",
                                 member=rep+"/protein_unfitted.xtc",bytes=sizes["unfitted"],
                                 sha256=view["protein_unfitted.xtc"],atoms=native["atoms"],frames=native["frames"],
                                 precision_nm="0.0001",first_ns="0.005",last_ns="199.995",spacing_ps=10))
    return {"trajectories.csv":table(selected),"coordinate_scope.csv":table(views)}
