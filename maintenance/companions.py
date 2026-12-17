"""Package selected atom identities, pre-MD geometry and structural reference data."""
import argparse
from collections import defaultdict
from pathlib import Path

from common import ROOT, check, digest, dry_report, entry, guard, items, load, pack, table


def system_summary(src, c):
    base = src / "reports/md_preparation"
    path = base / ("charmm_gui_C01_PBC_audit_2026-10-25/audit.json" if c == "C01" else
                   "charmm_gui_C02_preparation_review_2026-10-27/pbc_audit.json")
    data = load(path)
    psf, box, protein = (data[key] for key in ("PSF", "box", "protein"))
    ions = psf["segment_atoms"]["IONS"]
    net = round(psf["segment_charge"]["IONS"])
    if c == "C01":
        closest = data["geometry_after_PBC_minimization"]["nearest_protein_heavy_periodic_image_A"]
        disulfides = len(protein["disulfides"])
        evidence = path
    else:
        closest = data["geometry_after"]["nearest_protein_heavy_image_A"]
        evidence = path.parent / "protein_build_audit.json"
        disulfides = len(load(evidence)["disulfides"])
    check(disulfides == (20 if c == "C01" else 18), c)
    check(abs(psf["total_charge"]) < 1e-6 and (ions + net) % 2 == 0, c)
    return dict(pose=c, total_atoms=psf["atoms"], protein_atoms=protein["atoms"],
                protein_H=protein["hydrogens"], protein_heavy=protein["atoms"]-protein["hydrogens"],
                native_residues=sum(v for k, v in psf["segment_residues"].items() if k.startswith("PRO")),
                water=psf["segment_residues"]["SOLV"], Na=(ions+net)//2, Cl=(ions-net)//2,
                protein_charge_e=-net, disulfides=disulfides, box_A=" ".join(map(str, box["lengths_A"])),
                face_clearance_A=box["minimum_protein_face_padding_A"], nearest_heavy_image_A=closest,
                pbc_audit_sha256=digest(path), disulfide_evidence_sha256=digest(evidence))


def select(src, generated):
    for c, n in (("C01", 29284), ("C02", 28420)):
        batch, = (src/"MD_analysis_results").glob(c+"_200ns_structural_preprocessing_*_01")
        review, = (src/"reports/md_preparation").glob(c+"_200ns_structural_preprocessing_01_review_*")
        pins = load(review/"downloaded_files_sha256.json")
        atoms = list(items(batch/"protein_atom_map.csv"))
        check(len(atoms) == n and [int(a["global_atom"]) for a in atoms] == list(range(1, n+1)), c)
        # Identity only. Do not export force-field charges, masses or bonded parameters.
        keys = "biological_chain biological_residue resname atom partner cap gro_protein_residue".split()
        generated[f"protein/{c}/atoms.csv"] = table(
            dict(index_0based=i, **{k: a[k] for k in keys}) for i, a in enumerate(atoms))
        check(digest(batch/"protein_atom_map.csv") == pins["protein_atom_map.csv"], c)
        selections = load(batch/"selections.json")["selections"]
        check(selections["all_protein"] == list(range(n)), c)
        check(len(selections["C4b_MG15_CA"]) == 544 and len(selections["C4b_scaffold_CA"]) == 1564, c)
        yield entry(src, batch/"selections.json", "07_protein_references", f"protein/{c}/selections.json",
                    c, "accepted preprocessing", sha=pins["selections.json"])
        for i in range(1, 4):
            rep = f"{c}_R{i}"
            for label in ("common_reference", "first_production", "last_production"):
                name = f"{rep}/{label}.pdb"
                if label == "common_reference":
                    check(pins[name] == pins[c+"_R1/common_reference.pdb"], name)
                    if i != 1:
                        continue
                rows = [x for x in (batch/name).read_text().splitlines() if x.startswith(("ATOM  ", "HETATM"))]
                check(len(rows) == n and all(
                    (line[12:16].strip(), line[21], int(line[22:26]), line[17:20].strip()) ==
                    (a["atom"], a["biological_chain"], int(a["biological_residue"]), a["resname"])
                    for a, line in zip(atoms, rows)), name)
                member = c+"/common_reference.pdb" if label == "common_reference" else name
                yield entry(src, batch/name, "07_protein_references", "protein/"+member,
                            member.split("/")[0], "accepted preprocessing", sha=pins[name])
    generated["protein/system_geometry.csv"] = table(system_summary(src, c) for c in ("C01", "C02"))
    for member, payload in generated.items():
        yield entry(src, None, "07_protein_references", member, member.split("/")[1] if "/C0" in member else "",
                    "derived from accepted identity or PBC audit", size=len(payload))
    mapped = src/"reports/input_reviews/thread_review_2026-10-13"
    context = src/"reports/docking/restraint_docking_strategy_2026-10-18"
    for code in ("2WII", "5FO8", "5FO9", "5O32"):
        for p in (src/"restraints_evidence"/(code+".pdb"), mapped/(code+"_C3b_C4b_mapping.csv"),
                  mapped/(code+"_matrix.txt")):
            yield entry(src, p, "01_reference_context", "context/"+p.name, code, "reference or alignment")
    for code, ext in (("9QJ5", ".cif"), ("9QK2", ".pdb")):
        for p in (context/"sources"/(code+ext), context/(code+"_aligned.npz")):
            yield entry(src, p, "01_reference_context", "context/"+p.name, code, "reference or alignment")
    yield entry(src, src/"tmp/CSMD1_docking_figure_update/molecular.json",
                "01_reference_context", "context/molecular.json", "Fig1", "domain ranges, colours and centres")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    src = args.source.resolve()
    guard(ROOT, src)
    generated = {}
    groups = defaultdict(list)
    records = list(select(src, generated))
    dry_report(records, "companions")
    if args.build:
        for row in records:
            groups[row["archive"]].append(row)
        for group in groups.values():
            pack(src, group, generated)
