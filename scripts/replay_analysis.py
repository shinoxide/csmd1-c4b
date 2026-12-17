"""Rebuild QC, domain, energy and residue summaries from the four extracted analysis archives."""
import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path
import statistics as st

import numpy as np

from replay import check, read
from verify_trajectories import REPLICAS


def physical(folder):
    fields = ("Temperature", "Pressure", "Density", "Potential")
    values = np.loadtxt(folder/"production_energy.csv", skiprows=1, delimiter=",", usecols=(0, 2, 4, 5, 7, 3))
    check(values.shape == (200001, 6) and np.array_equal(values[:, 0], np.arange(2375, 202376))
          and not values[:, 1].any(), "Energy clock or restraints "+folder.name)
    ref = {r["metric"]: float(r["sample_mean"]) for r in read(folder/"physical_windows.csv")
           if r["window"] == "full_production"}
    out = {}
    for col, key in enumerate(fields, 2):
        check(abs(values[:, col].mean()-ref[key]) < 1e-6, key)
        for label, half in (("first", values[:100001]), ("second", values[100000:])):
            x = half[:, col]
            out[key+"_"+label] = [float(x.mean()), *np.percentile(x, [5, 95]).tolist()]
    out["potential_difference"] = out["Potential_second"][0]-out["Potential_first"][0]
    return out


def domains(folder, matched):
    rep = folder.name
    scr = ["SCR"+str(i) for i in (range(17, 22) if rep.startswith("C01") else range(23, 27))]
    frame_counts = np.empty((20000, len(scr)), dtype=int)
    flags = np.zeros((2, len(scr)), dtype=int)
    fields = ["contact_pairs_4A", "contact_pairs_4p5A", "contact_pairs_5A", "HB_NO_residue_pairs",
              "salt_bridge_residue_pairs", "CSMD1_relative_MG15_BB_RMSD_first_nm",
              "CSMD1_relative_scaffold_BB_RMSD_first_nm", "contact_retention_first_4p5A",
              "C4b_self_BB_RMSD_first_nm", "CSMD1_self_BB_RMSD_first_nm", "new_contact_pairs_vs_first_4p5A"]
    fields += [s+suffix for s in scr for suffix in ("_CA_self_RMSD_first_nm", "_CA_MG15_centroid_displacement_nm")]
    values = np.zeros((20000, len(fields)))
    motion = read(folder/"motion_interface_timeseries.csv")
    per_scr = read(folder/"domain_timeseries.csv")
    flagged = [0, 0, 0]
    for i, (m, d) in enumerate(zip(motion, per_scr, strict=True)):
        check(int(m["frame"]) == i == int(d["frame"]) and abs(float(d["production_ns"])-(.005+.01*i)) < 1e-8
              and float(m["saved_time_ps"]) == 2380+10*i, rep)
        check(i < 20000 and abs(float(m["production_time_ns"])-float(d["production_ns"])) < 1e-8, rep)
        values[i] = [float(m[k]) for k in fields]
        counts = [int(d[s+"_pairs_4p5A"]) for s in scr]
        image = [int(d[s+"_image_flagged_pairs_4p5A"]) for s in scr]
        cap = int(m["cap_contact_residue_pairs"])
        check(sum(counts) == int(m["contact_pairs_4p5A"])
              and sum(image) == int(m["periodic_image_interpartner_residue_pairs_4p5A"]), rep)
        flagged[0] += sum(image) > 0
        flagged[1] += cap > 0
        frame_counts[i] = counts
        flags[i//10000] += image
        if i % 25 == 0:
            r = matched[rep, i]
            check((sum(counts), sum(image), cap) == tuple(int(r[k]) for k in ("pairs_4p5A", "image_pairs", "cap_pairs"))
                  and abs(float(m["production_time_ns"])-float(r["time_ns"])) < 1e-8, "Endpoint join "+rep)
    check(i == 19999 and np.isfinite(values).all(), rep)
    sasa = list(read(folder/"buried_surface_timeseries.csv"))
    flagged[2] = sum(int(r["periodic_self_image_heavy_pairs_within_0p5_nm"]) > 0 for r in sasa)
    check([int(r["frame"]) for r in sasa] == list(range(0, 20000, 10)), "SASA sampling "+rep)
    windows = (frame_counts[:10000], frame_counts[10000:], frame_counts)
    shares = [dict(zip(scr, (100*w.sum(axis=0)/w.sum()).tolist())) for w in windows]
    result = dict(means=dict(zip(fields, values.mean(axis=0).tolist())), SCR=scr, share_percent=shares,
                  image_observations=flags.tolist(), flag_counts=flagged)
    if rep.startswith("C01"):
        result["table_S11"] = scr17_summary(rep, frame_counts, shares)
    return result


def scr17_summary(rep, counts, shares):
    # SCR17 is column zero. Compare with the largest of SCR18–21 on the same frame.
    lead = counts[:, 0] - counts[:, 1:].max(axis=1)
    n = len(lead)
    wins, ties = int((lead > 0).sum()), int((lead == 0).sum())
    return dict(replica=rep, first_100_percent=round(shares[0]["SCR17"], 1),
                second_100_percent=round(shares[1]["SCR17"], 1),
                full_200_percent=round(shares[2]["SCR17"], 1),
                dominant_frames=wins, dominant_percent=round(100*wins/n, 1),
                tied_maxima=ties, total_frames=n)


def residues(data, c):
    c01 = c == "C01"
    bins = defaultdict(dict)
    file = "residue_summary.csv" if c01 else "residue_means.csv"
    for r in read(data/c/file):
        if r["window"] != "full200":
            continue
        rep = r["replicate" if c01 else "replica"]
        if rep not in REPLICAS:
            continue
        label = r["chain"]+" "+r["resname"]+r["biological_residue"]
        bins[label][rep] = float(r["mean_total_kcal_mol" if c01 else "mean_total"])
    check(len(bins) == (1913 if c01 else 1853) and all(len(v) == 3 for v in bins.values()), c)
    top = {}
    for partner, expected in zip(("C4b", "CSMD1"), (("A PHE517", -1.74), ("X PHE2627", -2.08)) if c01 else
                                 (("A PHE532", -3.07), ("X PRO3065", -2.41))):
        ranked = sorted((st.fmean(v.values()), key, v) for key, v in bins.items()
                        if key.startswith("X ") == (partner == "CSMD1"))
        check((ranked[0][1], round(ranked[0][0], 2)) == expected, ranked[0])
        top[partner] = ranked[:5]
    return top


def main(data):
    compact = {(r["replica"], int(r["production_index"])): r for r in read(data/"endpoints.csv")}
    check(len(compact) == 4800, "endpoint count")
    report = {}
    for j, rep in enumerate(REPLICAS):
        c = rep[:3]
        info = json.loads((data/"verification"/rep/"active_tpr_decoded.json").read_bytes())["values"]
        check([info[k] for k in ("nsteps", "dt", "init-step", "nstenergy", "nstxout-compressed")]
              == [100000000, .002, 1187500, 500, 5000], "Final TPR "+rep)
        stats = domains(data/"motion"/rep, compact)
        expected = [[692,176,1], [0,0,3], [174,199,51], [2918,2905,11], [5704,4682,9], [0,0,1]]
        check(stats["flag_counts"] == expected[j], (rep, stats["flag_counts"]))
        qc = physical(data/"qc"/rep)
        rows = [r for r in read(data/c/"endpoint_frames.csv") if r.get("replica", r.get("replicate")) == rep]
        keys = (["TOTAL","LJ","Coulomb","polar_PB","electrostatic_plus_PB","nonpolar","internal"]
                if c == "C01" else ["total","vdw_14","coulomb_14","polar_PB","coulomb_plus_PB","nonpolar","bonded"])
        scores = [float(r[keys[0]]) for r in rows]
        check([int(r["production_index"]) for r in rows] == list(range(0, 20000, 25)), rep)
        check(sum(r.get("reused", r.get("reuse_checkpoint")) == "True" for r in rows)
              == (400 if c == "C01" else 20), rep)
        for i, r in enumerate(rows):
            x = compact[rep, 25*i]
            check(abs(scores[i]-float(x["kcal_mol"])) < 1e-9 and
                  abs(float(r["production_time_ns"])-float(x["time_ns"])) < 1e-9, rep)
        r = st.correlation(scores, [int(compact[rep, i]["pairs_4p5A"]) for i in range(0, 20000, 25)])
        report[rep] = dict(qc=qc, motion=stats, correlation=r, halves=[st.fmean(scores[:400]), st.fmean(scores[400:])],
                           components={k: st.fmean(float(row[k]) for row in rows) for k in keys})
        print(rep, "200001 energy readings, 20000 domain observations, 800 matched scores, r", round(r, 5))
    for c in ("C01", "C02"):
        report[c] = residues(data, c)
        print(c, "leading allocations", *(v[0][1] for v in report[c].values()))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("--json", type=Path, help="New output file for per-replica figure summaries")
    parser.add_argument("--s11", type=Path, help="Write Table S11 including tie counts and denominators")
    args = parser.parse_args()
    result = main(args.data)
    table = [result[rep]["motion"]["table_S11"] for rep in REPLICAS if rep.startswith("C01")]
    for row in table:
        print("Table S11", *row.values())
    if args.s11:
        with args.s11.open("x", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=table[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
    if args.json:
        with args.json.open("x", encoding="utf-8") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
