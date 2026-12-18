"""Replay the docking screens, recurrence, boundary control and C3/C2 overlays from archive 06."""
import argparse
import json
from collections import defaultdict
from pathlib import Path
import statistics as st
from replay import check, read


def global_checks(data):
    for engine, reference in [("haddock", [600, 413, 255, 111, 69, 58]),
                              ("cluspro", [632, 281, 92, 26, 7, 6])]:
        pool = [r for r in read(data/"agreement"/(engine+"_screen.csv")) if int(r.get("rank", 0)) <= 100]
        counts = []
        for gate in range(6):
            pool = [r for r in pool if r["gates"].split(";")[gate] == "True"
                    and (gate != 1 or float(r.get("cap_fraction", 0)) == 0)]
            counts.append(len(pool))
        check(counts == reference, (engine, counts))
        print(engine, "successive screening counts", counts)
    matches = list(read(data/"agreement/qualifying_pairs.csv"))
    for r in matches:
        check(int(r["shared"]) >= 10 and float(r["jaccard"]) >= .20 and
              (float(r["local"]) <= 6 or float(r["whole"]) <= 10), r["cp_model"])
    check(len(matches) == 110 and len({(r["cp_run"], r["cp_model"]) for r in matches}) == 64, "agreement")
    check(sum(float(r["local"]) <= 6 for r in matches) == 105, "local matches")
    check(not any(r["cp_pass"] == r["had_pass"] == "True" for r in matches), "joint clearance")
    summaries = list(read(data/"agreement/run_pair_summary.csv"))
    for same, target in [(True, (616152, 20, 32, 36, 30, 29)), (False, (2052510, 27, 105, 110, 64, 52))]:
        rows = [r for r in matches if not same or r["cp_run"] == r["had_run"]]
        actual = (sum(int(r["comparisons"]) for r in summaries if not same or r["cp_run"] == r["had_run"]),
                  sum(float(r["whole"]) <= 10 for r in rows), sum(float(r["local"]) <= 6 for r in rows),
                  len(rows), *(len({(r[k+"_run"], r[k+"_model"]) for r in rows}) for k in ("cp", "had")))
        check(actual == target, actual)
    check(not any(r["cp_binary"] == r["had_binary"] == "True" for r in matches), "joint binary screen")
    boundary = list(read(data/"boundary/model_metrics.csv"))
    scr17 = [json.loads(r["domains"]).get("SCR17", 0) for r in boundary]
    check((len(boundary), sum(x > 0 for x in scr17), sum(scr17),
           sum(int(r["native_pairs"]) for r in boundary)) == (197, 102, 2094, 6327), "boundary")
    print("Cross-engine union 110 pairs across 64 centres. SCR17 contacts in 102/197 boundary poses.")


def matrix_support(folder, jobs):
    import numpy as np
    support = defaultdict(set)
    for path in folder.glob("E*_vs_*.npz"):
        left, right = path.stem.split("_vs_")
        with np.load(path, allow_pickle=False) as matrix:
            mask = (matrix["shared"] >= 10) & (matrix["jaccard"] >= .2) & (matrix["local"] <= 6)
            for group, other, hit in [(left, right, mask.any(axis=1)), (right, left, mask.any(axis=0))]:
                for row, match in zip(jobs[group]["models"], hit, strict=True):
                    if match:
                        support[row["key"]].add(int(other.split("_s")[-1]))
    return support


def selection(jobs, metrics, example):
    """Figure S3b and the screened three-seed panel in Tables S1b,c."""
    models = {r["key"]: r for r in metrics}
    run = "E2_D4_s200917"
    alt, chosen = "emref_185.pdb", "emref_393.pdb"
    details = jobs[run]["details"]
    other, c02 = ([p for p in details[name]["pairs"] if not p["cap"]] for name in (alt, chosen))
    end = min(p["distance"] for p in other if p["l"] == 3210)
    check(int(models[run+"/"+alt]["rank"]) == 1 and len(other) == 58
          and sum(p["domain"] == "SCR26" for p in other) == 55 and round(end, 2) == 3.40, "S3b")
    check(len(c02) == 61 and {p["domain"] for p in c02} == {"SCR24", "SCR25"}, "C02 repeats")
    panel, = [r for r in json.loads((example/"seed_panels.json").read_text(encoding="utf-8")) if r["id"]=="C02"]
    members = set(panel["panel"])
    check(panel["key"] == run+"/"+chosen and panel["key"] in members and len(members) == 3
          and {models[k]["job"] for k in members} == {"E2_D4_s"+s for s in ("100917","200917","300917")}
          and all(models[k]["all_diagnostic_clear"] == "True" for k in members), "C02 screen")
    edges = set()
    for row in panel["panel_metrics"]:
        a, b = row["a"], row["b"]
        check(a != b and {a,b} <= members and row["shared"] >= 10 and row["jaccard"] >= .2
              and row["local"] <= 6, "C02 mutual match")
        edges.add(frozenset((a,b)))
    check(len(edges) == 3, "Incomplete C02 panel")
    print(f"S3b rank 1, SCR26 55/58, residue 3210 {end:.2f} A. C02 SCR24/25 61/61, three mutual matches.")


def regional(data, example, matrices):
    folder = data/"regional"
    reference = list(read(example/"C4b_footprints.csv"))
    footprints = [{int(r["C4b_precursor_number"]) for r in reference if r[key] == "1"}
                  for key in ("C3_9QK2", "C2_resolved_9QJ5")]
    for marker, expected_set in zip(("9QK2_C3", "9QJ5_C2"), footprints):
        pairs = read(data/"restraints"/(marker+"_contact_pairs.csv"))
        check({int(r["C4b"]) for r in pairs} == expected_set, marker)
    metrics = list(read(folder/"model_metrics.csv"))
    jobs = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in folder.glob("E?_D?_s??????.json")}
    check(len(jobs) == 11 and len(metrics) == 4346, "campaign")
    selection(jobs, metrics, example)
    if matrices:
        hits = matrix_support(folder, jobs)
        for r in metrics:
            check(hits[r["key"]] == set(json.loads(r["matching_other_seeds"])), r["key"])
        print("Cross-seed matrices agree with all 4,346 membership records.")
    expected = {"E1_D6": (774,433,37,0,162), "E1_D4": (1177,354,39,0,33),
                "E2_D6": (1196,1076,365,359,363), "E2_D4": (1199,1103,263,260,260)}
    for arm, target in expected.items():
        rows = [r for r in metrics if r["arm"] == arm]
        seeds = {int(r["seed"]) for r in rows}
        recurrent = [r for r in rows if set(json.loads(r["matching_other_seeds"])) == seeds-{int(r["seed"])}]
        full = [r for r in recurrent if r["all_diagnostic_clear"] == "True"]
        binary = [r for r in recurrent if r["binary_diagnostic_clear"] == "True"]
        stats = (len(rows), len(recurrent), sum(r["all_diagnostic_clear"] == "True" for r in rows),
                 len(full), len(binary))
        check(stats == target, (arm, stats))
        print(arm, "models, recurrent, full, recurrent/full, recurrent/binary", stats)
        if arm.startswith("E1"):
            check(all(int(r["FI_pairs"]) > 0 and float(r["FI_min"]) < 2 for r in binary), arm)
            continue
        sets = []
        for r in full:
            pairs = [p for p in jobs[r["job"]]["details"][r["model"]]["pairs"] if not p["cap"]]
            check(len(pairs) == int(r["native_pairs"]), r["key"])
            sets.append({p["r"] for p in pairs})
        overlap = [len(x & footprints[0]) for x in sets]
        phe = sum(517 in x for x in sets)
        check(phe == (350 if arm == "E2_D6" else 259), arm)
        check(min(overlap) > 0 and st.median(overlap) == 3 and not any(x & footprints[1] for x in sets), arm)
        check((min(overlap), max(overlap), sum(532 in x for x in sets)) ==
              ((2, 9, 359) if arm == "E2_D6" else (1, 15, 258)), "Table S1d")
        print(arm, "Phe517", phe, "C3 median", st.median(overlap), "resolved C2 overlap 0")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Extraction directory of 06_docking_analysis.zip")
    parser.add_argument("--examples", type=Path, default=Path(__file__).resolve().parents[1]/"examples")
    parser.add_argument("--matrices", action="store_true", help="Recompute support with NumPy")
    opts = parser.parse_args()
    global_checks(opts.data)
    regional(opts.data, opts.examples, opts.matrices)
