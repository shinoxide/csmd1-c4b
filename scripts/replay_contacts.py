"""Rebuild 4.5 Å contact occupancy from archived event tables, including both image screens."""
import argparse
import csv
import gzip
import statistics as st
from collections import Counter, defaultdict
from pathlib import Path
from replay import check, read


def events(path, names, image=False):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        data = csv.reader(f)
        next(data)
        for r in data:
            if not image and float(r[2]) != 0.45:
                continue
            i = int(r[0])
            check(0 <= i < 20000 and float(r[1]) == 2380+10*i, "event clock")
            yield i, names[r[-2], r[-1]]


def replica(d):
    names = {}
    expected = Counter()
    for r in read(d/"contact_occupancy_4p5A.csv"):
        pair = int(r["C4b_residue"]), int(r["CSMD1_residue"])
        names[r["C4b_residue_index_0based"], r["CSMD1_residue_index_0based"]] = pair
        expected[pair] = int(r["contact_frames"])
    forbidden = defaultdict(set)
    for i, pair in events(d/"image_contact_events.csv.gz", names, True):
        forbidden[i].add(pair)
    masks = set(forbidden)
    raw, first, second, screened, retained = (Counter() for _ in range(5))
    rmsd, counts, direct = [], [], []
    for i, r in enumerate(read(d/"motion_interface_timeseries.csv")):
        check(int(r["frame"]) == i and float(r["saved_time_ps"]) == 2380+10*i, d)
        check(int(r["periodic_image_interpartner_residue_pairs_4p5A"]) == len(forbidden.get(i, ())), d)
        if int(r["cap_contact_residue_pairs"]) > 0:
            masks.add(i)
        rmsd.append(float(r["CSMD1_relative_MG15_BB_RMSD_first_nm"]))
        counts.append(int(r["contact_pairs_4p5A"]))
        direct.append(counts[-1]-len(forbidden.get(i, ())))
    check(len(counts) == 20000 and min(direct) > 0, d)
    n = [0]*20000
    for i, pair in events(d/"contact_events.csv.gz", names):
        n[i] += 1
        raw[pair] += 1
        (first if i < 10000 else second)[pair] += 1
        if pair not in forbidden.get(i, ()):
            screened[pair] += 1
        if i not in masks:
            retained[pair] += 1
    check(n == counts and raw == expected, d)
    targets = {"C01_R1": (10000, 9300), "C01_R2": (10000, 10000), "C01_R3": (10000, 9627),
               "C02_R1": (10000, 7080), "C02_R2": (9715, 4296), "C02_R3": (10000, 10000)}
    check(tuple(10000-sum(i//10000 == half for i in masks) for half in (0, 1)) == targets[d.name],
          f"Retained frame counts differ for {d.name}")
    check(sum(raw.values())-sum(screened.values()) == sum(map(len, forbidden.values())),
          "An image event did not map to a contact")
    sasa = list(read(d/"buried_surface_timeseries.csv"))
    check([int(r["frame"]) for r in sasa] == list(range(0, 20000, 10)), d)
    print(d.name, "RMSD (nm), contacts before/after, SASA loss (nm²), image frames, frames retained",
          *(round(v, 5) for v in [st.fmean(rmsd), st.fmean(counts), st.fmean(direct),
          st.fmean(float(r["total_loss_nm2"]) for r in sasa)]), len(forbidden), 20000-len(masks))
    return [(raw, 20000), (first, 10000), (second, 10000), (screened, 20000), (retained, 20000-len(masks))]


def analyse(d, candidate, writer=None):
    result = [replica(d/f"{candidate}_R{i}") for i in range(1, 4)]
    counts = []
    for label, window in zip(("full", "first", "second", "pair", "frame"), zip(*result)):
        hits = [set.intersection(*[{pair for pair, v in values.items() if v*denom >= total}
                                 for values, total in window]) for denom in (4, 2)]
        print(candidate, label, [len(x) for x in hits], "at 25% and 50%")
        counts.append(hits)
        if writer:
            for pair in sorted(set().union(*(set(group) for group, _ in window))):
                for i, (group, total) in enumerate(window, 1):
                    writer.writerow([candidate, label, *pair, i, group[pair], total, group[pair]/total,
                                     pair in hits[0], pair in hits[1]])
    check(counts[0] == counts[3], "pair removal changed recurrence")
    expected = ([[2, 0], [2, 1], [0, 0], [2, 0], [2, 0]] if candidate == "C01"
                else [[20, 4], [22, 10], [10, 4], [20, 4], [18, 5]])
    check([[len(x) for x in group] for group in counts] == expected, candidate)
    if candidate == "C02":
        check(counts[4][1]-counts[0][1] == {(86, 3049)}, "additional recurrent pair")
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path, help="Motion directory extracted from archive 08")
    parser.add_argument("--csv", type=Path, help="Write a new per-pair and per-window occupancy file")
    args = parser.parse_args()
    if args.csv:
        with args.csv.open("x", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["pose","window","C4b","CSMD1","replica","contact_frames","denominator",
                        "occupancy","recurrent_25","recurrent_50"])
            for name in ("C01", "C02"):
                analyse(args.motion, name, w)
    else:
        for name in ("C01", "C02"):
            analyse(args.motion, name)
