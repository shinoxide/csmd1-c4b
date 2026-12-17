"""Check the author-side sources without running the historical research software."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from common import ROOT, STAGE, check, digest, guard, items, load, table
from data import alignment, generate

BATCHES = {
    "C01": {"verification": ("01", "2026-11-20", 640), "physical_qc": ("01", "2026-11-21", 107),
            "structural_preprocessing": ("01", "2026-11-21", 287), "motion_interface": ("01", "2026-11-21", 526)},
    "C02": {"verification": ("01", "2026-11-22", 685), "physical_qc": ("01", "2026-11-23", 107),
            "structural_preprocessing": ("01", "2026-11-23", 287), "motion_interface": ("02", "2026-12-04", 528)}
}


def evidence(src):
    for c, stages in BATCHES.items():
        for stage, (version, date, count) in stages.items():
            prefix = c+"_200ns_"+stage+"_"
            receipt = src/"reports/md_preparation"/(prefix+version+"_review_"+date)/"downloaded_files_sha256.json"
            pins = load(receipt)
            check(len(pins) == count, receipt.name)
            folder = src/"MD_analysis_results"/(prefix+date+"_"+version)
            for name, sha in pins.items():
                yield "accepted MD downloads", (folder/name).relative_to(src).as_posix(), sha
    for r in items(ROOT/"manifests/source_files.csv"):
        yield "reference sources", r["source"], r["source_sha256"]
    for r in items(STAGE/"private/models.csv"):
        yield "original models", r["source"], r["sha256"]
    for r in items(STAGE/"record/file_manifest.csv"):
        # Historical originals are checked against the source ledger above.
        if not r["archive"].startswith(("02_", "03_", "04_", "11_")) and not r["source"].startswith("generated/"):
            yield "other archived sources", r["source"], r["sha256"]
    for r in items(STAGE/"private/held.csv"):
        yield "held topology sources", r["source"], r["sha256"]


def assets(src):
    actual = []
    for name in ("full_manuscript_CRC_Introduction_v3_2026-12-17",
                 "Supplementary_Information_revised_2026-12-17"):
        with ZipFile(src/"manuscript"/("CSMD1_C4b_"+name+".docx")) as z:
            rel = {r.attrib["Id"]: r.attrib["Target"] for r in
                   ElementTree.fromstring(z.read("word/_rels/document.xml.rels"))}
            doc = ElementTree.fromstring(z.read("word/document.xml"))
            for image in doc.findall(".//{*}blip"):
                target = rel[next(v for k, v in image.attrib.items() if k.endswith("}embed"))]
                actual.append(("word/"+target, hashlib.sha256(z.read("word/"+target)).hexdigest()))
    figures = list(items(ROOT/"manifests/asset_checksums.csv"))
    check(len(actual) == len(figures) == 20, "Check revised figure count")
    for (member, sha), row in zip(actual, figures):
        check(row["embedded_member"] == member, member)
        check(sha == row["embedded_png_sha256"] and digest(src/row["source_asset"]) == row["source_sha256"],
              row["figure"])
    return len(actual)


def audit(src):
    guard(ROOT, src)

    def verify(job):
        role, name, sha = job
        p = src/name
        check(p.resolve().is_relative_to(src) and p.is_file(), name)
        check(digest(p) == sha, name)
        return dict(role=role, source=name, bytes=p.stat().st_size, sha256=sha)

    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(verify, evidence(src)))
    counts = Counter(r["role"] for r in records)
    check(counts["accepted MD downloads"] == 3167 and counts["original models"] == 11025, counts)
    check(len({r["sha256"] for r in records if r["role"] == "original models"}) == 11025, "model uniqueness")
    counts["embedded assets"] = assets(src)
    with ZipFile(STAGE/"record/10_views.zip") as z:
        for name, payload in alignment(src).items():
            check(z.read(name) == payload, name)
    generated = generate(src)
    with ZipFile(STAGE/"record/10_source_data.zip") as z:
        check(set(generated) == set(z.namelist()), "source-data membership")
        for name, payload in generated.items():
            base = "manifests" if name in ("trajectories.csv", "coordinate_scope.csv") else "examples"
            check(payload == z.read(name) == (ROOT/base/name).read_bytes(), name)
    counts["regenerated tables and panels"] = len(generated)
    (STAGE/"private/source_audit.csv").write_bytes(table(records))
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    audit(p.parse_args().source.resolve())
