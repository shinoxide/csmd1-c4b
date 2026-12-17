"""Offline tests for the compact data, configuration and archive safeguards."""
from collections import Counter
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import statistics
import struct
import sys
import tempfile
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"scripts"), str(ROOT/"maintenance")]
import replay
from common import screen
import verify_record as record
import verify_trajectories as xtc


class Examples(unittest.TestCase):
    def test_outputs(self):
        with redirect_stdout(io.StringIO()):
            means = replay.main(ROOT/"examples")
        for pose, ref in [("C01", (-19.56, 7.48)), ("C02", (-22.44, 8.70))]:
            self.assertEqual(tuple(round(f(means[pose]), 2) for f in (statistics.mean, statistics.stdev)), ref)
        fi = list(replay.read(ROOT/"examples/FI_screen.csv"))
        self.assertEqual([int(x["CSMD1_FI_heavy_atom_pairs_below_2A"]) for x in fi], [0, 0, 286])
        self.assertEqual(fi[-1]["run"], "E1_D4_s100917")

    def test_bad_clock(self):
        rows = list(replay.read(ROOT/"examples/endpoints.csv"))
        rows[0]["time_ns"] = "0"
        with self.assertRaises(ValueError):
            replay.endpoints(rows, {})

    def test_sources(self):
        rows = list(replay.read(ROOT/"manifests/source_files.csv"))
        counts = Counter(r["role"] for r in rows)
        self.assertEqual(counts, {"historical implementation":117, "executed GROMACS input":36,
            "docking config":19, "minimisation template":2, "sander input":6,
            "motion methods":2, "figure selections":3})
        self.assertEqual(len({r["file"] for r in rows}), 185)
        self.assertEqual(Counter(r["location"] for r in rows), {"repository": 65, record.HISTORY: 120})
        for r in rows:
            self.assertRegex(r["source_sha256"], r"^[0-9a-f]{64}$")
            self.assertRegex(r["distributed_sha256"], r"^[0-9a-f]{64}$")
            self.assertTrue(record.safe(r["source"]) and record.safe(r["file"]))
            if r["location"] == record.HISTORY:
                self.assertTrue(r["file"].startswith("workflows/reference/"))
                continue
            p = ROOT/r["file"]
            b = p.read_bytes()
            self.assertEqual(hashlib.sha256(b).hexdigest(), r["distributed_sha256"], r["file"])
            if p.suffix == ".json":
                json.loads(b)
        for folder in ("scripts", "maintenance", "tests"):
            for p in (ROOT/folder).glob("*.py"):
                compile(p.read_bytes(), p.name, "exec")

    def test_mdp(self):
        seeds = [104729, 130363, 155921, 196613, 224737, 262147]
        for rep, seed in zip(xtc.REPLICAS, seeds):
            for stage, ps in zip(("nvt","npt_strong","npt_mid","npt_low","npt_free","production"),
                                 (125,250,500,500,1000,25000)):
                text = (ROOT/"configs/md"/rep/(stage+".mdp")).read_text(encoding="utf-8")
                cfg = dict(tuple(x.strip() for x in line.split("=",1))
                           for line in text.splitlines() if "=" in line and not line.startswith(";"))
                self.assertEqual(float(cfg["dt"])*int(cfg["nsteps"]), ps)
                self.assertEqual([cfg[k] for k in ("integrator", "cutoff-scheme", "nstlist", "rlist",
                    "coulombtype", "lincs-order", "lincs-iter", "tau-t")],
                    ["md", "Verlet", "20", "1.2", "PME", "4", "1", "1.0 1.0"])
                if stage != "nvt":
                    self.assertEqual((cfg["pcoupl"], float(cfg["tau-p"]), float(cfg["compressibility"])),
                                     ("C-rescale", 5.0, 4.5e-5))
                if stage == "nvt":
                    self.assertEqual(int(cfg["gen-seed"]), seed)
                if stage == "production":
                    self.assertEqual(int(cfg["init-step"]), 1187500)
                    self.assertIn("POSRES_FC_BB=0", cfg["define"])
                    self.assertIn("POSRES_FC_SC=0", cfg["define"])

    def test_docking(self):
        inputs = {p.stem.split("_")[0]: p for p in (ROOT/"configs/docking/global/configs").glob("*.cfg")}
        for i, af in enumerate((10,11,11,12,9,12), 1):
            file = inputs[f"D{i}"]
            cfg = tomllib.loads(file.read_text(encoding="utf-8"))
            self.assertIn(f"F{af}_B", cfg["molecules"][1])
            self.assertEqual(cfg["rigidbody"]["sampling"], 50000)
            self.assertEqual(cfg["seletop"]["select"], 1000)
        for p in (ROOT/"configs/docking").rglob("*.cfg"):
            cfg = tomllib.loads(p.read_text(encoding="utf-8"))
            if "regional" in p.parts:
                self.assertEqual(cfg["rigidbody"]["iniseed"], int(p.stem.split("_")[2][1:]))
                self.assertEqual(cfg["seletop"]["select"], 400)
                self.assertFalse(cfg["flexref"]["contactairs"])
                self.assertFalse(cfg["emref"]["contactairs"])
            if "boundary" in p.parts:
                self.assertEqual(cfg["rigidbody"]["sampling"], 2000)
                self.assertEqual(cfg["seletop"]["select"], 200)

    def test_indexes(self):
        archives = {r["archive"] for r in replay.read(ROOT/"manifests/archive_checksums.csv")}
        self.assertEqual(len(archives), 36)
        self.assertIn(record.HISTORY, archives)
        self.assertFalse(any(a.startswith("05") for a in archives))
        self.assertEqual(len(list(replay.read(ROOT/"manifests/asset_checksums.csv"))), 20)
        rows = list(replay.read(ROOT/"manifests/figure_table_index.csv"))
        self.assertEqual(len({r["output"] for r in rows}), 47)
        index = {r["output"]: r for r in rows}
        assets = list(replay.read(ROOT/"manifests/asset_checksums.csv"))
        self.assertEqual(len({a["filename"] for a in assets}), 20)
        for a in assets:
            if a["figure"].startswith("S"):
                self.assertIn("figures/"+a["filename"], index["Figure "+a["figure"]]["members_or_pattern"])
                self.assertEqual(a["source_sha256"], a["embedded_png_sha256"])
        for num in range(6, 14):
            self.assertIn(f"Figure S{num}", index)
        self.assertIn("S13/5O32_alignment.txt", index["Figure S13"]["members_or_pattern"])
        self.assertIn("domain_timeseries.csv", index["Table S11"]["members_or_pattern"])
        self.assertNotIn("block", str(index["Table S11"]).lower())
        for r in rows:
            self.assertTrue(set(r["archives"].split("|")) <= archives, r["output"])

    def test_archive_privacy(self):
        key = b"SLURM_" + b"JOB_ID"
        name = "workflows/reference/example.py"
        screen(b'job = os.environ["' + key + b'"]', name)
        for file, data in [(name, key+b"=12345"), ("job.txt", key)]:
            with self.assertRaises(ValueError):
                screen(data, file)

    def test_path_rules(self):
        for s in ("..", "/outside", "a/../b", "x\\y", "a//b", "C:/dir", "part/.", "x."):
            self.assertFalse(record.safe(s))
        self.assertTrue(record.safe("regional/E2_D6_s100917/emref_295.pdb"))


class Trajectories(unittest.TestCase):
    def test_inventory(self):
        rows = xtc.inventory()
        self.assertEqual(sum(int(r["bytes"]) for r in rows), 17497591500)
        self.assertEqual(len({r["sha256"] for r in rows}), 6)
        self.assertEqual(len({xtc.filename(r) for r in rows}), 6)

    def test_missing_and_corrupt(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as d:
            with redirect_stdout(io.StringIO()):
                self.assertEqual(xtc.verify(Path(d)), list(xtc.REPLICAS))
            p = Path(d)/"test.xtc"
            p.write_bytes(b"bad")
            r = xtc.inventory()[0]
            self.assertEqual(xtc.state(p, r), "wrong byte count")
            self.assertEqual(xtc.state(p, dict(r, bytes=3)), "wrong SHA-256")

    def test_header_parser(self):
        # Test XDR framing only with a deliberately non-coordinate payload.
        with tempfile.TemporaryDirectory(dir=ROOT) as d:
            p = Path(d)/"header.xtc"
            row = dict(xtc.inventory()[0], frames=1)
            header = struct.pack(">iiif9fif8i", 1995, 29284, 1190000, 2380.,
                                 1,0,0,0,1,0,0,0,1,29284,10000,0,0,0,0,0,0,9,3)
            p.write_bytes(header+b"abc\0")
            xtc.frame_headers(p, row)
            p.write_bytes(header+b"abc")
            with self.assertRaises(ValueError):
                xtc.frame_headers(p, row)


if __name__ == "__main__":
    unittest.main()
