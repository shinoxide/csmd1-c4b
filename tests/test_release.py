"""Opt-in data tests. Set CSMD_RECORD to the full record folder."""
import csv
import hashlib
import json
import io
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
import replay
from verify_trajectories import REPLICAS
from verify_record import HISTORY


@unittest.skipUnless(os.environ.get("CSMD_RECORD"), "set CSMD_RECORD for release tests")
class Release(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = Path(os.environ["CSMD_RECORD"]).resolve()
        # All temporary output remains in the ignored directory.
        stage = ROOT/".zenodo-staging"
        stage.mkdir(exist_ok=True)
        cls.temp = TemporaryDirectory(dir=stage, prefix="release test ")
        cls.addClassCleanup(cls.temp.cleanup)
        cls.work = Path(cls.temp.name)

    def run_script(self, name, *args):
        p = subprocess.run([sys.executable, "-B", ROOT/"scripts"/(name+".py"), *args], cwd=self.work,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                           env=dict(os.environ, PYTHONUTF8="1", PYTHONPATH=""))
        self.assertEqual(p.returncode, 0, p.stdout)
        return p.stdout

    def test_independent_replay(self):
        output = self.work/"extracted record"
        self.run_script("verify_record", self.record, "--deep", "--extract", output)
        for p in (ROOT/"examples").iterdir():
            if p.is_file():
                self.assertEqual(p.read_bytes(), (output/p.name).read_bytes())
        self.run_script("replay", "--data", output)
        geometry = self.work/"S13"
        self.run_script("replay_poses", self.record, "--data", output, "--s13", geometry)
        s13 = json.loads((geometry/"S13.json").read_bytes())
        pairs = list(replay.read(geometry/"aligned_pairs.csv"))
        self.assertEqual(len(pairs), 1494)
        rmsd = (sum(float(r["distance_A"])**2 for r in pairs)/len(pairs))**.5
        self.assertAlmostEqual(rmsd, 3.98271414, places=7)
        self.assertAlmostEqual(rmsd, s13["rmsd_A"])
        self.assertEqual(s13["FI_clashes"], {"C01":0, "C02":0, "E1":286})
        self.run_script("replay_docking", output, "--examples", output, "--matrices")
        self.run_script("replay_analysis", output, "--json", output/"summaries.json",
                        "--s11", output/"Table_S11.csv")
        s11 = list(replay.read(output/"Table_S11.csv"))
        self.assertEqual([list(r.values()) for r in s11], [
            ["C01_R1","79.6","91.7","85.3","19519","97.6","193","20000"],
            ["C01_R2","68.6","65.3","66.9","19041","95.2","229","20000"],
            ["C01_R3","85.5","79.6","82.0","19299","96.5","186","20000"]])
        report = json.loads((output/"summaries.json").read_bytes())
        for rep in REPLICAS:
            self.assertEqual("table_S11" in report[rep]["motion"], rep.startswith("C01"))
            self.assertNotIn("leaders", report[rep]["motion"])
        self.run_script("replay_contacts", output/"motion", "--csv", output/"occupancy.csv")
        rows = list(replay.read(output/"occupancy.csv"))
        for pos, target in ((2627, [8529, 12612, 13824]), (2632, [11796, 5549, 5460])):
            observed = [int(r["contact_frames"]) for r in rows if r["pose"] == "C01" and
                        r["window"] == "full" and r["C4b"] == "517" and int(r["CSMD1"]) == pos]
            self.assertEqual(observed, target)
        self.run_script("replay_decomposition", self.record, "--coordinates")

    def test_historical_sources(self):
        # Syntax checks only. Never import or run an archived implementation.
        with ZipFile(self.record/HISTORY) as z:
            files = [r for r in replay.read(ROOT/"manifests/source_files.csv") if r["location"] == HISTORY]
            self.assertEqual(len(files), 120)
            for row in files:
                name = row["file"]
                data = z.read(name)
                self.assertEqual(hashlib.sha256(data).hexdigest(), row["distributed_sha256"], name)
                if name.endswith(".py"):
                    compile(data, name, "exec")
                else:
                    json.loads(data)

    def test_video_clocks(self):
        with ZipFile(self.record/"10_videos.zip") as z:
            for rep in REPLICAS:
                self.assertGreater(z.getinfo(f"videos/movies/{rep}/{rep}_200ns.mp4").file_size, 0)
                rows = csv.DictReader(io.StringIO(z.read(f"videos/inputs/{rep}/frames.csv").decode("utf-8-sig")))
                self.assertEqual([int(r["source_frame_0based"]) for r in rows], list(range(0,20000,10))+[19999])

    def test_cluspro_receptor(self):
        def sites(payload):
            result = {}
            for s in payload.decode("ascii").splitlines():
                if s.startswith(("ATOM  ", "HETATM")) and s[22:26] in ("1417", "1420", "1422"):
                    name = s[12:16].strip()
                    if not name.lstrip("0123456789").startswith("H"):
                        result.setdefault(int(s[22:26]), {})[name] = (s[17:20], s[30:54])
            return result
        with ZipFile(self.record/"01_structures.zip") as z:
            original = sites(z.read("prepared/C4b_BL0004_TYS_prepared.pdb"))
            clus = sites(z.read("cluspro_input/C4b_ClusPro_TYR_from_prepared.pdb"))
            haddock = sites(z.read("global/inputs/C4b_receptor_A.pdb"))
        self.assertEqual(original, haddock)
        for i in (1417,1420,1422):
            self.assertEqual(set(original[i])-set(clus[i]), {"S","O1S","O2S","O3S"})
            self.assertEqual({v[0] for v in original[i].values()}, {"TYS"})
            self.assertEqual(clus[i], {k: ("TYR", original[i][k][1]) for k in clus[i]})

    def test_docking_dependencies(self):
        import tomllib
        with ZipFile(self.record/"01_structures.zip") as z:
            for p in (ROOT/"configs/docking").rglob("*.cfg"):
                cfg = tomllib.loads(p.read_text(encoding="utf-8"))
                files = cfg["molecules"] + [path for sec in ("rigidbody","flexref","emref")
                                             for key, path in cfg[sec].items() if key.endswith("_fname")]
                for name in files:
                    self.assertIn(p.parent.parent.name+"/"+name, z.namelist())


if __name__ == "__main__":
    unittest.main()
