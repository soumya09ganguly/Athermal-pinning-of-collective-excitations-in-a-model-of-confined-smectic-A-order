"""Persistent end-to-end contracts for the runtime C interface and configuration."""
from pathlib import Path
import csv
import json
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from run_stage02 import resolve_config, Campaign, sector_id


class DriverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["make", "build/fk_equilibrium"], cwd=ROOT, check=True, capture_output=True)

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.input = self.root/"input.csv"
        self.input.write_text("index,u\n"+"\n".join(f"{i},{i/8:.17g}" for i in range(8))+"\n")
        self.output = self.root/"output"
        self.output.mkdir()
        self.command = [str(ROOT/"build/fk_equilibrium"),"--n","8","--j","1","--g","0",
                        "--input",str(self.input),"--output",str(self.output)]

    def tearDown(self):
        self.temporary.cleanup()

    def invoke(self, **changes):
        command = self.command.copy()
        for key, value in changes.items():
            flag = "--"+key.replace("_","-")
            if flag in command:
                command[command.index(flag)+1] = str(value)
            else:
                command += [flag,str(value)]
        return subprocess.run(command, text=True, capture_output=True)

    def test_exact_runtime_winding_and_energy(self):
        run = self.invoke()
        self.assertEqual(run.returncode,0,run.stderr)
        result = json.loads((self.output/"result.json").read_text())
        self.assertEqual((result["N"],result["M"],result["j"]),(8,9,1))
        self.assertAlmostEqual(result["energy"],1/16,places=14)
        with (self.output/"final.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows),8)
        self.assertAlmostEqual(float(rows[-1]["bond"]),1.125,places=14)

    def test_existing_output_is_not_overwritten(self):
        self.assertEqual(self.invoke().returncode,0)
        original = (self.output/"final.csv").read_bytes()
        self.assertNotEqual(self.invoke().returncode,0)
        self.assertEqual(original,(self.output/"final.csv").read_bytes())

    def test_nonfinite_and_invalid_arguments(self):
        for changes in ({"g":"nan"},{"g":"inf"},{"g":-1},{"delta":"nan"},{"n":1},
                        {"j":-8},{"n":"18446744073709551615"},{"tolerance":0},
                        {"tolerance":"nan"},{"history":0},{"max_iterations":-1}):
            with self.subTest(changes=changes):
                self.assertNotEqual(self.invoke(**changes).returncode,0)
                self.assertFalse((self.output/"result.json").exists())

    def test_malformed_nonfinite_and_extra_input_rows(self):
        for content in ("index,u\n0,nan\n","index,u\n0,0\n",
                        self.input.read_text()+"8,0\n",
                        "index,u\n"+"\n".join(f"{i+1},{i/8}" for i in range(8))+"\n"):
            self.input.write_text(content)
            with self.subTest(content=content[:25]):
                self.assertNotEqual(self.invoke().returncode,0)

    def test_iteration_limit_and_evaluation_are_distinct(self):
        self.input.write_text("index,u\n"+"\n".join(f"{i},0.173" for i in range(8))+"\n")
        run = self.invoke(g=.01,j=0,max_iterations=1,tolerance=1e-14)
        self.assertEqual(run.returncode,2,run.stderr)
        result=json.loads((self.output/"result.json").read_text())
        self.assertFalse(result["converged"])
        self.assertEqual(result["termination"],"iteration_limit")
        second=self.root/"evaluate";second.mkdir()
        run=subprocess.run([*self.command[:-2],"--output",str(second),"--evaluate-only"],
                           text=True,capture_output=True)
        self.assertEqual(run.returncode,0,run.stderr)
        result=json.loads((second/"result.json").read_text())
        self.assertEqual(result["termination"],"evaluated")

    def test_config_rejects_invalid_physics_before_output(self):
        self.assertNotEqual(sector_id(256,1,.0010000000000001),sector_id(256,1,.0010000000000002))
        original=json.loads((ROOT/"configs/stage02_pilot.json").read_text())
        for changes in ({"sizes":[1]},{"sizes":[True]},{"g_values":[-1]},
                        {"charges":[-128]},{"max_charge_fraction":-1},{"charges":[]},{"misspelled_option":1}):
            value=original|changes
            path=self.root/"config.json";path.write_text(json.dumps(value))
            with self.subTest(changes=changes),self.assertRaises(ValueError):
                resolve_config(path)

    def mini_config(self):
        value=json.loads((ROOT/"configs/stage02_pilot.json").read_text())
        value.update(sizes=[16],charges=[0,1],negative_audits=[],cold_starts=2,
                     extra_random_starts=0,refinement_tolerances=[],
                     run_controls=False,continuation=False)
        path=self.root/"campaign_config.json";path.write_text(json.dumps(value))
        return path

    def test_complete_resume_and_corruption_rejection(self):
        config=self.mini_config()
        out=self.root/"campaign"
        command=[sys.executable,str(ROOT/"analysis/run_stage02.py"),"--config",str(config),
                 "--output",str(out),"--no-plots"]
        run=subprocess.run(command,text=True,capture_output=True)
        self.assertEqual(run.returncode,0,run.stderr)
        state=next((out/"attempts").glob("*/final.csv"))
        original=state.read_bytes()
        run=subprocess.run(command+["--resume"],text=True,capture_output=True)
        self.assertEqual(run.returncode,0,run.stderr)
        self.assertEqual(original,state.read_bytes())
        state.write_bytes(original+b"\n")
        run=subprocess.run(command+["--resume"],text=True,capture_output=True)
        self.assertNotEqual(run.returncode,0)
        self.assertIn("artifact hash mismatch",run.stderr)

    def test_interrupted_task_is_retained_and_retry_gets_new_id(self):
        config=self.mini_config()
        value=json.loads(config.read_text());value.update(charges=[0],cold_starts=1)
        config.write_text(json.dumps(value))
        out=self.root/"interrupted"
        campaign=Campaign(out,resolve_config(config))
        abandoned=out/"attempts"/(sector_id(16,0,.001)+"__000_uniform")
        abandoned.mkdir()
        command=[sys.executable,str(ROOT/"analysis/run_stage02.py"),"--config",str(config),
                 "--output",str(out),"--resume","--no-plots"]
        run=subprocess.run(command,text=True,capture_output=True)
        self.assertEqual(run.returncode,0,run.stderr)
        self.assertTrue(abandoned.is_dir())
        records=list((out/"attempts").glob("*retry1/initialization.json"))
        self.assertEqual(len(records),1)
        initialization=json.loads(records[0].read_text())
        self.assertEqual(initialization["interrupted_predecessors"],[abandoned.name])
        self.assertEqual(initialization["restart_kind"],"cold_task_restart")


if __name__=="__main__":
    unittest.main()
