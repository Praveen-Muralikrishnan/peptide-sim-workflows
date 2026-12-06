from pathlib import Path
from unittest.mock import patch
import json
import tempfile
import unittest

from peptide_sim.config import load_config
from peptide_sim.runner import run, check_stage, Commands, verify_outputs, completed_outputs

ROOT = Path(__file__).resolve().parents[1]


class RunnerTests(unittest.TestCase):
    """State-machine tests with simulated subprocess outputs; no MD is performed."""
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.cfg = load_config(ROOT/"configs/amber_ff19sb.toml")
        self.cfg["sequence_list"] = ["AAA"]
        self.cfg["output_directory"] = str(Path(self.temp.name)/"run")
        self.calls = []
        self.fail_npt = False

    def prepare(self, sequence, cfg, commands):
        for name in ("system.gro", "system.top", "preparation.json"):
            (commands.folder/name).write_text("fixture")

    def call(self, commands, args, label, stdin=""):
        self.calls.append(args)
        if "grompp" in args:
            stage = args[args.index("-o")+1].split(".")[0]
            for suffix in (".tpr", "-processed.top"):
                (commands.folder/(stage+suffix)).write_text("fixture")
        if "mdrun" in args:
            stage = args[args.index("-deffnm")+1]
            (commands.folder/(stage+".cpt")).write_text("fixture checkpoint")
            if self.fail_npt and stage == "npt":
                raise RuntimeError("Simulated interrupted NPT")
            for suffix in (".gro", ".log"):
                (commands.folder/(stage+suffix)).write_text("Maximum force = 1.0\n")
        return "step = 500000\n"

    def execute(self, **kwargs):
        with patch("peptide_sim.runner.doctor", return_value={}), \
             patch("peptide_sim.runner.prepare_amber", side_effect=self.prepare), \
             patch.object(Commands, "call", autospec=True, side_effect=self.call):
            return run(self.cfg, **kwargs)

    def test_completed_run_is_idempotent_and_rejects_changed_inputs(self):
        root = self.execute()
        self.assertEqual(json.loads((root/"AAA/state.json").read_text())["status"], "complete")
        self.calls.clear()
        self.execute(resume=True)
        self.assertEqual(self.calls, [])
        with self.assertRaises(FileExistsError):
            self.execute()
        self.cfg["simulation"]["temperature_K"] = 310
        with self.assertRaisesRegex(RuntimeError, "changed"):
            self.execute(resume=True)

    def test_failure_stops_production_and_resume_uses_checkpoint(self):
        self.fail_npt = True
        with self.assertRaisesRegex(RuntimeError, "interrupted"):
            self.execute()
        self.assertFalse(any("production" in a for a in self.calls))
        self.fail_npt = False
        self.calls.clear()
        root = self.execute(resume=True)
        npt = next(a for a in self.calls if "mdrun" in a and "npt" in a)
        self.assertIn("-cpi", npt)
        self.assertIn("-append", npt)
        self.assertFalse(any("nvt" in a for a in self.calls))
        self.assertFalse((root/".running.lock").exists())

    def test_changed_artifact_is_not_silently_skipped(self):
        root = self.execute()
        (root/"AAA/em.gro").write_text("modified")
        with self.assertRaisesRegex(RuntimeError, "artifact changed"):
            self.execute(resume=True)

    def test_incomplete_dynamics_and_unconverged_minimization_fail(self):
        folder = Path(self.temp.name)
        command = Commands(folder, self.cfg)
        for name in ("npt.gro", "npt.cpt", "npt.log", "em.gro"):
            (folder/name).write_text("fixture")
        (folder/"em.log").write_text("Maximum force = 135.6\n")
        with self.assertRaisesRegex(RuntimeError, "force"):
            check_stage("em", self.cfg, command)
        with patch.object(Commands, "call", return_value="step = 100\n"):
            with self.assertRaisesRegex(RuntimeError, "requested step"):
                check_stage("npt", self.cfg, command)


if __name__ == "__main__":
    unittest.main()
