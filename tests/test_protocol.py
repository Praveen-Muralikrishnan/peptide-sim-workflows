import copy
from pathlib import Path
import tempfile
import unittest

from peptide_sim.config import load_config, sequences, steps, expected_charge
from peptide_sim.protocol import leap_input, ion_counts, mdp, stage_commands, describe

ROOT = Path(__file__).resolve().parents[1]


class ProtocolTests(unittest.TestCase):
    def test_sequences_reject_ambiguous_duplicate_and_shell_input(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory)/"sequences.txt"
            p.write_text("# comment\n\nRR # charged\nHEY\n")
            self.assertEqual(sequences(p), ["RR", "HEY"])
            for text in ("RR\nRR", "A", "Ax", "AA; touch file", "# only comments"):
                p.write_text(text)
                with self.subTest(text=text), self.assertRaises(ValueError):
                    sequences(p)

    def test_presets_and_checkpoint_transfer(self):
        for forcefield in ("charmm36m", "amber_ff19sb"):
            cfg = load_config(ROOT/f"configs/{forcefield}.toml")
            self.assertEqual(cfg["sequence_list"], ["AAA", "RK", "HEY", "GPG"])
            self.assertIn("gen-vel = yes", mdp("nvt", cfg, 42))
            self.assertIn("gen-vel = no", mdp("npt", cfg, 42))
            self.assertIn("nsteps = 500000", mdp("production", cfg, 42))
            self.assertIn("npt.cpt", stage_commands("production", cfg)[0])
            self.assertNotIn("-maxwarn", stage_commands("em", cfg)[0])
            self.assertEqual(len(describe(cfg)["stages"]), 4)
        charmm = load_config(ROOT/"configs/charmm36m.toml")
        amber = load_config(ROOT/"configs/amber_ff19sb.toml")
        self.assertIn("vdw-modifier = force-switch", mdp("npt", charmm, 1))
        self.assertIn("DispCorr = no", mdp("npt", charmm, 1))
        self.assertIn("DispCorr = EnerPres", mdp("npt", amber, 1))

    def test_leap_terminal_histidine_mapping_and_ions(self):
        cfg = load_config(ROOT/"configs/amber_ff19sb.toml")
        text = leap_input("HGH", cfg, "system", (0, 3))
        self.assertIn("sequence { NHIE GLY CHIE }", text)
        self.assertIn("solvateBox peptide OPCBOX 12", text)
        self.assertIn("addIons peptide Cl- 3", text)
        self.assertNotIn("addIons peptide Na+ 0", text)
        self.assertIn("leaprc.protein.ff19SB", text)
        self.assertEqual(expected_charge("RKDEH", "HIP"), 1)
        self.assertEqual(expected_charge("RKDEH", "HIE"), 0)

    def test_salt_counts_use_box_volume_and_neutralize(self):
        self.assertEqual(ion_counts(100, 2, 0.15), (9, 11))
        self.assertEqual(ion_counts(100, -2, 0), (2, 0))
        for volume, charge, concentration in ((0, 0, 0.1), (100, 0.5, 0.1), (100, 0, -1)):
            with self.assertRaises(ValueError):
                ion_counts(volume, charge, concentration)

    def test_exact_step_counts(self):
        self.assertEqual(steps(100, 2), 50000)
        with self.assertRaises(ValueError):
            steps(0.001, 2)

    def test_invalid_configuration_fails_early(self):
        original = (ROOT/"configs/amber_ff19sb.toml").read_text()
        original = original.replace('../examples/sequences.txt', (ROOT/"examples/sequences.txt").as_posix())
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory)/"config.toml"
            for old, new in [('"opc"', '"tip3p"'), ('"charged"', '"capped"'), ('seed = 42','seed = -1'),
                             ('timestep_fs = 2.0','timestep_fs = 4.0'), ('salt_molar = 0.15','salt_molar = nan'),
                             ('threads = 4','threads = 0'), ('pressure_bar = 1.0','pressure_barr = 1.0')]:
                p.write_text(original.replace(old, new))
                with self.subTest(old=old), self.assertRaises(ValueError):
                    load_config(p)


if __name__ == "__main__":
    unittest.main()
