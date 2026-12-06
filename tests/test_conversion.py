"""Conversion guards tested on small in-memory structures, not actual ff19SB files."""
import copy
import importlib.util
from types import SimpleNamespace as Record
import unittest
from peptide_sim.runner import audit_conversion


@unittest.skipUnless(importlib.util.find_spec("numpy"), "NumPy simulation extra is not installed")
class ConversionTests(unittest.TestCase):
    def structure(self):
        atoms = [Record(idx=i, name=f"A{i}", charge=0.0, mass=12.0, atomic_number=6) for i in range(5)]
        return Record(atoms=atoms, bonds=[Record(atom1=atoms[0], atom2=atoms[1])], angles=[],
                      cmaps=[Record(**{f"atom{i+1}": atom for i, atom in enumerate(atoms)})],
                      coordinates=[[float(i), 0.0, 0.0] for i in range(5)], box=[30,30,30,90,90,90])

    def test_roundtrip_and_cmap_loss_guard(self):
        original = self.structure()
        self.assertEqual(audit_conversion(original, copy.deepcopy(original))["cmaps"], 1)
        converted = copy.deepcopy(original)
        converted.cmaps = []
        with self.assertRaisesRegex(RuntimeError, "cmaps count"):
            audit_conversion(original, converted)

    def test_charges_connectivity_and_box_cannot_silently_change(self):
        original = self.structure()
        for change in ("charge", "connectivity", "box"):
            converted = copy.deepcopy(original)
            if change == "charge":
                converted.atoms[0].charge = 0.1
            elif change == "connectivity":
                converted.bonds[0].atom2 = converted.atoms[2]
            else:
                converted.box[0] = 40
            with self.subTest(change=change), self.assertRaises(RuntimeError):
                audit_conversion(original, converted)
