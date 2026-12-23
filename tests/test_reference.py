"""
The files are read as gemmi and Biopython read them. tests/fixtures/reference-values.json was written by
scripts/make_reference_values.py with those two programs; the tests need neither of them.
"""
import json
import os
import unittest

import structure_check as sc

from tests.helpers import FIX, atoms_of_models, digest_atoms, fixture


class AgainstOtherReaders(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(FIX, 'reference-values.json')) as f:
            cls.ref = json.load(f)

    def test_the_reference_values_cover_every_valid_file(self):
        on_disk = sorted('valid/' + f for f in os.listdir(os.path.join(FIX, 'valid')))
        self.assertEqual(sorted(self.ref['files']), on_disk)
        self.assertEqual(len(on_disk), 10)

    def test_the_other_readers_are_named(self):
        self.assertEqual(set(self.ref['readers']), {'gemmi', 'biopython'})

    def test_models_atoms_and_elements_equal_the_other_reader(self):
        for name, ref in self.ref['files'].items():
            report, models = sc.read_bytes(fixture(name))
            c = report['counts']
            self.assertEqual(c['models'], ref['models'], name)
            self.assertEqual(c['atoms'], ref['atoms'], name)
            self.assertEqual(c['atoms_per_model'], ref['atoms_per_model'], name)
            self.assertEqual(c['elements'], ref['elements'], name)

    def test_every_coordinate_equals_the_other_reader_to_the_micro_angstrom(self):
        for name, ref in self.ref['files'].items():
            _, models = sc.read_bytes(fixture(name))
            plain = [[(a.element, a.x, a.y, a.z) for a in m] for m in models]
            self.assertEqual(digest_atoms(plain), ref['atoms_sha256'], name)

    def test_biopython_reads_the_same_number_of_atoms(self):
        for name, ref in self.ref['files'].items():
            report, _ = sc.read_bytes(fixture(name))
            self.assertEqual([report['counts']['atoms_per_model']], ref['biopython_atoms_per_model'][:1], name)

    def test_files_written_by_other_programs_are_accepted(self):
        for name in ('valid/written_by_gemmi.pdb', 'valid/written_by_gemmi.cif',
                     'valid/written_by_biopython.pdb', 'valid/written_by_biopython.cif'):
            self.assertEqual(sc.check_bytes(fixture(name))['verdict'], 'valid', name)

    def test_the_foreign_files_hold_the_atoms_of_the_made_up_structure(self):
        _, mine = sc.read_bytes(fixture('valid/single.pdb'))
        for name in ('valid/written_by_biopython.pdb', 'valid/written_by_biopython.cif'):
            _, other = sc.read_bytes(fixture(name))
            self.assertEqual(atoms_of_models(other), atoms_of_models(mine), name)

    def test_the_two_made_up_formats_agree_with_each_other(self):
        _, a = sc.read_bytes(fixture('valid/three_models.pdb'))
        _, b = sc.read_bytes(fixture('valid/three_models.cif'))
        self.assertEqual(digest_atoms([[(x.element, x.x, x.y, x.z) for x in m] for m in a]),
                         digest_atoms([[(x.element, x.x, x.y, x.z) for x in m] for m in b]))


if __name__ == '__main__':
    unittest.main()
