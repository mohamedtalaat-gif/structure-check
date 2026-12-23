"""The committed fixture files are what scripts/make_fixtures.py writes, byte for byte, and nothing else lies among them."""
import importlib.util
import os
import unittest

from tests.helpers import FIX

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_script():
    spec = importlib.util.spec_from_file_location('make_fixtures', os.path.join(ROOT, 'scripts', 'make_fixtures.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Fixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.built = load_script().build()

    def test_every_file_of_the_script_is_on_disk_and_equal(self):
        for path, data in sorted(self.built.items()):
            with open(os.path.join(FIX, path), 'rb') as f:
                self.assertEqual(f.read(), data, path)

    def test_nothing_else_lies_among_the_files(self):
        on_disk = set()
        for folder in ('valid', 'hostile'):
            for name in os.listdir(os.path.join(FIX, folder)):
                on_disk.add(folder + '/' + name)
        written_by_other_programs = {p for p in on_disk if p.startswith('valid/written_by_')}
        self.assertEqual(on_disk - written_by_other_programs, set(self.built))
        self.assertEqual(len(written_by_other_programs), 4)

    def test_the_script_gives_the_same_files_twice(self):
        self.assertEqual(load_script().build(), self.built)

    def test_the_fixtures_are_ascii_unless_they_are_meant_not_to_be(self):
        for path, data in self.built.items():
            if path.endswith('.json') or path.startswith('valid/'):
                data.decode('ascii')

    def test_the_made_up_structures_say_so(self):
        self.assertIn(b'MADE UP', self.built['valid/single.pdb'])
        self.assertIn(b'made up', self.built['valid/single.cif'])


if __name__ == '__main__':
    unittest.main()
