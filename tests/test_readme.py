"""What the README states as a number or a list is what the code and the files hold."""
import json
import os
import re
import subprocess
import sys
import unittest

from structure_check import rules

from tests.helpers import FIX, expected

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def readme():
    with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as f:
        return f.read()


def declared_tests():
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    try:
        import check_test_count
        return check_test_count.declared(os.path.join(ROOT, 'tests'))
    finally:
        sys.path.pop(0)


class Readme(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = readme()

    def test_the_table_of_problems_is_the_table_of_the_code(self):
        rows = re.findall(r'^\| `([a-z-]+)` \| ([a-z]+) \| (.+) \|$', self.text, re.M)
        self.assertEqual({code: (check, sentence) for code, check, sentence in rows},
                         {code: (rules.CHECK_OF[code], sentence) for code, sentence in rules.CODES.items()})
        self.assertEqual(len(rows), len(rules.CODES))

    def test_the_number_of_codes_is_named_correctly(self):
        self.assertIn('Sixty-five codes', self.text)
        self.assertEqual(len(rules.CODES), 65)

    def test_the_count_of_tests_is_the_count_of_the_tests(self):
        m = re.search(r'\((\d+) of (\d+)\)', self.text)
        self.assertEqual(int(m.group(1)), int(m.group(2)))
        self.assertEqual(int(m.group(1)), declared_tests())

    def test_the_count_of_hostile_files_is_the_count_of_the_files(self):
        m = re.search(r'(\d+) hostile files', self.text)
        self.assertEqual(int(m.group(1)), len(expected()))
        on_disk = [f for f in os.listdir(os.path.join(FIX, 'hostile')) if f != 'expected.json']
        self.assertEqual(len(on_disk), len(expected()))

    def test_the_numbers_of_records_and_elements(self):
        self.assertIn('one of the 55 of the format', self.text)
        self.assertEqual(len(rules.PDB_RECORDS), 55)
        self.assertIn('table of 118 elements or D', self.text)
        self.assertEqual(len(rules.ELEMENTS), 119)

    def test_the_versions_of_the_other_readers(self):
        with open(os.path.join(FIX, 'reference-values.json')) as f:
            readers = json.load(f)['readers']
        self.assertIn('gemmi %s' % readers['gemmi'], self.text)
        self.assertIn('Biopython %s' % readers['biopython'], self.text)
        self.assertIn('the ten valid files', self.text)
        self.assertEqual(len(os.listdir(os.path.join(FIX, 'valid'))), 10)

    def test_the_size_of_the_source_is_the_size_named(self):
        folder = os.path.join(ROOT, 'structure_check')
        sizes = [os.path.getsize(os.path.join(folder, f)) for f in os.listdir(folder) if f.endswith('.py')]
        self.assertIn('the source is %d KB in ten files' % round(sum(sizes) / 1000), self.text)

    def test_every_test_file_and_script_is_named(self):
        for f in sorted(os.listdir(os.path.join(ROOT, 'tests'))):
            if f.startswith('test_') and f.endswith('.py'):
                self.assertIn('`%s`' % f, self.text, f)
        for f in ('check_test_count.py', 'make_fixtures.py', 'make_reference_values.py', 'cross_check.py'):
            self.assertIn(f, self.text)
            self.assertTrue(os.path.exists(os.path.join(ROOT, 'scripts', f)))

    def test_the_options_in_the_table_are_the_options_of_the_command(self):
        p = subprocess.run([sys.executable, '-m', 'structure_check', '--help'], capture_output=True, text=True,
                           env=dict(os.environ, PYTHONPATH=ROOT), cwd=ROOT)
        for option in ('--format', '--json', '--max-atoms', '--max-bytes'):
            self.assertIn(option, p.stdout)
            self.assertIn('`%s' % option, self.text)

    def test_the_default_limits_in_the_table_are_the_defaults(self):
        self.assertIn('(default %d)' % rules.DEFAULT_LIMITS['max_atoms'], self.text)
        self.assertIn('(default %d)' % rules.DEFAULT_LIMITS['max_bytes'], self.text)

    def test_the_text_keeps_to_one_voice_and_no_long_dashes(self):
        self.assertNotRegex(self.text, '[\u2013\u2014]')
        for word in (' we ', ' our ', ' We ', ' Our '):
            self.assertNotIn(word, self.text)

    def test_the_files_the_readme_names_exist(self):
        for path in re.findall(r'`((?:tests|scripts|structure_check)/[A-Za-z0-9_./-]+)`', self.text):
            self.assertTrue(os.path.exists(os.path.join(ROOT, path)), path)


if __name__ == '__main__':
    unittest.main()
