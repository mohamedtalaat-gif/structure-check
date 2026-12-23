"""The functions a program calls: what they accept, what they refuse to accept, and what they return."""
import os
import tempfile
import unittest

import structure_check as sc
from structure_check.api import _limits
from structure_check.atom import to_micro
from structure_check.report import Problems, shown
from structure_check.rules import DEFAULT_LIMITS

from tests import synth
from tests.helpers import fixture


class Inputs(unittest.TestCase):
    def test_text_is_not_bytes(self):
        with self.assertRaises(TypeError):
            sc.check_bytes('ATOM')
        with self.assertRaises(TypeError):
            sc.analyze(None)

    def test_a_bytearray_is_accepted(self):
        self.assertEqual(sc.check_bytes(bytearray(fixture('valid/single.pdb')))['verdict'], 'valid')

    def test_unknown_limit_is_an_error(self):
        with self.assertRaises(ValueError):
            sc.check_bytes(b'x', None, {'max_atom': 5})

    def test_a_limit_must_be_a_positive_whole_number(self):
        for bad in (0, -1, 1.5, '10', None, True):
            with self.assertRaises(ValueError, msg=repr(bad)):
                _limits({'max_atoms': bad})

    def test_the_limits_in_the_report_are_those_that_were_used(self):
        r = sc.check_bytes(fixture('valid/single.pdb'), None, {'max_atoms': 500})
        lim = r['provenance']['parameters']['limits']
        self.assertEqual(lim['max_atoms'], 500)
        self.assertEqual(lim['max_bytes'], DEFAULT_LIMITS['max_bytes'])

    def test_the_format_that_was_asked_for_is_in_the_report(self):
        r = sc.check_bytes(fixture('valid/single.pdb'), 'pdb')
        self.assertEqual(r['provenance']['parameters']['format_requested'], 'pdb')
        self.assertIsNone(sc.check_bytes(fixture('valid/single.pdb'))['provenance']['parameters']['format_requested'])

    def test_a_format_that_does_not_match_the_file_is_refused(self):
        self.assertEqual(sc.check_bytes(fixture('valid/single.pdb'), 'mmcif')['verdict'], 'refused')
        self.assertEqual(sc.check_bytes(fixture('valid/single.cif'), 'pdb')['verdict'], 'refused')

    def test_the_limit_on_bytes_counts_the_bytes(self):
        data = fixture('valid/single.pdb')
        self.assertEqual(sc.check_bytes(data, None, {'max_bytes': len(data)})['verdict'], 'valid')
        self.assertEqual(sc.check_bytes(data, None, {'max_bytes': len(data) - 1})['problems'][0]['code'], 'file-too-large')

    def test_the_limit_on_atoms_counts_all_models(self):
        data = fixture('valid/three_models.pdb')
        self.assertEqual(sc.check_bytes(data, None, {'max_atoms': 195})['verdict'], 'valid')
        self.assertEqual(sc.check_bytes(data, None, {'max_atoms': 194})['problems'][0]['code'], 'too-many-atoms')
        data = fixture('valid/three_models.cif')
        self.assertEqual(sc.check_bytes(data, None, {'max_atoms': 195})['verdict'], 'valid')
        self.assertEqual(sc.check_bytes(data, None, {'max_atoms': 194})['problems'][0]['code'], 'too-many-atoms')


class Results(unittest.TestCase):
    def test_read_bytes_returns_the_atoms_of_a_valid_file(self):
        report, models = sc.read_bytes(fixture('valid/three_models.pdb'))
        self.assertEqual([len(m) for m in models], [65, 65, 65])
        self.assertEqual(report['verdict'], 'valid')
        a = models[0][0]
        self.assertEqual((a.group, a.element, a.res_name), ('ATOM', 'N', 'ALA'))
        self.assertEqual(a.line, 5)               # a header of three lines and a MODEL record come first
        self.assertEqual(a.xyz(), (2.3, 0.0, -0.9))

    def test_read_bytes_raises_with_the_report_for_a_refused_file(self):
        with self.assertRaises(sc.Refused) as cm:
            sc.read_bytes(fixture('hostile/pdb_nan_x.pdb'))
        self.assertEqual(cm.exception.report['problems'][0]['code'], 'bad-coordinate')

    def test_analyze_gives_no_atoms_for_a_refused_file(self):
        report, models = sc.analyze(fixture('hostile/pdb_nan_x.pdb'))
        self.assertIsNone(models)
        self.assertEqual(report['verdict'], 'refused')

    def test_check_file_reads_a_file_of_the_disk(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'a.pdb')
            with open(path, 'wb') as f:
                f.write(fixture('valid/single.pdb'))
            r = sc.check_file(path)
            self.assertEqual(r['verdict'], 'valid')
            self.assertEqual(r['provenance']['input_bytes'], os.path.getsize(path))
            self.assertNotIn(d, repr(r))
            self.assertEqual(sc.check_file(path, None, {'max_bytes': 100})['problems'][0]['code'], 'file-too-large')

    def test_check_file_of_a_missing_file_raises_oserror(self):
        with self.assertRaises(OSError):
            sc.check_file(os.path.join(tempfile.gettempdir(), 'no-such-structure-file.pdb'))

    def test_a_bad_limit_is_an_error_before_the_file_is_read(self):
        with self.assertRaises(ValueError):
            sc.check_file(os.path.join(tempfile.gettempdir(), 'no-such-structure-file.pdb'), None, {'max_bytes': 0})

    def test_the_report_has_the_documented_keys(self):
        r = sc.check_bytes(fixture('valid/single.cif'))
        self.assertEqual(sorted(r), ['checks', 'content_sha256', 'counts', 'format', 'not_checked', 'problem_count', 'problems',
                                     'provenance', 'scan_stopped', 'tool', 'verdict'])
        self.assertEqual(sorted(r['provenance']), ['input_bytes', 'input_sha256', 'parameters', 'rules_sha256', 'tool_version'])
        self.assertEqual(sorted(r['counts']), ['atoms', 'atoms_per_model', 'elements', 'heavy_atoms', 'hetero_atoms', 'lines', 'models'])

    def test_a_refused_file_that_was_cut_before_reading_has_only_the_line_count_or_nothing(self):
        self.assertEqual(sc.check_bytes(b'')['counts'], {})
        self.assertEqual(sorted(sc.check_bytes(fixture('hostile/pdb_nan_x.pdb'))['counts']), ['lines'])


class Parts(unittest.TestCase):
    def test_to_micro_is_exact(self):
        cases = {'0': 0, '-0.5': -500000, '12.345678': 12345678, '  1.5': 1500000, '-0.000001': -1, '-12.300': -12300000,
                 '9999.999': 9999999000, '0.1': 100000, '2.675': 2675000, '1.005': 1005000}
        for text, want in cases.items():
            self.assertEqual(to_micro(text), want, text)

    def test_a_float_would_get_these_wrong_and_to_micro_does_not(self):
        self.assertNotEqual(int(1.005 * 1e6), 1005000)
        self.assertEqual(to_micro('1.005'), 1005000)

    def test_shown_escapes_and_cuts(self):
        self.assertEqual(shown('a\x00b\u00e9'), 'a\\x00b\\xe9')
        self.assertEqual(shown('x' * 50), 'x' * 40 + '...')
        self.assertEqual(shown(12), '12')

    def test_an_unknown_code_is_a_programming_error(self):
        with self.assertRaises(KeyError):
            Problems(10).add('not-a-code')

    def test_the_synthetic_structure_is_stable(self):
        self.assertEqual(synth.pdb_text(), synth.pdb_text())
        self.assertEqual(len(synth.atoms_of()), 65)


if __name__ == '__main__':
    unittest.main()
