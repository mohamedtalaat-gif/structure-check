"""
Every hostile fixture is refused with the problem and the line that tests/fixtures/hostile/expected.json names, and a
refusal never holds anything that is not in the closed list of codes and sentences.
"""
import os
import re
import unittest

from structure_check.api import check_bytes
from structure_check.rules import CODES

from tests import bulk
from tests.helpers import FIX, expected, fixture

SPECIAL = {'bad-format-option', 'file-too-large', 'too-many-atoms'}


class HostileFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.expected = expected()
        cls.reports = {name: check_bytes(fixture(name), e['format']) for name, e in cls.expected.items()}

    def test_the_list_is_not_empty_and_matches_the_files_on_disk(self):
        on_disk = sorted('hostile/' + f for f in os.listdir(os.path.join(FIX, 'hostile')) if f != 'expected.json')
        self.assertEqual(sorted(self.expected), on_disk)
        self.assertGreaterEqual(len(self.expected), 150)

    def test_each_file_gives_the_problem_and_the_line_that_is_named(self):
        wrong = []
        for name, e in sorted(self.expected.items()):
            r = self.reports[name]
            if e['code'] is None:
                if r['verdict'] != 'valid':
                    wrong.append((name, 'should be valid', r['problems'][:1]))
                continue
            first = r['problems'][0] if r['problems'] else None
            if first is None or first['code'] != e['code'] or (e['line'] is not None and first['line'] != e['line']):
                wrong.append((name, e['code'], e['line'], first))
        self.assertEqual(wrong, [])

    def test_a_refusal_has_no_content_hash_and_a_valid_file_has_one(self):
        for name, r in self.reports.items():
            if r['verdict'] == 'refused':
                self.assertIsNone(r['content_sha256'], name)
                self.assertGreater(r['problem_count'], 0, name)
            else:
                self.assertRegex(r['content_sha256'], r'^[0-9a-f]{64}$', name)

    def test_every_problem_uses_a_code_and_the_sentence_of_the_closed_list(self):
        for name, r in self.reports.items():
            for p in r['problems']:
                self.assertIn(p['code'], CODES, name)
                self.assertEqual(p['message'], CODES[p['code']], name)

    def test_every_code_but_three_is_produced_by_some_fixture(self):
        seen = {p['code'] for r in self.reports.values() for p in r['problems']}
        self.assertEqual(set(CODES) - seen, SPECIAL)

    def test_problem_lines_lie_inside_the_file(self):
        for name, r in self.reports.items():
            n = len(fixture(name).split(b'\n')) + 1
            for p in r['problems']:
                self.assertTrue(p['line'] is None or 1 <= p['line'] <= n, (name, p))

    def test_a_report_shows_no_path_and_no_exception_text(self):
        for name, r in self.reports.items():
            text = repr(r)
            for bad in ('Traceback', 'Error', 'Exception', '/Users', '/Volumes', '/tmp', 'C:\\', '.py'):
                self.assertNotIn(bad, text, (name, bad))

    def test_values_in_a_report_are_short_printable_ascii(self):
        for name, r in self.reports.items():
            for p in r['problems']:
                v = p.get('value')
                if v is not None:
                    self.assertLessEqual(len(v), 43, name)
                    self.assertRegex(v, r'^[\x20-\x7e]*$', name)

    def test_the_sentences_are_plain(self):
        seen = set()
        for code, sentence in CODES.items():
            self.assertRegex(code, r'^[a-z]+(-[a-z]+)*$')
            self.assertTrue(sentence.endswith('.'), code)
            self.assertEqual(sentence.count('. '), 0, code)
            self.assertNotIn(sentence, seen, code)
            self.assertNotRegex(sentence, r'[\u2013\u2014]', code)
            seen.add(sentence)

    def test_the_codes_that_no_fixture_file_produces(self):
        r = check_bytes(fixture('valid/single.pdb'), 'xyz')
        self.assertEqual(r['problems'][0]['code'], 'bad-format-option')
        r = check_bytes(fixture('valid/single.pdb'), None, {'max_bytes': 100})
        self.assertEqual(r['problems'][0]['code'], 'file-too-large')
        r = check_bytes(fixture('valid/single.pdb'), None, {'max_atoms': 10})
        self.assertEqual(r['problems'][0]['code'], 'too-many-atoms')
        r = check_bytes(fixture('valid/single.cif'), None, {'max_atoms': 10})
        self.assertEqual(r['problems'][0]['code'], 'too-many-atoms')
        r = check_bytes(fixture('hostile/pdb_all_atoms_in_one_place.pdb'))
        self.assertTrue(r['scan_stopped'])
        self.assertEqual(r['problem_count'], 20)                  # the default of max_close_pairs
        self.assertEqual(r['problems'][-1]['code'], 'too-many-problems')
        r = check_bytes(fixture('hostile/pdb_all_atoms_in_one_place.pdb'), None, {'max_close_pairs': 7})
        self.assertEqual((r['problem_count'], r['scan_stopped']), (7, True))
        r = check_bytes(fixture('hostile/pdb_all_atoms_in_one_place.pdb'), None, {'max_problems_scanned': 3})
        self.assertTrue(r['scan_stopped'])
        self.assertEqual(r['problem_count'], 3)

    def test_the_scan_stops_at_a_thousand_problems_and_says_so(self):
        text = bulk.pdb_bytes(1200).decode().replace('   0.000', '     nan')
        r = check_bytes(text.encode())
        self.assertEqual((r['problem_count'], r['scan_stopped']), (1000, True))
        self.assertEqual(len(r['problems']), 51)
        self.assertEqual(r['problems'][-1]['code'], 'too-many-problems')
        self.assertEqual(r['checks']['limits'], 'failed')

    def test_at_most_fifty_problems_are_listed_and_the_count_is_exact(self):
        text = fixture('valid/single.pdb').decode().split('\n')
        out = [line[:30] + '     nan' + line[38:] if line.startswith(('ATOM', 'HETATM')) else line for line in text]
        r = check_bytes('\n'.join(out).encode())
        self.assertEqual(len(r['problems']), 50)
        self.assertEqual(r['problem_count'], 65)
        self.assertFalse(r['scan_stopped'])

    def test_a_refused_file_lists_what_was_not_run(self):
        r = self.reports['hostile/pdb_truncated_no_end.pdb']
        self.assertEqual(r['checks']['records'], 'failed')
        self.assertIn('not run', set(self.reports['hostile/pdb_empty.pdb']['checks'].values()))

    def test_what_is_not_checked_is_always_listed(self):
        for name, r in self.reports.items():
            ids = [x['id'] for x in r['not_checked']]
            self.assertIn('bond lengths and angles', ids, name)
            self.assertIn('stereochemistry', ids, name)

    def test_non_ascii_text_is_refused_and_not_decoded(self):
        r = self.reports['hostile/pdb_non_ascii_remark.pdb']
        self.assertEqual(r['problems'][0]['code'], 'not-text')
        self.assertRegex(r['problems'][0]['value'], r'^byte 0x[0-9a-f]{2}$')

    def test_line_numbers_count_from_one(self):
        r = self.reports['hostile/pdb_nan_x.pdb']
        self.assertEqual(r['problems'][0]['line'], 4)
        self.assertEqual(r['problems'][0]['columns'], '31-38')
        self.assertEqual(r['problems'][0]['value'].strip(), 'nan')


if __name__ == '__main__':
    unittest.main()
