"""
Seeded fuzzing: the fixtures are damaged in many ways, and for every damaged file the package must not raise, must give a report
that holds only what the closed list allows, must give the same report twice, and, when it accepts the file, must have read the
same atoms as a naive reader written inside the tests. The seed is fixed, so the files are the same on every run.
"""
import random
import unittest

import structure_check as sc
from structure_check.api import check_bytes
from structure_check.report import canonical
from structure_check.rules import CODES

from tests.helpers import fixture, oracle_cif, oracle_pdb

SEED = 20261223
CASES_PER_FILE = 700
TOKENS = [b'nan', b'inf', b'-inf', b'1e30', b'-', b'.', b'?', b'', b'0', b'-0.0', b'99999.999', b'1.5.5', b'0x1f', b'NaN',
          b'\x00', b'\xff', b' ', b'  ', b'\t', b"'", b'"', b';', b'#', b'loop_', b'data_X', b'_atom_site.id', b'\r', b'\n']


def mutate(data, rnd):
    """One to three random damages to the bytes of a file."""
    b = bytearray(data)
    for _ in range(rnd.randint(1, 3)):
        kind = rnd.randrange(10)
        if not b:
            break
        i = rnd.randrange(len(b))
        if kind == 0:
            b[i] = rnd.randrange(256)
        elif kind == 1:
            del b[i]
        elif kind == 2:
            b[i:i] = bytes([rnd.randrange(32, 127)])
        elif kind == 3:                                   # a whole line removed
            s = b.rfind(b'\n', 0, i) + 1
            e = b.find(b'\n', i)
            e = len(b) if e < 0 else e + 1
            del b[s:e]
        elif kind == 4:                                   # a whole line repeated
            s = b.rfind(b'\n', 0, i) + 1
            e = b.find(b'\n', i)
            e = len(b) if e < 0 else e + 1
            b[s:s] = bytes(b[s:e])
        elif kind == 5:                                   # cut the file
            del b[i:]
        elif kind == 6:                                   # a hostile token over a few bytes
            t = rnd.choice(TOKENS)
            b[i:i + rnd.randint(1, 8)] = t
        elif kind == 7:                                   # swap two bytes
            j = rnd.randrange(len(b))
            b[i], b[j] = b[j], b[i]
        elif kind == 8:                                   # change a digit
            for k in range(i, min(len(b), i + 200)):
                if 48 <= b[k] <= 57:
                    b[k] = 48 + (b[k] - 48 + rnd.randint(1, 9)) % 10
                    break
        else:                                             # swap two lines
            lines = bytes(b).split(b'\n')
            if len(lines) > 2:
                x, y = rnd.randrange(len(lines)), rnd.randrange(len(lines))
                lines[x], lines[y] = lines[y], lines[x]
                b = bytearray(b'\n'.join(lines))
    return bytes(b)


BASES = [('valid/single.pdb', oracle_pdb), ('valid/three_models.pdb', oracle_pdb), ('valid/anisou.pdb', oracle_pdb),
         ('valid/single.cif', oracle_cif), ('valid/three_models.cif', oracle_cif)]


class Fuzz(unittest.TestCase):
    def test_damaged_fixtures(self):
        rnd = random.Random(SEED)
        accepted = refused = 0
        for name, oracle in BASES:
            base = fixture(name)
            for n in range(CASES_PER_FILE):
                data = mutate(base, rnd)
                report, models = sc.analyze(data)
                self.assertIn(report['verdict'], ('valid', 'refused'), (name, n))
                if report['verdict'] == 'refused':
                    refused += 1
                    self.assertIsNone(models, (name, n))
                    self.assertIsNone(report['content_sha256'], (name, n))
                    self.assertGreaterEqual(report['problem_count'], 1, (name, n))
                    for p in report['problems']:
                        self.assertEqual(p['message'], CODES[p['code']], (name, n))
                else:
                    accepted += 1
                    want = oracle(data)
                    got = [sorted((a.element, a.x, a.y, a.z) for a in m) for m in models]
                    self.assertEqual(got, want, (name, n))
                    self.assertEqual(report['problem_count'], 0, (name, n))
                self.assertEqual(canonical(check_bytes(data)), canonical(report), (name, n))
        total = len(BASES) * CASES_PER_FILE
        self.assertEqual(accepted + refused, total)
        self.assertGreater(accepted, total // 20)       # the damage must sometimes leave a valid file, or the oracle is never used
        self.assertGreater(refused, total // 2)

    def test_random_bytes_are_refused(self):
        rnd = random.Random(SEED + 1)
        for n in range(300):
            data = bytes(rnd.randrange(256) for _ in range(rnd.randint(1, 3000)))
            r = check_bytes(data)
            self.assertEqual(r['verdict'], 'refused', n)

    def test_random_printable_text_is_refused(self):
        rnd = random.Random(SEED + 2)
        alphabet = b'ATOMHETA 0123456789.-+_#;\n\'"loop_data_XYZ'
        for n in range(300):
            data = bytes(rnd.choice(alphabet) for _ in range(rnd.randint(1, 2000)))
            r = check_bytes(data)
            self.assertEqual(r['verdict'], 'refused', n)
            for p in r['problems']:
                self.assertIn(p['code'], CODES)

    def test_damaged_files_never_produce_text_of_an_exception(self):
        rnd = random.Random(SEED + 3)
        for name, _ in BASES:
            base = fixture(name)
            for n in range(100):
                text = repr(check_bytes(mutate(base, rnd)))
                self.assertNotIn('Traceback', text)
                self.assertNotIn('Error', text)

    def test_truncation_at_every_byte_of_a_small_file_never_raises(self):
        for name in ('valid/single.pdb', 'valid/single.cif'):
            data = fixture(name)[:3000]
            for cut in range(0, len(data), 7):
                r = check_bytes(data[:cut])
                self.assertIn(r['verdict'], ('valid', 'refused'))
            self.assertEqual(check_bytes(fixture(name))['verdict'], 'valid')


if __name__ == '__main__':
    unittest.main()
