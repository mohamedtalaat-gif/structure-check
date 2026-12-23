"""
Time, memory and size, as tests. The figures are those I measured on one Mac (Apple silicon, Python 3.10, nothing else running);
each limit is several times the figure, because a shared runner is slower, and far below what a quadratic loop would need.
The numbers I measured are in the README.
"""
import os
import time
import tracemalloc
import unittest

from structure_check.api import check_bytes

from tests import bulk

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def seconds(fn, data):
    t = time.perf_counter()
    r = fn(data)
    return time.perf_counter() - t, r


class Budget(unittest.TestCase):
    def test_a_pdb_file_of_100000_atoms(self):      # measured 1.0 s
        t, r = seconds(check_bytes, bulk.pdb_bytes(100000))
        self.assertEqual((r['verdict'], r['counts']['atoms']), ('valid', 100000))
        self.assertLess(t, 8)

    def test_an_mmcif_file_of_100000_atoms(self):   # measured 1.8 s
        t, r = seconds(check_bytes, bulk.cif_bytes(100000))
        self.assertEqual((r['verdict'], r['counts']['atoms']), ('valid', 100000))
        self.assertLess(t, 12)

    def test_the_time_grows_with_the_size_and_not_with_its_square(self):
        # eight times the atoms: eight times the time if it is linear, sixty-four times if it is quadratic; measured 6 to 8
        small = min(seconds(check_bytes, bulk.pdb_bytes(20000))[0] for _ in range(3))
        large = min(seconds(check_bytes, bulk.pdb_bytes(160000))[0] for _ in range(2))
        self.assertLess(large / small, 24)

    def test_memory_per_atom(self):                  # measured 1000 bytes for PDB, 1500 for mmCIF, as traced by Python
        for name, make, limit in (('pdb', bulk.pdb_bytes, 2500), ('cif', bulk.cif_bytes, 3000)):
            data = make(20000)
            tracemalloc.start()
            try:
                check_bytes(data)
                _, peak = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            self.assertLess(peak / 20000, limit, name)

    def test_inputs_made_to_be_slow_are_not(self):   # each measured below 1 s
        head = b'data_X\nloop_\n_atom_site.group_PDB\n_atom_site.id\n'
        cases = {
            'quotes only': b"data_X\n_x.y " + b"'" * 9990 + b'\n',
            'quote and space pairs': b"data_X\n_x.y " + b"' " * 4990 + b'\n',
            'a and quote': b"data_X\n_x.y \"" + b"a'" * 3000 + b'\n',
            '100000 comments': b'data_X\n' + b'# comment\n' * 100000,
            '100000 loops': b'data_X\n' + b'loop_\n' * 100000,
            '100000 tags': b'data_X\n' + b''.join(b'_a.b%d 1\n' % i for i in range(100000)),
            '100000 equal tags': b'data_X\n' + b'_a.b 1\n' * 100000,
            'a million blank lines': b'data_X\n' + b'\n' * 1000000,
            '200000 values': head + b'x\n' * 200000,
            'one line of 5 MB (mmCIF)': b'data_X\n_x.y ' + b'a' * 5000000 + b'\n',
            'one line of 5 MB (PDB)': b'ATOM  ' + b'a' * 5000000 + b'\n',
            'a million TER records': b'TER\n' * 1000000 + b'END\n',
            '200000 models': b''.join(b'MODEL     %4d\nENDMDL\n' % (i % 9999 + 1) for i in range(200000)) + b'END\n',
            '50000 text fields': b'data_X\n' + b';aaaa\n;\n_x.y\n' * 50000,
            'a text field of 500000 lines': b'data_X\n_x.y\n;' + b'a\n' * 500000 + b';\n',
        }
        slow = {}
        for name, data in cases.items():
            t, r = seconds(check_bytes, data)
            self.assertIn(r['verdict'], ('valid', 'refused'), name)
            if t > 4:
                slow[name] = t
        self.assertEqual(slow, {})

    def test_300000_connect_records(self):          # measured 0.8 s
        data = (b'ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n'
                + b'CONECT    1    1    1    1    1\n' * 300000 + b'END\n')
        t, r = seconds(check_bytes, data)
        self.assertEqual(r['verdict'], 'valid')
        self.assertLess(t, 8)

    def test_a_structure_of_27000_atoms_at_exactly_half_an_angstrom(self):      # measured 0.2 s
        lines = []
        i = 0
        for a in range(30):
            for b in range(30):
                for c in range(30):
                    lines.append('ATOM  %5d  C   ALA %s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C  ' % (
                        i % 99999 + 1, 'ABC'[i // 9999], i % 9999 + 1, a * 0.5, b * 0.5, c * 0.5))
                    i += 1
        lines.append('END')
        t, r = seconds(check_bytes, ('\n'.join(lines) + '\n').encode())
        self.assertEqual((r['verdict'], r['counts']['atoms']), ('valid', 27000))
        self.assertLess(t, 4)

    def test_the_size_of_the_source(self):          # measured 57 KB in ten files
        sizes = {}
        folder = os.path.join(ROOT, 'structure_check')
        for name in os.listdir(folder):
            if name.endswith('.py'):
                sizes[name] = os.path.getsize(os.path.join(folder, name))
        self.assertLess(sum(sizes.values()), 70000)
        self.assertLess(max(sizes.values()), 20000)
        self.assertEqual(len(sizes), 10)


if __name__ == '__main__':
    unittest.main()
