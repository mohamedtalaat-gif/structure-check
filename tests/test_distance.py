"""
The distance test is exact. Coordinates are whole micro-Angstrom, the squared distance is a whole number, and a pair is refused
when it is strictly closer than 0.5 Angstrom. A float would put some of these pairs on the wrong side.
"""
import unittest

from structure_check.api import check_bytes


def pdb2(a, b, alt=('', ''), elem=('C', 'C'), model=False):
    """Two atoms, coordinates in Angstrom with three decimals, as a PDB file."""
    lines = []
    for i, (xyz, al, el) in enumerate(zip((a, b), alt, elem)):
        lines.append('ATOM  %5d %s%s%3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ' % (
            i + 1, (' C%d ' % (i + 1)), al or ' ', 'ALA', 'A', 1, xyz[0], xyz[1], xyz[2], 1.0, 20.0, el))
    return ('\n'.join(lines) + '\nEND\n').encode()


def cif2(a, b, decimals=6, alt=('.', '.')):
    out = ['data_X', 'loop_', '_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol', '_atom_site.label_atom_id',
           '_atom_site.label_alt_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_seq_id',
           '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z']
    for i, (xyz, al) in enumerate(zip((a, b), alt)):
        out.append('ATOM %d C C%d %s ALA A 1 %s %s %s' % (i + 1, i + 1, al, *('%.*f' % (decimals, v) for v in xyz)))
    return ('\n'.join(out) + '\n').encode()


def verdict(data):
    r = check_bytes(data)
    return r['verdict'], (r['problems'][0]['code'] if r['problems'] else None)


def both(make, a, b, **kw):
    """The verdict for the pair, and the same verdict with the two atoms in the other order."""
    first = verdict(make(a, b, **kw))
    swapped = {k: tuple(reversed(v)) for k, v in kw.items()}
    second = verdict(make(b, a, **swapped))
    assert first == second, (a, b, first, second)
    return first


class Distance(unittest.TestCase):
    def test_half_an_angstrom_is_accepted_and_a_thousandth_less_is_refused(self):
        self.assertEqual(both(pdb2, (0, 0, 0), (0.5, 0, 0)), ('valid', None))
        self.assertEqual(both(pdb2, (0, 0, 0), (0.499, 0, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (0, 0, 0), (0, 0.5, 0)), ('valid', None))
        self.assertEqual(both(pdb2, (0, 0, 0), (0, 0, 0.499)), ('refused', 'atoms-too-close'))

    def test_a_three_four_five_pair_is_exactly_half_an_angstrom(self):
        # 0.3 * 0.3 + 0.4 * 0.4 is not exactly 0.25 in floating point; in whole micro-Angstrom it is
        self.assertEqual(both(pdb2, (0, 0, 0), (0.3, 0.4, 0)), ('valid', None))
        self.assertEqual(both(pdb2, (0, 0, 0), (0.299, 0.4, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (1.1, 2.2, 3.3), (1.4, 2.6, 3.3)), ('valid', None))

    def test_six_decimals_in_mmcif(self):
        self.assertEqual(both(cif2, (0, 0, 0), (0.5, 0, 0)), ('valid', None))
        self.assertEqual(both(cif2, (0, 0, 0), (0.499999, 0, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(cif2, (0, 0, 0), (0.300000, 0.400000, 0)), ('valid', None))
        self.assertEqual(both(cif2, (0, 0, 0), (0.300000, 0.399999, 0)), ('refused', 'atoms-too-close'))

    def test_pairs_across_the_origin_and_across_the_cells_of_the_grid(self):
        self.assertEqual(both(pdb2, (-0.2, 0, 0), (0.2, 0, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (-0.499, -0.499, 0), (0.001, -0.499, 0)), ('valid', None))
        self.assertEqual(both(pdb2, (-0.25, 0, 0), (0.249, 0, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (0.499, 0, 0), (0.999, 0, 0)), ('valid', None))
        self.assertEqual(both(pdb2, (0.499, 0, 0), (0.998, 0, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (-999.5, 0, 0), (-999.1, 0, 0)), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (100.0, 200.0, 300.0), (100.0, 200.0, 300.499)), ('refused', 'atoms-too-close'))

    def test_pairs_across_the_cells_of_the_grid_in_every_direction(self):
        # the grid has cells of half an Angstrom; a close pair may lie in neighbouring cells along any axis or any diagonal
        steps = (-1, 0, 1)
        for ax in range(3):
            for base in (0.499, -0.001, 0.0, 12.499, -7.501):
                a = [0.0, 0.0, 0.0]
                a[ax] = base
                b = list(a)
                b[ax] = round(base + 0.499, 3)
                self.assertEqual(both(pdb2, tuple(a), tuple(b)), ('refused', 'atoms-too-close'), (ax, base))
                b[ax] = round(base + 0.5, 3)
                self.assertEqual(both(pdb2, tuple(a), tuple(b)), ('valid', None), (ax, base))
        for sx in steps:
            for sy in steps:
                for sz in steps:
                    if (sx, sy, sz) == (0, 0, 0):
                        continue
                    a = (0.499, 0.499, 0.499)
                    b = tuple(round(v + 0.2 * s_, 3) for v, s_ in zip(a, (sx, sy, sz)))
                    self.assertEqual(both(pdb2, a, b), ('refused', 'atoms-too-close'), (sx, sy, sz))

    def test_hydrogen_is_not_compared(self):
        self.assertEqual(both(pdb2, (0, 0, 0), (0.1, 0, 0), elem=('C', 'H')), ('valid', None))
        self.assertEqual(both(pdb2, (0, 0, 0), (0.1, 0, 0), elem=('D', 'H')), ('valid', None))
        self.assertEqual(both(pdb2, (0, 0, 0), (0.1, 0, 0), elem=('C', 'N')), ('refused', 'atoms-too-close'))

    def test_alternate_locations_with_different_letters_are_not_compared(self):
        self.assertEqual(both(pdb2, (0, 0, 0), (0.1, 0, 0), alt=('A', 'B')), ('valid', None))
        self.assertEqual(both(pdb2, (0, 0, 0), (0.1, 0, 0), alt=('A', '')), ('refused', 'atoms-too-close'))
        self.assertEqual(both(pdb2, (0, 0, 0), (0.1, 0, 0), alt=('', 'B')), ('refused', 'atoms-too-close'))
        self.assertEqual(both(cif2, (0, 0, 0), (0.1, 0, 0), alt=('A', 'B')), ('valid', None))
        self.assertEqual(both(cif2, (0, 0, 0), (0.1, 0, 0), alt=('A', '.')), ('refused', 'atoms-too-close'))

    def test_atoms_of_different_models_are_not_compared(self):
        text = ['MODEL        1', 'ATOM      1  C1  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  ', 'ENDMDL',
                'MODEL        2', 'ATOM      1  C1  ALA A   1       0.100   0.000   0.000  1.00 20.00           C  ', 'ENDMDL', 'END', '']
        self.assertEqual(verdict('\n'.join(text).encode()), ('valid', None))

    def test_the_message_gives_both_lines_and_the_distance(self):
        r = check_bytes(pdb2((0, 0, 0), (0, 0.25, 0)))
        self.assertEqual(r['problems'][0]['value'], 'lines 1 and 2, 0.250 A apart')

    def test_the_report_counts_every_close_pair(self):
        lines = []
        for i in range(4):
            lines.append('ATOM  %5d  C%d  ALA A   1    %8.3f%8.3f%8.3f  1.00 20.00           C  ' % (i + 1, i, 0.1 * i, 0.0, 0.0))
        r = check_bytes(('\n'.join(lines) + '\nEND\n').encode())
        self.assertEqual(r['problem_count'], 6)
        self.assertFalse(r['scan_stopped'])

    def test_a_lattice_at_exactly_half_an_angstrom_is_accepted(self):
        lines = []
        i = 0
        for a in range(10):
            for b in range(10):
                for c in range(10):
                    lines.append('ATOM  %5d  C   ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C  ' % (i + 1, i + 1, a * 0.5, b * 0.5, c * 0.5))
                    i += 1
        lines.append('END')
        r = check_bytes(('\n'.join(lines) + '\n').encode())
        self.assertEqual((r['verdict'], r['counts']['atoms']), ('valid', 1000))

    def test_the_same_lattice_pressed_by_a_thousandth_is_refused_everywhere(self):
        lines = []
        i = 0
        for a in range(2):
            for b in range(3):
                for c in range(3):
                    lines.append('ATOM  %5d  C   ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C  ' % (i + 1, i + 1, a * 0.499, b * 0.5, c * 0.5))
                    i += 1
        lines.append('END')
        r = check_bytes(('\n'.join(lines) + '\n').encode())
        self.assertEqual(r['problem_count'], 9)         # one close pair for each of the 3 * 3 rows along x
        self.assertEqual({p['code'] for p in r['problems']}, {'atoms-too-close'})
        self.assertFalse(r['scan_stopped'])


if __name__ == '__main__':
    unittest.main()
