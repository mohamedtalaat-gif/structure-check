"""
What must not change a verdict, and what must change it in a known way: the order of the atoms, the order of the columns of
an mmCIF loop, a shift by whole Angstrom, a turn by a quarter turn, the line ending, a second run, a run with another hash seed.
"""
import os
import random
import subprocess
import sys
import unittest

import structure_check as sc
from structure_check.api import check_bytes
from structure_check.report import canonical

from tests import synth
from tests.helpers import atoms_of_models, move_cif, move_pdb, oracle_cif, oracle_pdb

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def sorted_atoms(data):
    _, models = sc.read_bytes(data)
    return atoms_of_models(models)


def shuffled_pdb(text, seed):
    """The ATOM and HETATM lines in another order with new serial numbers, without TER and CONECT."""
    lines = text.split('\n')
    head = [x for x in lines if x and not x.startswith(('ATOM', 'HETATM', 'TER', 'CONECT', 'END'))]
    atoms = [x for x in lines if x.startswith(('ATOM', 'HETATM'))]
    random.Random(seed).shuffle(atoms)
    atoms = [x[:6] + '%5d' % (i + 1) + x[11:] for i, x in enumerate(atoms)]
    return '\n'.join(head + atoms + ['END', ''])


def shuffled_cif_columns(text, seed):
    """The columns of the atom_site loop in another order."""
    lines = text.split('\n')
    tag_idx = [i for i, x in enumerate(lines) if x.startswith('_atom_site.')]
    tags = [lines[i] for i in tag_idx]
    order = list(range(len(tags)))
    random.Random(seed).shuffle(order)
    out = list(lines)
    for k, i in enumerate(tag_idx):
        out[i] = tags[order[k]]
    for i, x in enumerate(lines):
        if x.startswith(('ATOM ', 'HETATM ')):
            p = x.split(' ')
            out[i] = ' '.join(p[j] for j in order)
    return '\n'.join(out)


class Invariance(unittest.TestCase):
    def test_atom_order_does_not_change_the_atoms(self):
        text = synth.pdb_text(with_conect=False, header=False)
        base = sorted_atoms(text.encode())
        for seed in range(5):
            data = shuffled_pdb(text, seed).encode()
            self.assertEqual(check_bytes(data)['verdict'], 'valid', seed)
            self.assertEqual(sorted_atoms(data), base, seed)

    def test_atom_order_changes_the_content_hash_only_in_file_order(self):
        text = synth.pdb_text(with_conect=False, header=False)
        a = check_bytes(shuffled_pdb(text, 1).encode())['content_sha256']
        b = check_bytes(shuffled_pdb(text, 2).encode())['content_sha256']
        self.assertNotEqual(a, b)
        self.assertEqual(check_bytes(shuffled_pdb(text, 1).encode())['content_sha256'], a)

    def test_the_order_of_the_columns_of_a_loop_does_not_change_the_atoms(self):
        text = synth.cif_text(2)
        base = sorted_atoms(text.encode())
        for seed in range(6):
            data = shuffled_cif_columns(text, seed).encode()
            self.assertEqual(check_bytes(data)['verdict'], 'valid', seed)
            self.assertEqual(sorted_atoms(data), base, seed)
            self.assertEqual(sorted_atoms(data), oracle_cif(data), seed)

    def test_a_shift_by_whole_angstrom_moves_every_atom_exactly(self):
        for fmt, text, mover, oracle in (('pdb', synth.pdb_text(2), move_pdb, oracle_pdb), ('cif', synth.cif_text(2), move_cif, oracle_cif)):
            base = sorted_atoms(text.encode())
            for d in ((7, -3, 12), (-100, 200, 0), (1, 1, 1)):
                moved = mover(text, lambda x, y, z, d=d: (x + d[0] * 1000000, y + d[1] * 1000000, z + d[2] * 1000000)).encode()
                r = check_bytes(moved)
                self.assertEqual(r['verdict'], 'valid', (fmt, d))
                want = [sorted((e, x + d[0] * 1000000, y + d[1] * 1000000, z + d[2] * 1000000) for e, x, y, z in m) for m in base]
                self.assertEqual(sorted_atoms(moved), want, (fmt, d))
                self.assertEqual(oracle(moved), want, (fmt, d))

    def test_a_quarter_turn_keeps_every_distance_and_the_verdict(self):
        turns = [lambda x, y, z: (-y, x, z), lambda x, y, z: (x, -z, y), lambda x, y, z: (z, y, -x), lambda x, y, z: (-x, -y, z)]
        for text, mover in ((synth.pdb_text(), move_pdb), (synth.cif_text(), move_cif)):
            base = sorted_atoms(text.encode())
            for fn in turns:
                data = mover(text, fn).encode()
                self.assertEqual(check_bytes(data)['verdict'], 'valid')
                want = sorted((e,) + fn(x, y, z) for e, x, y, z in base[0])
                self.assertEqual(sorted_atoms(data)[0], want)

    def test_a_turn_does_not_change_whether_two_atoms_are_too_close(self):
        text = synth.pdb_text(with_conect=False).split('\n')
        i = [k for k, x in enumerate(text) if x.startswith('ATOM')]
        text[i[1]] = text[i[1]][:30] + text[i[0]][30:38] + text[i[0]][38:46] + text[i[0]][46:54] + text[i[1]][54:]
        base = '\n'.join(text)
        self.assertEqual(check_bytes(base.encode())['problems'][0]['code'], 'atoms-too-close')
        for fn in (lambda x, y, z: (-y, x, z), lambda x, y, z: (z, x, y), lambda x, y, z: (-x, -y, z)):
            r = check_bytes(move_pdb(base, fn).encode())
            self.assertEqual(r['problems'][0]['code'], 'atoms-too-close')
            self.assertEqual(r['problem_count'], check_bytes(base.encode())['problem_count'])

    def test_the_line_ending_does_not_change_the_content(self):
        for text in (synth.pdb_text(2), synth.cif_text(2)):
            lf = check_bytes(text.encode())
            crlf = check_bytes(text.replace('\n', '\r\n').encode())
            self.assertEqual(lf['content_sha256'], crlf['content_sha256'])
            self.assertEqual(lf['counts']['atoms'], crlf['counts']['atoms'])
            self.assertEqual(lf['verdict'], crlf['verdict'])

    def test_a_second_run_gives_the_same_bytes(self):
        data = synth.pdb_text(3).encode()
        self.assertEqual(canonical(check_bytes(data)), canonical(check_bytes(data)))

    def test_another_hash_seed_gives_the_same_report(self):
        code = ("import sys, structure_check as sc; from structure_check.report import canonical; "
                "print(canonical(sc.check_bytes(sys.stdin.buffer.read())))")
        outs = set()
        for seed in ('1', '2', '977'):
            for name in ('valid/three_models.cif', 'hostile/pdb_atoms_too_close.pdb'):
                with open(os.path.join(ROOT, 'tests', 'fixtures', name), 'rb') as f:
                    p = subprocess.run([sys.executable, '-c', code], input=f.read(), capture_output=True,
                                       env=dict(os.environ, PYTHONHASHSEED=seed, PYTHONPATH=ROOT), cwd=ROOT)
                self.assertEqual(p.returncode, 0, p.stderr)
                outs.add((name, p.stdout))
        self.assertEqual(len(outs), 2)

    def test_the_tool_reads_the_same_atoms_in_any_thread(self):
        import threading
        data = synth.cif_text(2).encode()
        results = []
        threads = [threading.Thread(target=lambda: results.append(canonical(check_bytes(data)))) for _ in range(4)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertEqual(len(set(results)), 1)
        self.assertEqual(len(results), 4)


if __name__ == '__main__':
    unittest.main()
