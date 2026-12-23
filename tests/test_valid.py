"""Valid files are accepted, with the counts, the elements and the hash of the content that the files hold."""
import unittest

import structure_check as sc
from structure_check.api import check_bytes

from tests import synth
from tests.helpers import atoms_of_models, fixture, oracle_cif, oracle_pdb


class ValidFiles(unittest.TestCase):
    def test_single_pdb_is_valid(self):
        r = check_bytes(fixture('valid/single.pdb'))
        self.assertEqual(r['verdict'], 'valid')
        self.assertEqual(r['format'], 'pdb')
        self.assertEqual(r['problems'], [])
        self.assertEqual(r['problem_count'], 0)
        self.assertFalse(r['scan_stopped'])

    def test_single_cif_is_valid(self):
        r = check_bytes(fixture('valid/single.cif'))
        self.assertEqual((r['verdict'], r['format']), ('valid', 'mmcif'))

    def test_counts_of_the_made_up_structure(self):
        for name in ('valid/single.pdb', 'valid/single.cif'):
            c = check_bytes(fixture(name))['counts']
            self.assertEqual(c['models'], 1, name)
            self.assertEqual(c['atoms'], 65, name)
            self.assertEqual(c['atoms_per_model'], 65, name)
            self.assertEqual(c['hetero_atoms'], 18, name)
            self.assertEqual(c['heavy_atoms'], 63, name)
            self.assertEqual(c['elements'], {'C': 29, 'D': 1, 'FE': 1, 'H': 1, 'N': 15, 'O': 17, 'S': 1}, name)

    def test_models_are_counted(self):
        for name in ('valid/three_models.pdb', 'valid/three_models.cif'):
            c = check_bytes(fixture(name))['counts']
            self.assertEqual((c['models'], c['atoms'], c['atoms_per_model']), (3, 195, 65), name)
            self.assertEqual((c['hetero_atoms'], c['heavy_atoms']), (54, 189), name)

    def test_every_check_passes_for_a_valid_file(self):
        for name in ('valid/single.pdb', 'valid/single.cif', 'valid/three_models.pdb', 'valid/three_models.cif'):
            r = check_bytes(fixture(name))
            self.assertEqual(set(r['checks'].values()), {'passed'}, name)

    def test_the_atoms_are_what_the_naive_reader_reads(self):
        for name, oracle in (('valid/single.pdb', oracle_pdb), ('valid/three_models.pdb', oracle_pdb),
                             ('valid/anisou.pdb', oracle_pdb), ('valid/crlf.pdb', oracle_pdb),
                             ('valid/single.cif', oracle_cif), ('valid/three_models.cif', oracle_cif)):
            data = fixture(name)
            _, models = sc.read_bytes(data)
            self.assertEqual(atoms_of_models(models), oracle(data), name)

    def test_the_same_structure_in_both_formats_gives_the_same_atoms(self):
        _, a = sc.read_bytes(synth.pdb_text(3).encode())
        _, b = sc.read_bytes(synth.cif_text(3).encode())
        self.assertEqual(atoms_of_models(a), atoms_of_models(b))

    def test_coordinates_are_kept_as_whole_micro_angstrom(self):
        text = synth.pdb_text(with_conect=False).split('\n')
        i = next(k for k, line in enumerate(text) if line.startswith('ATOM'))
        text[i] = text[i][:30] + '  -0.001' + text[i][38:46] + '   0.000' + text[i][54:]
        _, models = sc.read_bytes('\n'.join(text).encode())
        a = models[0][0]
        self.assertEqual((a.x, a.z), (-1000, 0))
        self.assertIsInstance(a.x, int)

    def test_crlf_gives_the_same_content_as_lf(self):
        a = check_bytes(fixture('valid/single.pdb'))
        b = check_bytes(fixture('valid/crlf.pdb'))
        self.assertEqual(a['content_sha256'], b['content_sha256'])
        self.assertEqual(a['counts']['atoms'], b['counts']['atoms'])
        self.assertNotEqual(a['provenance']['input_sha256'], b['provenance']['input_sha256'])

    def test_anisou_records_are_accepted(self):
        r = check_bytes(fixture('valid/anisou.pdb'))
        self.assertEqual(r['verdict'], 'valid')
        self.assertEqual(r['counts']['atoms'], 65)

    def test_content_hash_depends_on_a_coordinate(self):
        text = synth.pdb_text(with_conect=False)
        other = text.replace('   2.300', '   2.301', 1)
        self.assertNotEqual(text, other)
        self.assertNotEqual(check_bytes(text.encode())['content_sha256'], check_bytes(other.encode())['content_sha256'])

    def test_a_file_without_a_final_line_ending_is_accepted(self):
        data = fixture('valid/single.pdb').rstrip(b'\n')
        self.assertEqual(check_bytes(data)['verdict'], 'valid')

    def test_alternate_locations_at_one_place_are_not_a_clash(self):
        text = synth.pdb_text(with_conect=False).split('\n')
        cb = [i for i, line in enumerate(text) if line.startswith('ATOM') and line[16] != ' ']
        self.assertEqual(len(cb), 2)
        text[cb[1]] = text[cb[1]][:30] + text[cb[0]][30:54] + text[cb[1]][54:]
        self.assertEqual(check_bytes('\n'.join(text).encode())['verdict'], 'valid')

    def test_two_hydrogens_at_one_place_are_not_a_clash(self):
        text = synth.pdb_text(with_conect=False).split('\n')
        h = next(i for i, line in enumerate(text) if line[76:78] == ' H')
        d = next(i for i, line in enumerate(text) if line[76:78] == ' D')
        text[d] = text[d][:30] + text[h][30:54] + text[d][54:]
        self.assertEqual(check_bytes('\n'.join(text).encode())['verdict'], 'valid')

    def test_an_atom_name_in_lower_case_is_accepted(self):
        r = check_bytes(fixture('hostile/pdb_atom_name_lower_case_is_accepted.pdb'))
        self.assertEqual(r['verdict'], 'valid')

    def test_models_with_rows_that_lack_a_label_sequence_number_are_compared(self):
        # a row of a ligand has no label_seq_id; here it also shares its chain with the residues, which once broke the comparison
        text = synth.cif_text(3).split('\n')
        out = [' '.join(line.split(' ')[:6] + ['A'] + line.split(' ')[7:]) if line.startswith('HETATM ') else line for line in text]
        r = check_bytes('\n'.join(out).encode())
        self.assertEqual((r['verdict'], r['counts']['models']), ('valid', 3))
        out[out.index(next(x for x in out if x.startswith('HETATM ') and x.endswith(' 3')))] = 'HETATM 9999 N N . HEM A . ? 1.0 1.0 1.0 1.00 1.00 101 A 3'
        self.assertEqual(check_bytes('\n'.join(out).encode())['problems'][0]['code'], 'models-differ')

    def test_unknown_occupancy_in_mmcif_is_accepted(self):
        self.assertEqual(check_bytes(fixture('hostile/cif_unknown_occupancy_is_accepted.cif'))['verdict'], 'valid')

    def test_a_cif_with_atom_site_as_single_items_is_accepted(self):
        r = check_bytes(fixture('hostile/cif_single_item_atom_site.cif'))
        self.assertEqual((r['verdict'], r['counts']['atoms']), ('valid', 1))


if __name__ == '__main__':
    unittest.main()
