"""
Writes the fixture files of the tests from the made-up structure in tests/synth.py: a few valid files, and one hostile file for
each way the readers can refuse a file, with the problem and the line each must report. Run it from the root of the repository:

    python scripts/make_fixtures.py

A test compares what this writes with the files in the repository, byte for byte, so the files cannot drift from the script.
Nothing here is a real structure. MIT licence.
"""
import json
import os
import random
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)

from tests import synth  # noqa: E402


def lines_of(text):
    return text.split('\n')[:-1] if text.endswith('\n') else text.split('\n')


def join(lines):
    return '\n'.join(lines) + '\n'


def put(line, a, b, text):
    """Replace columns a to b (counted from 1) of a line, padding the line first."""
    line = line.ljust(80)
    return line[:a - 1] + text.ljust(b - a + 1)[:b - a + 1] + line[b:]


def valid_files():
    return {
        'valid/single.pdb': synth.pdb_text().encode(),
        'valid/three_models.pdb': synth.pdb_text(3).encode(),
        'valid/crlf.pdb': synth.pdb_text(crlf=True).encode(),
        'valid/anisou.pdb': synth.pdb_text(with_anisou=True).encode(),
        'valid/single.cif': synth.cif_text().encode(),
        'valid/three_models.cif': synth.cif_text(3).encode(),
    }


def hostile_cases():
    """A list of (name, extension, bytes, format option, first problem code, its line)."""
    cases = []

    def add(name, ext, data, code, line, fmt=None):
        if isinstance(data, str):
            data = data.encode('ascii')
        cases.append((name, ext, data, fmt, code, line))

    P = lines_of(synth.pdb_text())           # the PDB lines; the first atom is line 4
    P3 = lines_of(synth.pdb_text(3))
    A = 4                                    # line of the first atom
    N_AT = sum(1 for x in P if x.startswith(('ATOM', 'HETATM')))
    first_het = next(i for i, x in enumerate(P) if x.startswith('HETATM')) + 1

    def edit(lines, n, fn):
        out = list(lines)
        out[n - 1] = fn(out[n - 1])
        return out

    # ---- PDB: coordinates
    for name, text, code in (
            ('pdb_nan_x', '     nan', 'bad-coordinate'), ('pdb_infinity', '     inf', 'bad-coordinate'),
            ('pdb_minus_infinity', '    -inf', 'bad-coordinate'), ('pdb_exponent_1e30', '   1e+30', 'bad-coordinate'),
            ('pdb_exponent_small', ' 1.0e+01', 'bad-coordinate'), ('pdb_text_abc', '     abc', 'bad-coordinate'),
            ('pdb_four_decimals', ' 12.3456', 'bad-coordinate'), ('pdb_no_decimals', '      12', 'bad-coordinate'),
            ('pdb_plus_sign', '  +1.000', 'bad-coordinate'), ('pdb_space_inside', ' 1 2.000', 'bad-coordinate'),
            ('pdb_comma_decimal', '  12,345', 'bad-coordinate'), ('pdb_blank_coordinate', '        ', 'bad-coordinate'),
            ('pdb_hex_coordinate', '  0x12AB', 'bad-coordinate')):
        add(name, 'pdb', join(edit(P, A, lambda l, t=text: put(l, 31, 38, t))), code, A)
    # ---- PDB: other fields
    for name, a, b, text, code in (
            ('pdb_serial_letters', 7, 11, '  a12', 'bad-serial'), ('pdb_serial_gap', 7, 11, ' 1 23', 'bad-serial'),
            ('pdb_serial_blank', 7, 11, '     ', 'bad-serial'), ('pdb_serial_negative', 7, 11, '   -1', 'bad-serial'),
            ('pdb_residue_number_gap', 23, 26, ' 1 2', 'bad-residue-number'), ('pdb_residue_number_letter', 23, 26, '   x', 'bad-residue-number'),
            ('pdb_residue_number_blank', 23, 26, '    ', 'bad-residue-number'),
            ('pdb_atom_name_empty', 13, 16, '    ', 'bad-atom-name'),
            ('pdb_alt_loc_symbol', 17, 17, '#', 'bad-alt-loc'),
            ('pdb_residue_name_blank', 18, 20, '   ', 'bad-residue-name'), ('pdb_residue_name_symbol', 18, 20, '@@@', 'bad-residue-name'),
            ('pdb_chain_symbol', 22, 22, '#', 'bad-chain-id'), ('pdb_insertion_symbol', 27, 27, '*', 'bad-insertion-code'),
            ('pdb_element_unknown', 77, 78, 'XX', 'bad-element'), ('pdb_element_lower_case', 77, 78, 'fe', 'bad-element'),
            ('pdb_element_left_justified', 77, 78, 'C ', 'bad-element'), ('pdb_element_blank', 77, 78, '  ', 'element-missing'),
            ('pdb_charge_symbol', 79, 80, '2*', 'bad-charge'), ('pdb_charge_plus_first', 79, 80, '+2', 'bad-charge'),
            ('pdb_occupancy_two', 55, 60, '  2.00', 'bad-occupancy'), ('pdb_occupancy_negative', 55, 60, ' -1.00', 'bad-occupancy'),
            ('pdb_occupancy_text', 55, 60, '   abc', 'bad-occupancy'), ('pdb_occupancy_one_decimal', 55, 60, '   1.0', 'bad-occupancy'),
            ('pdb_b_factor_nan', 61, 66, '   nan', 'bad-b-factor'), ('pdb_b_factor_exponent', 61, 66, '1.0e+1', 'bad-b-factor'),
            ('pdb_spacer_12', 12, 12, 'X', 'nonblank-spacer'), ('pdb_spacer_21', 21, 21, '4', 'nonblank-spacer'),
            ('pdb_spacer_28_30', 28, 30, 'abc', 'nonblank-spacer')):
        add(name, 'pdb', join(edit(P, A, lambda l, a=a, b=b, t=text: put(l, a, b, t))), code, A)
    add('pdb_element_missing_short_line', 'pdb', join(edit(P, A, lambda l: l.ljust(80)[:70].rstrip())), 'element-missing', A)
    add('pdb_atom_record_short', 'pdb', join(edit(P, A, lambda l: l[:40])), 'atom-record-short', A)
    add('pdb_atom_record_one_column_short', 'pdb', join(edit(P, A, lambda l: l[:53])), 'atom-record-short', A)
    add('pdb_line_of_81_characters', 'pdb', join(edit(P, A, lambda l: l[:80].ljust(80) + 'X')), 'line-too-long', A)
    add('pdb_coordinate_with_one_decimal', 'pdb', join(edit(P, A, lambda l: put(l, 31, 38, '    12.3'))), 'bad-coordinate', A)
    add('pdb_coordinate_with_two_decimals', 'pdb', join(edit(P, A, lambda l: put(l, 31, 38, '   12.34'))), 'bad-coordinate', A)
    add('pdb_occupancy_one_point_zero_one', 'pdb', join(edit(P, A, lambda l: put(l, 55, 60, '  1.01'))), 'bad-occupancy', A)
    add('pdb_largest_coordinates_are_accepted', 'pdb', join(edit(P, A, lambda l: put(put(l, 31, 38, '9999.999'), 39, 46, '-999.999'))), None, None)
    add('pdb_delete_byte', 'pdb', ('\n'.join(P[:9]) + '\n' + P[9][:20] + '\x7f' + P[9][21:] + '\n' + '\n'.join(P[10:]) + '\n').encode('latin-1'), 'not-text', 10)
    add('pdb_blank_lines_after_end_are_accepted', 'pdb', join(P + ['', '']), None, None)
    add('pdb_hetatm_record_short', 'pdb', join(edit(P, first_het, lambda l: l[:30])), 'atom-record-short', first_het)
    add('pdb_atom_name_lower_case_is_accepted', 'pdb', join(edit(P, A, lambda l: put(l, 13, 16, ' ca '))), None, None)
    # ---- PDB: the file as a whole
    add('pdb_truncated_no_end', 'pdb', join(P[:-1]), 'missing-end', len(P) - 1)
    add('pdb_truncated_mid_line', 'pdb', ('\n'.join(P[:30]) + '\n' + P[30][:41]), 'atom-record-short', 31)
    add('pdb_truncated_after_atoms', 'pdb', join(P[:A + N_AT - 1]), 'missing-end', A + N_AT - 1)
    ats = [x for x in P if x.startswith(('ATOM', 'HETATM'))]
    dup_at = A + N_AT + 1                     # the TER record sits among the atoms; the copy starts after the last line of atoms
    add('pdb_all_atoms_twice', 'pdb', join(P[:-1] + ats + ['END']), 'duplicate-atom', len(P))
    add('pdb_one_atom_twice', 'pdb', join(P[:A] + [P[A - 1]] + P[A:]), 'duplicate-atom', A + 1)
    add('pdb_empty', 'pdb', b'', 'empty-file', None)
    add('pdb_whitespace_only', 'pdb', b'  \n\n \n', 'empty-file', None)
    add('pdb_nul_byte', 'pdb', ('\n'.join(P[:9]) + '\n' + P[9][:20] + '\x00' + P[9][21:] + '\n' + '\n'.join(P[10:]) + '\n').encode('latin-1'), 'not-text', 10)
    rnd = random.Random(7)
    add('pdb_random_bytes', 'pdb', bytes(rnd.randrange(256) for _ in range(4000)), 'not-text', 1)
    add('pdb_non_ascii_remark', 'pdb', ('\n'.join(P[:1] + ['REMARK   2 caf\u00e9'] + P[2:]) + '\n').encode('utf-8'), 'not-text', 2)
    add('pdb_tab_in_atom_line', 'pdb', join(edit(P, A, lambda l: l[:30] + '\t' + l[31:])), 'bad-coordinate', A)
    add('pdb_line_too_long', 'pdb', join(edit(P, A, lambda l: l + ' ' * 3 + 'X' * 20)), 'line-too-long', A)
    add('pdb_blank_line_between_records', 'pdb', join(P[:10] + [''] + P[10:]), 'blank-line', 11)
    add('pdb_blank_line_first', 'pdb', join([''] + P), 'blank-line', 1)
    mixed = '\r\n'.join(P[:20]) + '\r\n' + '\n'.join(P[20:]) + '\n'
    add('pdb_mixed_line_endings', 'pdb', mixed, 'mixed-line-endings', 21)
    add('pdb_bare_carriage_return', 'pdb', ('\n'.join(P[:6]) + '\r' + '\n'.join(P[6:]) + '\n'), 'bare-carriage-return', 6)
    add('pdb_unknown_record', 'pdb', join(P[:1] + ['FOOBAR   something'] + P[2:]), 'unknown-record', 2)
    add('pdb_record_after_end', 'pdb', join(P + [P[A - 1]]), 'record-after-end', len(P) + 1)
    add('pdb_second_entry_after_end', 'pdb', join(P + P), 'record-after-end', len(P) + 1)
    add('pdb_blank_line_then_record_after_end', 'pdb', join(P + ['', P[A - 1]]), 'record-after-end', len(P) + 2)
    add('pdb_no_atoms', 'pdb', join(P[:3] + ['END']), 'no-atoms', None)
    add('pdb_only_remark', 'pdb', 'REMARK   1\nEND\n', 'no-atoms', None)
    # ---- PDB: models
    add('pdb_model_not_closed', 'pdb', join([x for i, x in enumerate(P3) if i != max(i for i, y in enumerate(P3) if y == 'ENDMDL')]), 'model-not-closed', None)
    ms = [i for i, x in enumerate(P3) if x.startswith('MODEL')]
    add('pdb_nested_model', 'pdb', join(P3[:ms[0] + 5] + ['MODEL        9'] + P3[ms[0] + 5:]), 'nested-model', ms[0] + 6)
    add('pdb_endmdl_without_model', 'pdb', join(P[:-1] + ['ENDMDL', 'END']), 'endmdl-without-model', len(P))
    add('pdb_atom_after_last_endmdl', 'pdb', join(P3[:-1] + [P3[ms[0] + 1]] + ['END']), 'atom-outside-model', len(P3))
    add('pdb_atoms_before_first_model', 'pdb', join(P3[:ms[0]] + [P3[ms[0] + 1]] + P3[ms[0]:]), 'atom-outside-model', ms[0] + 1)
    add('pdb_duplicate_model_number', 'pdb', join(edit(P3, ms[2] + 1, lambda l: 'MODEL        2')), 'duplicate-model-number', ms[2] + 1)
    add('pdb_bad_model_record', 'pdb', join(edit(P3, ms[1] + 1, lambda l: 'MODEL    abc')), 'bad-model-record', ms[1] + 1)
    add('pdb_model_zero', 'pdb', join(edit(P3, ms[1] + 1, lambda l: 'MODEL        0')), 'bad-model-record', ms[1] + 1)
    add('pdb_first_model_differs', 'pdb', join(edit(P3, ms[0] + 5, lambda l: put(l, 13, 16, ' XX '))), 'models-differ', None)
    add('pdb_ends_with_endmdl_is_accepted', 'pdb', join(P3[:max(i for i, x in enumerate(P3) if x == 'ENDMDL') + 1]), None, None)
    add('pdb_models_differ', 'pdb', join(edit(P3, ms[1] + 5, lambda l: put(l, 13, 16, ' XX '))), 'models-differ', None)
    add('pdb_model_with_fewer_atoms', 'pdb', join(P3[:ms[1] + 3] + P3[ms[1] + 4:]), 'models-differ', None)
    add('pdb_empty_model', 'pdb', join(P3[:ms[1] + 1] + ['ENDMDL'] + P3[ms[2]:]), 'no-atoms', None)
    # ---- PDB: other records
    add('pdb_conect_unknown_atom', 'pdb', join(P[:-1] + ['CONECT  999    1', 'END']), 'conect-unknown-atom', len(P))
    add('pdb_conect_bad_field', 'pdb', join(P[:-1] + ['CONECT    1   2x', 'END']), 'bad-conect', len(P))
    add('pdb_conect_left_justified', 'pdb', join(P[:-1] + ['CONECT1    2', 'END']), 'bad-conect', len(P))
    add('pdb_conect_no_serial', 'pdb', join(P[:-1] + ['CONECT', 'END']), 'bad-conect', len(P))
    add('pdb_conect_short_block', 'pdb', join(P[:-1] + ['CONECT    1   2', 'END']), 'bad-conect', len(P))
    PA = lines_of(synth.pdb_text(with_anisou=True))
    add('pdb_anisou_other_atom', 'pdb', join(edit(PA, A + 1, lambda l: put(l, 13, 16, ' XX '))), 'anisou-mismatch', A + 1)
    add('pdb_anisou_bad_numbers', 'pdb', join(edit(PA, A + 1, lambda l: put(l, 29, 35, '   abc'))), 'bad-anisou', A + 1)
    add('pdb_anisou_without_atom', 'pdb', join(P[:3] + [PA[A]] + P[3:]), 'anisou-mismatch', A)
    ter = next(i for i, x in enumerate(P) if x.startswith('TER')) + 1
    add('pdb_ter_bad_serial', 'pdb', join(edit(P, ter, lambda l: 'TER      abc')), 'bad-ter', ter)
    # ---- PDB: geometry
    def at(l, x, y, z):
        return put(put(put(l, 31, 38, '%8.3f' % x), 39, 46, '%8.3f' % y), 47, 54, '%8.3f' % z)
    first = P[A - 1]
    fx, fy, fz = float(first[30:38]), float(first[38:46]), float(first[46:54])
    add('pdb_atoms_too_close', 'pdb', join(edit(P, A + 1, lambda l: at(l, fx + 0.1, fy, fz))), 'atoms-too-close', A + 1)
    het = [i for i, x in enumerate(P) if x.startswith('HETATM') and ' LIG ' in x]
    q = list(P)
    for i in het:
        q[i] = at(q[i], 14.0, 0.0, 9.5)
    add('pdb_collapsed_ligand', 'pdb', join(q), 'atoms-too-close', het[1] + 1)
    q = [at(x, 1.0, 2.0, 3.0) if x.startswith(('ATOM', 'HETATM')) else x for x in P]
    add('pdb_all_atoms_in_one_place', 'pdb', join(q), 'atoms-too-close', A + 1)
    # ---- format
    add('unknown_format_text', 'txt', 'hello world\n', 'unknown-format', None)
    add('unknown_format_xyz', 'txt', '3\nwater\nO 0.0 0.0 0.0\nH 0.7 0.5 0.0\nH -0.7 0.5 0.0\n', 'unknown-format', None)
    add('unknown_format_json', 'txt', '{"atoms": []}\n', 'unknown-format', None)

    # ---- mmCIF
    C = lines_of(synth.cif_text())
    C3 = lines_of(synth.cif_text(3))
    hdr = next(i for i, x in enumerate(C) if x.startswith('_atom_site.group_PDB'))
    first_row = next(i for i, x in enumerate(C) if x.startswith(('ATOM ', 'HETATM '))) + 1   # line of the first atom row
    tags_end = first_row - 1                   # line of the last tag of the atom_site loop

    def cedit(lines, n, fn):
        return edit(lines, n, fn)

    def col(line, k, text):
        parts = line.split(' ')
        parts[k] = text
        return ' '.join(parts)

    # columns of a row: 0 group, 1 id, 2 element, 3 atom, 4 alt, 5 comp, 6 asym, 7 seq, 8 ins, 9 x, 10 y, 11 z, 12 occ, 13 B, 14 auth_seq, 15 auth_asym, 16 model
    for name, k, text, code in (
            ('cif_nan_x', 9, 'nan', 'bad-coordinate'), ('cif_unknown_y', 10, '?', 'bad-coordinate'), ('cif_inapplicable_z', 11, '.', 'bad-coordinate'),
            ('cif_quoted_x', 9, "'1.500'", 'bad-coordinate'), ('cif_exponent_x', 9, '1e+30', 'bad-coordinate'),
            ('cif_five_digits_x', 9, '12345.000', 'bad-coordinate'), ('cif_seven_decimals_x', 9, '1.1234567', 'bad-coordinate'),
            ('cif_infinity_x', 9, 'inf', 'bad-coordinate'), ('cif_uncertainty_x', 9, '1.500(3)', 'bad-coordinate'),
            ('cif_group_misspelt', 0, 'HETATOM', 'cif-bad-group'), ('cif_id_text', 1, 'abc', 'cif-bad-id'), ('cif_id_unknown', 1, '?', 'cif-bad-id'),
            ('cif_duplicate_id', 1, '1', 'cif-duplicate-id'), ('cif_element_unknown', 2, 'Xx', 'bad-element'), ('cif_element_unknown_mark', 2, '?', 'bad-element'),
            ('cif_atom_name_unknown', 3, '?', 'cif-bad-field'), ('cif_alt_two_letters', 4, 'AB', 'cif-bad-field'),
            ('cif_comp_unknown', 5, '.', 'cif-bad-field'), ('cif_asym_unknown', 6, '?', 'cif-bad-field'),
            ('cif_seq_text', 7, 'x', 'cif-bad-field'), ('cif_model_zero', 16, '0', 'cif-bad-model-number'), ('cif_model_text', 16, 'x', 'cif-bad-model-number'),
            ('cif_occupancy_two', 12, '2.00', 'bad-occupancy'), ('cif_occupancy_text', 12, 'abc', 'bad-occupancy'), ('cif_b_factor_text', 13, 'abc', 'bad-b-factor')):
        n = first_row + (1 if name == 'cif_duplicate_id' else 0)
        add(name, 'cif', join(cedit(C, n, lambda l, k=k, t=text: col(l, k, t))), code, n)
    add('cif_b_factor_10000', 'cif', join(cedit(C, first_row, lambda l: col(l, 13, '10000.00'))), 'bad-b-factor', first_row)
    add('cif_b_factor_9999_99_is_accepted', 'cif', join(cedit(C, first_row, lambda l: col(l, 13, '9999.99'))), None, None)
    add('cif_group_anisou', 'cif', join(cedit(C, first_row, lambda l: col(l, 0, 'ANISOU'))), 'cif-bad-group', first_row)
    add('cif_quoted_group_and_element_are_accepted', 'cif', join(cedit(C, first_row, lambda l: col(col(l, 0, '"ATOM"'), 2, "'N'"))), None, None)
    add('cif_empty_quoted_atom_name', 'cif', join(cedit(C, first_row, lambda l: col(l, 3, "''"))), 'cif-bad-field', first_row)
    add('cif_large_coordinates_are_accepted', 'cif', join(cedit(C, first_row, lambda l: col(col(l, 9, '7000.000'), 10, '-9999.999999'))), None, None)
    add('cif_unknown_occupancy_is_accepted', 'cif', join(cedit(C, first_row, lambda l: col(l, 12, '?'))), None, None)
    add('cif_duplicate_atom_other_id', 'cif', join(C[:first_row] + [col(C[first_row - 1], 1, '9999')] + C[first_row:]), 'duplicate-atom', first_row + 1)
    row = C[first_row - 1].split(' ')
    fx, fy, fz = float(row[9]), float(row[10]), float(row[11])
    add('cif_atoms_too_close', 'cif', join(cedit(C, first_row + 1, lambda l: col(col(col(l, 9, '%.3f' % (fx + 0.1)), 10, '%.3f' % fy), 11, '%.3f' % fz))), 'atoms-too-close', first_row + 1)
    add('cif_models_differ', 'cif', join(cedit(C3, first_row + 80, lambda l: col(l, 3, 'XX'))), 'models-differ', None)
    # ---- mmCIF syntax
    add('cif_no_atom_site', 'cif', join(C[:hdr - 1] + ['#']), 'cif-no-atom-site', None)
    add('cif_missing_column_z', 'cif', join(cedit(C, hdr + 1 + 11, lambda l: '_atom_site.Cartn_zz')), 'cif-missing-column', None)
    add('cif_missing_column_id', 'cif', join(cedit(C, hdr + 1 + 1, lambda l: '_atom_site.idx')), 'cif-missing-column', None)
    add('cif_two_data_blocks', 'cif', join(C + ['data_SECOND', '_entry.id SECOND']), 'cif-multiple-data-blocks', len(C) + 1)
    add('cif_save_frame', 'cif', join(C[:4] + ['save_frame'] + C[4:]), 'cif-reserved-word', 5)
    add('cif_global', 'cif', join(C[:4] + ['global_'] + C[4:]), 'cif-reserved-word', 5)
    add('cif_dollar_reference', 'cif', join(C[:4] + ['_x.y $frame'] + C[4:]), 'cif-reserved-word', 5)
    add('cif_unterminated_quote', 'cif', join(C[:4] + ["_symmetry.name 'P 1"] + C[4:]), 'cif-unterminated-quote', 5)
    add('cif_unterminated_text_field', 'cif', join([x for x in C if x != ';']), 'cif-unterminated-text-field', 6)
    add('cif_tag_without_value', 'cif', join(C[:3] + ['_entry.other', '_entry.third value'] + C[3:]), 'cif-tag-without-value', 4)
    add('cif_tag_at_end_without_value', 'cif', join(C + ['_last.tag']), 'cif-tag-without-value', len(C) + 1)
    add('cif_loop_without_tags', 'cif', join(C[:3] + ['loop_', '1 2 3'] + C[3:]), 'cif-loop-without-tags', 4)
    add('cif_loop_without_values', 'cif', join(C + ['loop_', '_foo.bar']), 'cif-loop-without-values', len(C) + 1)
    add('cif_loop_ragged', 'cif', join(cedit(C, first_row + 3, lambda l: ' '.join(l.split(' ')[:-1]))), 'cif-loop-ragged', hdr - 0)
    add('cif_loop_one_value_too_many', 'cif', join(cedit(C, first_row + 3, lambda l: l + ' extra')), 'cif-loop-ragged', hdr - 0)
    add('cif_duplicate_tag', 'cif', join(C[:3] + ['_entry.id   AGAIN'] + C[3:]), 'cif-duplicate-tag', 4)
    add('cif_duplicate_tag_other_case', 'cif', join(C[:3] + ['_ENTRY.ID   AGAIN'] + C[3:]), 'cif-duplicate-tag', 4)
    add('cif_tag_without_category', 'cif', join(C[:3] + ['_nodot value'] + C[3:]), 'cif-bad-tag', 4)
    add('cif_closing_bracket', 'cif', join(C[:3] + ['_x.y ]'] + C[3:]), 'cif-reserved-word', 4)
    add('cif_atom_site_as_loop_and_item', 'cif', join(C[:-1] + ['_atom_site.extra 1', '#']), 'cif-mixed-loop', None)
    add('cif_line_of_10000_characters_is_accepted', 'cif', join(C[:3] + ['# ' + 'x' * 9998] + C[3:]), None, None)
    add('cif_upper_case_keywords_are_accepted', 'cif', join(['DATA_MADEUP'] + [x.replace('loop_', 'LOOP_') for x in C[1:]]), None, None)
    add('cif_first_model_differs', 'cif', join(cedit(C3, first_row, lambda l: col(l, 3, 'XX'))), 'models-differ', None)
    add('cif_stray_value', 'cif', join(C[:3] + ['stray'] + C[3:]), 'cif-stray-value', 4)
    add('cif_mixed_loop', 'cif', join(cedit(C, hdr + 1 + 1, lambda l: l) [:hdr + 1] + ['_foo.bar'] + C[hdr + 1:]), 'cif-mixed-loop', None)
    add('cif_truncated_mid_row', 'cif', '\n'.join(C[:first_row + 4]) + '\n' + C[first_row + 4][:25], 'cif-loop-ragged', None)
    add('cif_empty', 'cif', b'', 'empty-file', None)
    add('cif_nul_byte', 'cif', ('\n'.join(C[:7]) + '\n' + C[7][:5] + '\x00' + C[7][6:] + '\n' + '\n'.join(C[8:]) + '\n').encode('latin-1'), 'not-text', 8)
    add('cif_non_ascii_title', 'cif', ('\n'.join(C[:4] + ['_x.title "caf\u00e9"'] + C[4:]) + '\n').encode('utf-8'), 'not-text', 5)
    add('cif_line_too_long', 'cif', join(C[:3] + ['# ' + 'x' * 9999] + C[3:]), 'line-too-long', 4)
    add('cif_text_before_data', 'cif', join(['# a comment', 'hello'] + C), 'cif-text-before-data', 2, fmt='mmcif')
    add('cif_only_comment_forced', 'cif', '# nothing here\n', 'cif-no-data-block', None, fmt='mmcif')
    add('cif_mixed_line_endings', 'cif', '\r\n'.join(C[:20]) + '\r\n' + '\n'.join(C[20:]) + '\n', 'mixed-line-endings', 21)
    add('cif_single_item_atom_site', 'cif', 'data_X\n_atom_site.group_PDB ATOM\n_atom_site.id 1\n_atom_site.type_symbol C\n_atom_site.label_atom_id CA\n_atom_site.label_comp_id ALA\n_atom_site.label_asym_id A\n_atom_site.Cartn_x 1.0\n_atom_site.Cartn_y 2.0\n_atom_site.Cartn_z 3.0\n', None, None)
    # a PDB file forced to be read as mmCIF, and the other way round
    add('pdb_forced_as_mmcif', 'pdb', join(P), 'cif-text-before-data', 1, fmt='mmcif')
    add('cif_forced_as_pdb', 'cif', join(C), 'unknown-record', 1, fmt='pdb')
    return cases


def build():
    """Everything this script writes, as a dict of relative path to bytes."""
    files = dict(valid_files())
    expected = {}
    for name, ext, data, fmt, code, line in hostile_cases():
        path = 'hostile/%s.%s' % (name, ext)
        files[path] = data
        expected[path] = {'format': fmt, 'code': code, 'line': line}
    files['hostile/expected.json'] = (json.dumps(expected, sort_keys=True, indent=1) + '\n').encode('ascii')
    return files


def main():
    out = os.path.join(ROOT, 'tests', 'fixtures')
    files = build()
    hostile = os.path.join(out, 'hostile')
    if os.path.isdir(hostile):
        for name in os.listdir(hostile):          # the hostile folder holds only what this script writes
            os.remove(os.path.join(hostile, name))
    for path in sorted(files):
        full = os.path.join(out, path)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        with open(full, 'wb') as f:
            f.write(files[path])
    print('wrote %d files to tests/fixtures' % len(files))


if __name__ == '__main__':
    main()
