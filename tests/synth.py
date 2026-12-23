"""
A small made-up structure and the two writers that turn it into PDB and mmCIF text, written here so that the tests need no
other package. Nothing in it is a real structure: the coordinates come from a helix formula and a seeded generator.
MIT licence.
"""
import math
import random

SEED = 20261223


def atoms_of(model_number=1, jitter=0.0):
    """
    The atoms of one model as a list of dicts. A peptide of ten residues along a helix, a heme-like group with an iron, a small
    ligand with a name that holds a prime, three waters, and two atoms with alternate locations. `jitter` moves every atom a
    little, for a second model.
    """
    rnd = random.Random(SEED + model_number)
    out = []

    def add(group, name, res, chain, seq, x, y, z, elem, alt='', ins='', occ=1.0, b=20.0, charge=''):
        j = lambda: (rnd.random() - 0.5) * jitter
        out.append(dict(group=group, name=name, res=res, chain=chain, seq=seq, x=round(x + j(), 3), y=round(y + j(), 3),
                        z=round(z + j(), 3), elem=elem, alt=alt, ins=ins, occ=occ, b=b, charge=charge))

    seqs = ['ALA', 'GLY', 'SER', 'CYS', 'ALA', 'LEU', 'GLY', 'SER', 'ALA', 'GLY']
    for i, res in enumerate(seqs):
        ang = math.radians(100 * i)
        cx, cy, cz = 2.3 * math.cos(ang), 2.3 * math.sin(ang), 1.5 * i
        tang = (-math.sin(ang), math.cos(ang))
        add('ATOM', 'N', res, 'A', i + 1, cx + 0.0, cy + 0.0, cz - 0.9, 'N', b=18.0 + i)
        add('ATOM', 'CA', res, 'A', i + 1, cx + 1.1 * tang[0], cy + 1.1 * tang[1], cz, 'C', b=18.5 + i)
        add('ATOM', 'C', res, 'A', i + 1, cx + 2.2 * tang[0], cy + 2.2 * tang[1], cz + 0.4, 'C', b=19.0 + i)
        add('ATOM', 'O', res, 'A', i + 1, cx + 3.1 * tang[0], cy + 3.1 * tang[1], cz + 1.3, 'O', b=19.5 + i)
        if res == 'CYS':
            add('ATOM', 'SG', res, 'A', i + 1, cx - 1.4 * math.cos(ang), cy - 1.4 * math.sin(ang), cz + 0.2, 'S', b=25.0)
        elif res == 'SER':
            add('ATOM', 'OG', res, 'A', i + 1, cx - 1.5 * math.cos(ang), cy - 1.5 * math.sin(ang), cz + 0.1, 'O', b=24.0)
        elif res == 'LEU':
            add('ATOM', 'CB', res, 'A', i + 1, cx - 1.5 * math.cos(ang), cy - 1.5 * math.sin(ang), cz + 0.1, 'C', alt='A', occ=0.6, b=26.0)
            add('ATOM', 'CB', res, 'A', i + 1, cx - 1.1 * math.cos(ang), cy - 1.1 * math.sin(ang), cz + 1.0, 'C', alt='B', occ=0.4, b=27.0)
    add('ATOM', 'H', 'ALA', 'A', 1, 0.0, 0.0, -1.9, 'H', b=18.0)
    add('ATOM', 'D', 'GLY', 'A', 2, 2.3 * math.cos(math.radians(100)) + 0.0, 2.3 * math.sin(math.radians(100)), 1.5 - 1.9, 'D', b=19.0)
    # a group with an iron and four nitrogens in a plane, 14 Angstrom from the helix axis
    ox, oy, oz = 14.0, 0.0, 6.0
    add('HETATM', 'FE', 'HEM', 'A', 101, ox, oy, oz, 'FE', b=30.0, charge='2+')
    for k, (dx, dy) in enumerate(((2.0, 0.0), (0.0, 2.0), (-2.0, 0.0), (0.0, -2.0))):
        add('HETATM', 'N%s' % 'ABCD'[k], 'HEM', 'A', 101, ox + dx, oy + dy, oz, 'N', b=31.0 + k)
    for k, (dx, dy) in enumerate(((2.9, 2.9), (-2.9, 2.9), (-2.9, -2.9), (2.9, -2.9))):
        add('HETATM', 'C%s' % 'ABCD'[k], 'HEM', 'A', 101, ox + dx, oy + dy, oz, 'C', b=33.0 + k)
    # a ligand whose atom names hold a prime
    lx, ly, lz = 14.0, 0.0, 9.5
    for k, name in enumerate(("C1'", "C2'", "O5'", "N1", "C6", "O2")):
        a = math.radians(60 * k)
        add('HETATM', name, 'LIG', 'A', 102, lx + 1.4 * math.cos(a), ly + 1.4 * math.sin(a), lz + 0.1 * k, name.strip("'12356")[:1] or 'C', b=40.0 + k)
    for k in range(3):
        add('HETATM', 'O', 'HOH', 'A', 201 + k, -7.0 - 1.1 * k, 5.0 + 2.2 * k, 3.0 - 1.7 * k, 'O', b=45.0 + k)
    return out


def _name_field(name, elem):
    if len(name) >= 4 or len(elem) == 2:
        return name.ljust(4)
    return (' ' + name).ljust(4)


def pdb_text(models=1, jitter=0.4, crlf=False, with_conect=True, with_anisou=False, header=True):
    """The structure as PDB text. With several models, each is the same atoms moved a little."""
    lines = []
    if header:
        lines.append('HEADER    MADE UP FOR THE TESTS                   01-JAN-26   0XXX')
        lines.append('REMARK   2 RESOLUTION.    2.00 ANGSTROMS.')
        lines.append('CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1')
    serial = 0
    heme_serials = {}
    for m in range(1, models + 1):
        if models > 1:
            lines.append('MODEL     %4d' % m)
        for a in atoms_of(m, jitter if m > 1 else 0.0):
            serial += 1
            if m == 1 and a['res'] == 'HEM':
                heme_serials[a['name']] = serial
            lines.append('%-6s%5d %s%s%3s %s%4d%s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s%2s' % (
                a['group'], serial, _name_field(a['name'], a['elem']), a['alt'] or ' ', a['res'], a['chain'], a['seq'],
                a['ins'] or ' ', a['x'], a['y'], a['z'], a['occ'], a['b'], a['elem'], a['charge']))
            if with_anisou:
                lines.append('ANISOU%5d %s%s%3s %s%4d%s %7d%7d%7d%7d%7d%7d      %2s%2s' % (
                    serial, _name_field(a['name'], a['elem']), a['alt'] or ' ', a['res'], a['chain'], a['seq'],
                    a['ins'] or ' ', 1000, 1100, 1200, 10, -20, 30, a['elem'], a['charge']))
            if a['name'] == 'O' and a['res'] == 'GLY' and a['seq'] == 10 and m == models:
                serial += 1
                lines.append('TER   %5d      %3s %s%4d' % (serial, a['res'], a['chain'], a['seq']))
        if models > 1:
            lines.append('ENDMDL')
    if with_conect:
        fe = heme_serials['FE']
        lines.append('CONECT%5d%5d%5d%5d%5d' % (fe, heme_serials['NA'], heme_serials['NB'], heme_serials['NC'], heme_serials['ND']))
        lines.append('CONECT%5d%5d' % (heme_serials['NA'], fe))
    lines.append('END')
    text = '\r\n'.join(lines) + '\r\n' if crlf else '\n'.join(lines) + '\n'
    return text


def cif_quote(v):
    v = str(v)
    if "'" in v:
        return '"%s"' % v
    return v


def cif_text(models=1, jitter=0.4, with_other_categories=True):
    """The structure as mmCIF text with an atom_site loop and some other categories around it."""
    out = ['data_MADEUP', '#', '_entry.id   MADEUP', '#']
    if with_other_categories:
        out += ['_struct.title', ';A structure made up for the tests; it is not real.', ';', '#',
                'loop_', '_cell.length_a', '_cell.length_b', '_cell.length_c', '50.000 50.000 50.000', '#',
                "_symmetry.space_group_name_H-M   'P 1'", '#']
    out += ['loop_', '_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol', '_atom_site.label_atom_id',
            '_atom_site.label_alt_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_seq_id',
            '_atom_site.pdbx_PDB_ins_code', '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z',
            '_atom_site.occupancy', '_atom_site.B_iso_or_equiv', '_atom_site.auth_seq_id', '_atom_site.auth_asym_id',
            '_atom_site.pdbx_PDB_model_num']
    serial = 0
    for m in range(1, models + 1):
        for a in atoms_of(m, jitter if m > 1 else 0.0):
            serial += 1
            lseq = a['seq'] if a['group'] == 'ATOM' else '.'
            out.append('%s %d %s %s %s %s %s %s %s %.3f %.3f %.3f %.2f %.2f %d %s %d' % (
                a['group'], serial, a['elem'], cif_quote(a['name']), a['alt'] or '.', a['res'], 'A' if a['group'] == 'ATOM' else 'B',
                lseq, a['ins'] or '?', a['x'], a['y'], a['z'], a['occ'], a['b'], a['seq'], a['chain'], m))
    out.append('#')
    return '\n'.join(out) + '\n'
