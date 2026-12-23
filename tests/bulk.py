"""Large made-up structures for the budget tests: atoms on a cubic lattice 1.6 Angstrom apart, so that none are too close."""

CHAINS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'
NAMES = ['N', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'CE', 'NZ', 'OXT']


def _coords(n):
    side = 47
    for i in range(n):
        yield (i % side) * 1.6, ((i // side) % side) * 1.6, (i // (side * side)) * 1.6


def _ident(i):
    """Chain, residue number and atom name of the i-th atom: ten atoms in a residue, 9999 residues in a chain."""
    res, k = divmod(i, 10)
    chain, seq = divmod(res, 9999)
    return CHAINS[chain], seq + 1, NAMES[k]


def pdb_bytes(n):
    lines = []
    for i, (x, y, z) in enumerate(_coords(n)):
        chain, seq, name = _ident(i)
        elem = name[0]
        lines.append('ATOM  %5d %s %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ' % (
            (i % 99999) + 1, (' ' + name).ljust(4), 'ALA', chain, seq, x, y, z, 1.0, 20.0, elem))
    lines.append('END')
    return ('\n'.join(lines) + '\n').encode()


def cif_bytes(n):
    out = ['data_BULK', 'loop_', '_atom_site.group_PDB', '_atom_site.id', '_atom_site.type_symbol', '_atom_site.label_atom_id',
           '_atom_site.label_alt_id', '_atom_site.label_comp_id', '_atom_site.label_asym_id', '_atom_site.label_seq_id',
           '_atom_site.pdbx_PDB_ins_code', '_atom_site.Cartn_x', '_atom_site.Cartn_y', '_atom_site.Cartn_z',
           '_atom_site.occupancy', '_atom_site.B_iso_or_equiv', '_atom_site.pdbx_PDB_model_num']
    for i, (x, y, z) in enumerate(_coords(n)):
        chain, seq, name = _ident(i)
        out.append('ATOM %d %s %s . ALA %s %d ? %.3f %.3f %.3f 1.00 20.00 1' % (i + 1, name[0], name, chain, seq, x, y, z))
    out.append('#')
    return ('\n'.join(out) + '\n').encode()
