"""
Helpers of the tests: paths, a naive reader of each format that is written independently of the package, and exact text
transformations of a valid file. The naive readers know only the fixtures' own layout; they exist so that a test can say what
the atoms of a file are without using the code that is being tested. MIT licence.
"""
import json
import os
import re
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
FIX = os.path.join(HERE, 'fixtures')


def fixture(path):
    with open(os.path.join(FIX, path), 'rb') as f:
        return f.read()


def micro(text):
    """A decimal text as whole micro-Angstrom, through Decimal, so that no float is involved."""
    return int(Decimal(text.strip()) * 1000000)


def oracle_pdb(data):
    """The atoms of a PDB text as a list (one per model) of sorted (element, x, y, z) in micro-Angstrom."""
    models = [[]]
    in_model = False
    for line in data.decode('ascii').splitlines():
        if line.startswith('MODEL'):
            if in_model or models[-1]:
                models.append([])
            in_model = True
        elif line.startswith(('ATOM  ', 'HETATM')):
            models[-1].append((line[76:78].strip().upper(), micro(line[30:38]), micro(line[38:46]), micro(line[46:54])))
    return [sorted(m) for m in models if m]


_TOKEN = re.compile(r"""\#[^\n]*|'[^\n]*?'(?=\s|$)|"[^\n]*?"(?=\s|$)|\S+""")


def _cif_tokens(text):
    """(token, quoted) of a CIF text without text fields: comments dropped, quotes removed."""
    for line in text.splitlines():
        pos = 0
        for m in _TOKEN.finditer(line):
            t = m.group(0)
            if t.startswith('#') and (m.start() == 0 or line[m.start() - 1] in ' \t'):
                break
            if len(t) >= 2 and t[0] in '\'"' and t[-1] == t[0]:
                yield t[1:-1], True
            else:
                yield t, False


def oracle_cif(data):
    """The atoms of an mmCIF text whose atom_site is a loop, from a token stream; same result shape as oracle_pdb."""
    toks = list(_cif_tokens(data.decode('ascii')))
    models = {}
    i = 0
    while i < len(toks):
        t, q = toks[i]
        if not q and t.lower() == 'loop_':
            i += 1
            tags = []
            while i < len(toks) and not toks[i][1] and toks[i][0].startswith('_'):
                tags.append(toks[i][0].lower())
                i += 1
            vals = []
            while i < len(toks) and (toks[i][1] or not (toks[i][0].startswith('_') or toks[i][0].lower() == 'loop_'
                                                        or toks[i][0].lower().startswith('data_'))):
                vals.append(toks[i][0])
                i += 1
            if tags and tags[0].startswith('_atom_site.'):
                col = {t: k for k, t in enumerate(tags)}
                for r in range(0, len(vals), len(tags)):
                    row = vals[r:r + len(tags)]
                    m = int(row[col['_atom_site.pdbx_pdb_model_num']]) if '_atom_site.pdbx_pdb_model_num' in col else 1
                    models.setdefault(m, []).append((row[col['_atom_site.type_symbol']].upper(), micro(row[col['_atom_site.cartn_x']]),
                                                     micro(row[col['_atom_site.cartn_y']]), micro(row[col['_atom_site.cartn_z']])))
        else:
            i += 1
    return [sorted(m) for m in models.values()]          # the models in the order of their first row, as the file lists them


def atoms_of_models(models):
    """What the package returns, as the same shape the oracles return."""
    return [sorted((a.element, a.x, a.y, a.z) for a in m) for m in models]


def digest_atoms(models):
    """The SHA-256 that scripts/make_reference_values.py stores."""
    import hashlib
    h = hashlib.sha256()
    for m in models:
        for line in sorted('%s %d %d %d' % a for a in m):
            h.update((line + '\n').encode())
        h.update(b'--\n')
    return h.hexdigest()


def move_pdb(text, fn):
    """Apply fn(x, y, z) -> (x, y, z) on exact integer micro-Angstrom to every ATOM and HETATM line of PDB text."""
    out = []
    for line in text.split('\n'):
        if line.startswith(('ATOM  ', 'HETATM')):
            x, y, z = fn(micro(line[30:38]), micro(line[38:46]), micro(line[46:54]))
            line = line[:30] + _three(x) + _three(y) + _three(z) + line[54:]
        out.append(line)
    return '\n'.join(out)


def _three(v):
    """Micro-Angstrom, a multiple of 1000, as an 8 column field with three decimals."""
    assert v % 1000 == 0
    sign = '-' if v < 0 else ''
    v = abs(v) // 1000
    return ('%s%d.%03d' % (sign, v // 1000, v % 1000)).rjust(8)


def move_cif(text, fn):
    """The same for mmCIF text from tests.synth, where the columns are separated by single blanks."""
    out = []
    for line in text.split('\n'):
        if line.startswith(('ATOM ', 'HETATM ')):
            p = line.split(' ')
            x, y, z = fn(micro(p[9]), micro(p[10]), micro(p[11]))
            p[9], p[10], p[11] = _three(x).strip(), _three(y).strip(), _three(z).strip()
            line = ' '.join(p)
        out.append(line)
    return '\n'.join(out)


def expected():
    with open(os.path.join(FIX, 'hostile', 'expected.json')) as f:
        return json.load(f)
