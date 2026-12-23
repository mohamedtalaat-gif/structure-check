"""
The reader of PDB files. It reads every record of the format by its columns and refuses anything that does not fit; it
never repairs, guesses a column or skips a record. The patterns come from rules.py. MIT licence.
"""
import re

from .atom import Atom, to_micro
from .report import Stop
from .rules import ELEMENTS, FIXED, PDB_FIELDS, PDB_OTHER, PDB_RECORDS, PDB_SPACERS

_FIELD = {name: re.compile(spec['pattern']) for name, spec in PDB_FIELDS.items()}
_MODEL_NUMBER = re.compile(PDB_OTHER['model_number']['pattern'])
_CONECT = re.compile(PDB_OTHER['conect_field']['pattern'])
_ANISOU = re.compile(PDB_OTHER['anisou_u']['pattern'])
_TER_SERIAL = re.compile(PDB_OTHER['ter_serial']['pattern'])
_ELEMENTS = frozenset(e.upper() for e in ELEMENTS)
_RECORDS = frozenset(PDB_RECORDS)
_ATOM_NAMES = ('ATOM  ', 'HETATM')
_LIMIT = FIXED['pdb_line_chars']


def _cols(field):
    a, b = PDB_FIELDS[field]['columns']
    return '%d-%d' % (a, b) if a != b else str(a)


def _atom(line, ln, model, add):
    """One ATOM or HETATM record. Returns an Atom, or None after adding every problem found in the record."""
    if len(line.rstrip()) < 54:
        add('atom-record-short', ln, columns='1-54', value=line)
        return None
    s = line if len(line) == _LIMIT else line.ljust(_LIMIT)
    bad = False
    for a, b in PDB_SPACERS:
        if s[a - 1:b].strip(' ') != '':
            add('nonblank-spacer', ln, columns=str(a) if a == b else '%d-%d' % (a, b), value=s[a - 1:b])
            bad = True

    t = s[6:11]
    if not _FIELD['serial'].fullmatch(t):
        add('bad-serial', ln, 'serial', _cols('serial'), t)
        bad = True
    name = s[12:16]
    if not _FIELD['name'].fullmatch(name) or not name.strip():
        add('bad-atom-name', ln, 'name', _cols('name'), name)
        bad = True
    alt = s[16]
    if not _FIELD['alt_loc'].fullmatch(alt):
        add('bad-alt-loc', ln, 'alt_loc', _cols('alt_loc'), alt)
        bad = True
    res = s[17:20]
    if not _FIELD['res_name'].fullmatch(res):
        add('bad-residue-name', ln, 'res_name', _cols('res_name'), res)
        bad = True
    chain = s[21]
    if not _FIELD['chain'].fullmatch(chain):
        add('bad-chain-id', ln, 'chain', _cols('chain'), chain)
        bad = True
    seq = s[22:26]
    if not _FIELD['res_seq'].fullmatch(seq):
        add('bad-residue-number', ln, 'res_seq', _cols('res_seq'), seq)
        bad = True
    ins = s[26]
    if not _FIELD['ins_code'].fullmatch(ins):
        add('bad-insertion-code', ln, 'ins_code', _cols('ins_code'), ins)
        bad = True

    xyz = []
    for f, a, b in (('x', 30, 38), ('y', 38, 46), ('z', 46, 54)):
        t = s[a:b]
        if _FIELD[f].fullmatch(t):
            xyz.append(to_micro(t))
        else:
            add('bad-coordinate', ln, f, _cols(f), t)
            bad = True

    occ = None
    t = s[54:60]
    if t.strip(' ') != '':
        if _FIELD['occupancy'].fullmatch(t) and 0 <= float(t) <= 1:
            occ = float(t)
        else:
            add('bad-occupancy', ln, 'occupancy', _cols('occupancy'), t)
            bad = True
    bf = None
    t = s[60:66]
    if t.strip(' ') != '':
        if _FIELD['b_factor'].fullmatch(t):
            bf = float(t)
        else:
            add('bad-b-factor', ln, 'b_factor', _cols('b_factor'), t)
            bad = True

    t = s[76:78]
    elem = ''
    if t.strip(' ') == '':
        add('element-missing', ln, 'element', _cols('element'), t)
        bad = True
    elif _FIELD['element'].fullmatch(t) and t.strip() in _ELEMENTS:
        elem = t.strip()
    else:
        add('bad-element', ln, 'element', _cols('element'), t)
        bad = True
    t = s[78:80]
    if t.strip(' ') != '' and not _FIELD['charge'].fullmatch(t):
        add('bad-charge', ln, 'charge', _cols('charge'), t)
        bad = True

    if bad:
        return None
    key = (chain, int(seq), ins.strip(), name.strip(), alt.strip())
    return Atom(model, ln, line[:6].strip(), int(s[6:11]), key, alt.strip(), res.strip(), elem,
                xyz[0], xyz[1], xyz[2], occ, bf)


def _identity(s):
    """What an ANISOU record must repeat from the atom record before it: serial, name, alt, residue, chain, number, icode."""
    return (s[6:11], s[12:16], s[16], s[17:20], s[21], s[22:26], s[26])


def scan(lines, ctx):
    """
    Read the records of a PDB file. `lines` is the list of lines without line endings and `ctx` carries `add` (to add a
    problem), `limits` and `ran` (the checks run to the end). Returns the list of models, each a list of Atom, and the
    number of lines. Later checks (identity, models, distances) are run by the caller on what is returned.
    """
    add = ctx.add
    models = []                 # closed or implicit models, in file order
    current = None              # atoms of the open model
    in_model = False
    has_models = False          # a MODEL record has been seen
    model_numbers = set()
    implicit = []               # atoms met before any MODEL record
    implicit_line = None
    blank_start = None
    last_record = None
    seen_end = False
    prev_atom_id = None
    model_no = 1
    serials = set()
    conect = []                 # (line, serial)
    atoms_total = 0
    max_atoms = ctx.limits['max_atoms']

    for i, line in enumerate(lines):
        ln = i + 1
        if len(line) > _LIMIT and len(line.rstrip(' ')) > _LIMIT:
            add('line-too-long', ln, value=line)
            continue
        if line.strip(' ') == '':
            if blank_start is None:
                blank_start = ln
            continue
        if blank_start is not None:
            if not seen_end:
                add('blank-line', blank_start)
            blank_start = None
        name6 = line[:6]
        if name6 in _ATOM_NAMES:
            rec = name6.rstrip()
        else:
            rec = name6.rstrip(' ')
            if rec not in _RECORDS:
                add('unknown-record', ln, columns='1-6', value=name6)
                continue
        if seen_end:
            add('record-after-end', ln, value=rec)
            continue
        last_record = rec
        if rec == 'END':
            seen_end = True
        if rec not in ('ATOM', 'HETATM', 'ANISOU'):
            prev_atom_id = None

        if rec in ('ATOM', 'HETATM'):
            atoms_total += 1
            if atoms_total > max_atoms:
                add('too-many-atoms', ln, value=str(max_atoms))
                raise Stop()
            if in_model:
                a = _atom(line, ln, model_no, add)
            else:
                a = _atom(line, ln, 1, add)
            prev_atom_id = _identity(line.ljust(_LIMIT)) if len(line.rstrip()) >= 54 else None
            if a is not None:
                serials.add(a.serial)
                if in_model:
                    current.append(a)
                else:
                    if has_models:
                        add('atom-outside-model', ln)
                    else:
                        if implicit_line is None:
                            implicit_line = ln
                        implicit.append(a)
        elif rec == 'ANISOU':
            s = line.ljust(_LIMIT)
            ok = _ANISOU.fullmatch(s[28:70]) is not None
            if not ok:
                add('bad-anisou', ln, columns='29-70', value=s[28:70])
            if prev_atom_id is None or _identity(s) != prev_atom_id:
                add('anisou-mismatch', ln)
        elif rec == 'TER':
            t = line.ljust(11)[6:11]
            if t.strip(' ') != '' and not _TER_SERIAL.fullmatch(t):
                add('bad-ter', ln, 'serial', '7-11', t)
        elif rec == 'MODEL':
            t = line.ljust(14)
            num = None
            if t[6:10].strip(' ') != '' or not _MODEL_NUMBER.fullmatch(t[10:14]) or int(t[10:14]) < 1:
                add('bad-model-record', ln, columns='11-14', value=line[6:14])
            else:
                num = int(t[10:14])
            if in_model:
                add('nested-model', ln)
                if current is not None and not any(m is current for m in models):
                    models.append(current)
            if implicit and not has_models:
                add('atom-outside-model', implicit_line)
                implicit = []
            has_models = True
            if num is not None:
                if num in model_numbers:
                    add('duplicate-model-number', ln, value=str(num))
                model_numbers.add(num)
            model_no = num if num is not None else 0
            current = []
            in_model = True
        elif rec == 'ENDMDL':
            if not in_model:
                add('endmdl-without-model', ln)
            else:
                models.append(current)
                current = None
                in_model = False
        elif rec == 'CONECT':
            s = line.rstrip(' ')
            bad = len(s) < 11 or s[6:11].strip(' ') == ''
            if not bad:
                for a in range(6, len(s), 5):
                    block = s[a:a + 5]
                    if block.strip(' ') == '':
                        continue
                    if len(block) != 5 or not _CONECT.fullmatch(block):
                        bad = True
                        break
            if bad:
                add('bad-conect', ln, columns='7-61', value=line[6:])
            else:
                for a in range(6, len(s), 5):
                    block = s[a:a + 5]
                    if block.strip(' ') != '':
                        conect.append((ln, int(block)))

    if in_model:
        add('model-not-closed', len(lines))
        if current is not None:
            models.append(current)
    if implicit and not has_models:
        models.append(implicit)
    if last_record is not None and last_record not in ('END', 'ENDMDL'):
        add('missing-end', len(lines), value=last_record)

    ctx.ran.update(('lines', 'records', 'fields'))
    if ctx.problems.count == 0:
        for ln, serial in conect:
            if serial not in serials:
                add('conect-unknown-atom', ln, value=str(serial))
        ctx.ran.add('connections')
    return models
