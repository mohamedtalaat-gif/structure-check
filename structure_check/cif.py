"""
The reader of mmCIF files. A strict tokenizer for the syntax of the format (comments, quoted values, text fields, data
blocks, loops, items) and a reader of the atom_site category. Anything that does not fit is refused; nothing is
repaired. The patterns come from rules.py. MIT licence.
"""
import re

from .atom import Atom, to_micro
from .report import Stop
from .rules import CIF_ATOM_SITE, CIF_NUMBER, ELEMENTS, FIXED

_TOKEN = re.compile(
    r"""[ \t]*(?:(#.*)|'((?:[^']|'(?![ \t]|$))*)'(?=[ \t]|$)|"((?:[^"]|"(?![ \t]|$))*)"(?=[ \t]|$)|([^ \t]+))""")
_TAG = re.compile(r'_[^.\s]+\.\S+')
_NUMBER = re.compile(CIF_NUMBER)
_ID = re.compile(CIF_ATOM_SITE['id_pattern'])
_MODEL = re.compile(CIF_ATOM_SITE['model_pattern'])
_OCC = re.compile(CIF_ATOM_SITE['occupancy_pattern'])
_BFAC = re.compile(CIF_ATOM_SITE['b_factor_pattern'])
_TEXT = re.compile(CIF_ATOM_SITE['text_pattern'])
_SEQ = re.compile('-?[0-9]{1,9}')
_CODE = re.compile('[A-Za-z0-9]')
_ELEMENTS = frozenset(e.upper() for e in ELEMENTS)
_LIMIT = FIXED['cif_line_chars']
_MAXC = FIXED['coordinate_abs_max_um']
_UNKNOWN = ('?', '.')


class Quoted(str):
    """A value that was written in quotes or as a text field: it is a string even when it looks like a number."""
    __slots__ = ()


def _tokens(lines, add):
    """
    Yield (kind, value, line) with kind one of 'data', 'loop', 'tag', 'val'. A quoted value or a text field is a Quoted
    string. Problems of syntax are added and the scan goes on with the next line, except in a text field.
    """
    text = None          # lines of the open text field
    text_line = 0
    for i, line in enumerate(lines):
        ln = i + 1
        if len(line) > _LIMIT:
            add('line-too-long', ln, value=line)
            continue
        if text is not None:
            if line.startswith(';'):
                yield 'val', Quoted('\n'.join(text)), text_line
                text = None
                line = line[1:]
                if line.strip(' \t') == '':
                    continue
            else:
                text.append(line)
                continue
        elif line.startswith(';'):
            text = [line[1:]]
            text_line = ln
            continue
        if "'" not in line and '"' not in line and '#' not in line:
            toks = line.split()
        else:
            toks = []
            pos = 0
            while True:
                m = _TOKEN.match(line, pos)
                if not m:
                    break
                pos = m.end()
                if m.group(1) is not None:
                    break
                if m.group(2) is not None:
                    toks.append(Quoted(m.group(2)))
                elif m.group(3) is not None:
                    toks.append(Quoted(m.group(3)))
                else:
                    t = m.group(4)
                    if t[0] in '\'"':
                        add('cif-unterminated-quote', ln, value=line)
                        toks = []
                        break
                    toks.append(t)
        for t in toks:
            if isinstance(t, Quoted):
                yield 'val', t, ln
                continue
            c = t[0]
            if c == '_':
                yield 'tag', t, ln
            elif c in '$[]':
                add('cif-reserved-word', ln, value=t)
            else:
                low = t[:5].lower()
                if low == 'data_':
                    yield 'data', t, ln
                elif t.lower() == 'loop_':
                    yield 'loop', t, ln
                elif t.lower() in ('save_', 'global_', 'stop_') or low == 'save_':
                    add('cif-reserved-word', ln, value=t)
                else:
                    yield 'val', t, ln
    if text is not None:
        add('cif-unterminated-text-field', text_line)


def scan(lines, ctx):
    """
    Read the syntax of an mmCIF file and return the columns of its atom_site category as a dict of lower case item name
    to list of values, with the line of each row, or None when there is no usable table.
    """
    add = ctx.add
    seen_tags = set()
    blocks = 0
    pending = None          # (tag, line) of an item waiting for its value
    loop = None             # dict while a loop is open
    site = None             # (columns, row_lines) from a loop or from items
    site_items = {}         # items of atom_site written outside a loop
    site_loop = False

    def finish_loop():
        nonlocal loop, site, site_loop
        lp = loop
        loop = None
        if lp is None:
            return
        n = len(lp['tags'])
        if n == 0:
            add('cif-loop-without-tags', lp['line'])
            return
        if lp['count'] == 0:
            add('cif-loop-without-values', lp['line'])
            return
        if lp['site']:
            others = [t for t in lp['tags'] if not t.startswith('_atom_site.')]
            if others:
                add('cif-mixed-loop', lp['line'], value=others[0])
                return
        if lp['count'] % n:
            add('cif-loop-ragged', lp['line'], value='%d values, %d tags' % (lp['count'], n))
            return
        if lp['site']:
            cols = {}
            for k, t in enumerate(lp['tags']):
                cols[t[len('_atom_site.'):]] = lp['values'][k::n]
            site = (cols, lp['rows'])
            site_loop = True

    for kind, value, ln in _tokens(lines, add):
        if blocks == 0 and kind != 'data':
            add('cif-text-before-data', ln, value=value)
            break
        if kind == 'data':
            finish_loop()
            if pending is not None:
                add('cif-tag-without-value', pending[1], value=pending[0])
                pending = None
            blocks += 1
            if blocks > 1:
                add('cif-multiple-data-blocks', ln)
                break
            continue
        if kind == 'loop':
            finish_loop()
            if pending is not None:
                add('cif-tag-without-value', pending[1], value=pending[0])
                pending = None
            loop = {'tags': [], 'count': 0, 'values': [], 'rows': [], 'line': ln, 'site': False, 'phase': 'tags'}
            continue
        if kind == 'tag':
            if not _TAG.fullmatch(value):
                add('cif-bad-tag', ln, value=value)
                continue
            low = value.lower()
            if low in seen_tags:
                add('cif-duplicate-tag', ln, value=value)
            seen_tags.add(low)
            if loop is not None and loop['phase'] == 'tags':
                loop['tags'].append(low)
                if low.startswith('_atom_site.'):
                    loop['site'] = True
                continue
            finish_loop()
            if pending is not None:
                add('cif-tag-without-value', pending[1], value=pending[0])
            pending = (low, ln)
            continue
        # a value
        if loop is not None:
            if loop['phase'] == 'tags':
                loop['phase'] = 'values'
                n = len(loop['tags'])
            else:
                n = len(loop['tags'])
            if n and loop['site']:
                if loop['count'] % n == 0:
                    loop['rows'].append(ln)
                loop['values'].append(value)
            loop['count'] += 1
        elif pending is not None:
            if pending[0].startswith('_atom_site.'):
                site_items[pending[0][len('_atom_site.'):]] = (value, ln)
            pending = None
        else:
            add('cif-stray-value', ln, value=value)
    finish_loop()
    if pending is not None:
        add('cif-tag-without-value', pending[1], value=pending[0])
    if blocks == 0 and ctx.problems.count == 0:
        add('cif-no-data-block', None)
    if site_items:
        if site_loop:
            add('cif-mixed-loop', None, value='_atom_site')
        else:
            site = ({k: [v[0]] for k, v in site_items.items()}, [min(v[1] for v in site_items.values())])
    ctx.ran.update(('lines', 'syntax'))
    return site


def _num(text, field, ln, add):
    """A coordinate: an unquoted plain decimal of up to four digits before and six after the point, so at most 9999.999999."""
    if isinstance(text, Quoted) or not _NUMBER.fullmatch(text):
        add('bad-coordinate', ln, field, value=text)
        return None
    v = to_micro(text)
    if abs(v) > _MAXC:
        add('bad-coordinate', ln, field, value=text)
        return None
    return v


def atoms(site, ctx):
    """
    The atoms of the atom_site table as a list of models, each a list of Atom. Problems are added for every row that does
    not fit; such a row is left out of the result, and the caller refuses the file.
    """
    add = ctx.add
    if site is None:
        add('cif-no-atom-site', None)
        ctx.ran.add('columns')
        return []
    cols, row_lines = site
    missing = False
    for name in CIF_ATOM_SITE['required_columns']:
        if name not in cols:
            add('cif-missing-column', None, value='_atom_site.' + name)
            missing = True
    for group in CIF_ATOM_SITE['one_of']:
        if not any(g in cols for g in group):
            add('cif-missing-column', None, value='_atom_site.' + group[0])
            missing = True
    ctx.ran.add('columns')
    if missing:
        return []
    n = len(row_lines)
    if n > ctx.limits['max_atoms']:
        add('too-many-atoms', row_lines[ctx.limits['max_atoms']], value=str(ctx.limits['max_atoms']))
        raise Stop()

    def col(*names):
        for nm in names:
            if nm in cols:
                return cols[nm]
        return None

    G = cols['group_pdb']
    I = cols['id']
    T = cols['type_symbol']
    X, Y, Z = cols['cartn_x'], cols['cartn_y'], cols['cartn_z']
    A = col('label_atom_id', 'auth_atom_id')
    C = col('label_comp_id', 'auth_comp_id')
    S = col('label_asym_id', 'auth_asym_id')
    ALT = col('label_alt_id')
    LSEQ = col('label_seq_id')
    ASEQ = col('auth_seq_id')
    INS = col('pdbx_pdb_ins_code')
    MOD = col('pdbx_pdb_model_num')
    OCC = col('occupancy')
    BF = col('b_iso_or_equiv')

    ids = set()
    by_model = {}
    order = []

    def text(v, field, ln):
        if v in _UNKNOWN or not _TEXT.fullmatch(v):
            add('cif-bad-field', ln, field, value=v)
            return None
        return str(v)

    def code(v, field, ln):
        if v in _UNKNOWN and not isinstance(v, Quoted):
            return ''
        if not _CODE.fullmatch(v):
            add('cif-bad-field', ln, field, value=v)
            return None
        return str(v)

    def seq(v, field, ln):
        if v in _UNKNOWN and not isinstance(v, Quoted):
            return None
        if isinstance(v, Quoted) or not _SEQ.fullmatch(v):
            add('cif-bad-field', ln, field, value=v)
            return False
        return int(v)

    for r in range(n):
        ln = row_lines[r]
        bad = False
        g = G[r]
        if g not in CIF_ATOM_SITE['groups']:
            add('cif-bad-group', ln, 'group_PDB', value=g)
            bad = True
        v = I[r]
        if isinstance(v, Quoted) or not _ID.fullmatch(v):
            add('cif-bad-id', ln, 'id', value=v)
            bad = True
            sid = None
        else:
            sid = int(v)
            if sid in ids:
                add('cif-duplicate-id', ln, 'id', value=v)
                bad = True
            ids.add(sid)
        v = T[r]
        if v.upper() not in _ELEMENTS:
            add('bad-element', ln, 'type_symbol', value=v)
            bad = True
        elem = v.upper()
        xyz = [_num(X[r], 'x', ln, add), _num(Y[r], 'y', ln, add), _num(Z[r], 'z', ln, add)]
        if None in xyz:
            bad = True
        name = text(A[r], 'atom_id', ln)
        res = text(C[r], 'comp_id', ln)
        asym = text(S[r], 'asym_id', ln)
        if name is None or res is None or asym is None:
            bad = True
        alt = code(ALT[r], 'alt_id', ln) if ALT is not None else ''
        ins = code(INS[r], 'ins_code', ln) if INS is not None else ''
        ls = seq(LSEQ[r], 'label_seq_id', ln) if LSEQ is not None else None
        au = seq(ASEQ[r], 'auth_seq_id', ln) if ASEQ is not None else None
        if alt is None or ins is None or ls is False or au is False:
            bad = True
        model = 1
        if MOD is not None:
            v = MOD[r]
            if isinstance(v, Quoted) or not _MODEL.fullmatch(v) or int(v) < 1:
                add('cif-bad-model-number', ln, 'pdbx_PDB_model_num', value=v)
                bad = True
            else:
                model = int(v)
        occ = None
        if OCC is not None and not (OCC[r] in _UNKNOWN and not isinstance(OCC[r], Quoted)):
            v = OCC[r]
            if isinstance(v, Quoted) or not _OCC.fullmatch(v) or float(v) > 1:
                add('bad-occupancy', ln, 'occupancy', value=v)
                bad = True
            else:
                occ = float(v)
        bf = None
        if BF is not None and not (BF[r] in _UNKNOWN and not isinstance(BF[r], Quoted)):
            v = BF[r]
            if isinstance(v, Quoted) or not _BFAC.fullmatch(v) or abs(float(v)) > FIXED['b_factor_abs_max']:
                add('bad-b-factor', ln, 'b_iso_or_equiv', value=v)
                bad = True
            else:
                bf = float(v)
        if bad:
            continue
        a = Atom(model, ln, str(g), sid, (asym, ls, au, ins, name, alt), alt, res, elem, xyz[0], xyz[1], xyz[2], occ, bf)
        if model not in by_model:
            by_model[model] = []
            order.append(model)
        by_model[model].append(a)
    ctx.ran.add('fields')
    return [by_model[m] for m in order]
