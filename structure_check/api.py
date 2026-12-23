"""
The entry points: check a file's bytes and get a report, or read them and get the atoms as well. The report never holds a
date, a machine name or a path. MIT licence.
"""
import hashlib
import re

from . import cif, pdb
from .checks import distances, identity, same_atoms
from .report import Problems, Stop, build_report
from .rules import CIF_CHECKS, DEFAULT_LIMITS, ELEMENTS, FIXED, HYDROGEN, PDB_CHECKS, PDB_RECORDS

VERSION = '1.0.0'

_BAD_BYTE = re.compile(rb'[^\t\n\r\x20-\x7e]')
_PDB_NAMES = frozenset(PDB_RECORDS)


class Refused(Exception):
    """Raised by read_bytes when the file is refused; `report` holds the report."""

    def __init__(self, report):
        super().__init__('refused')
        self.report = report


class _Ctx:
    def __init__(self, limits, problems):
        self.limits = limits
        self.problems = problems
        self.add = problems.add
        self.ran = set()


def _limits(overrides):
    lim = dict(DEFAULT_LIMITS)
    for k, v in (overrides or {}).items():
        if k not in DEFAULT_LIMITS:
            raise ValueError('unknown limit: %s' % k)
        if isinstance(v, bool) or not isinstance(v, int) or v < 1:
            raise ValueError('a limit must be a positive whole number: %s' % k)
        lim[k] = v
    return lim


def _detect(lines):
    """The format of the file by its first line that is not blank and not a comment, or None."""
    for line in lines:
        s = line.strip(' \t')
        if s == '' or s.startswith('#'):
            continue
        if s[:5].lower() == 'data_':
            return 'mmcif'
        if line[:6].rstrip(' ') in _PDB_NAMES:
            return 'pdb'
        return None
    return None


def _counts(models, nlines):
    first = models[0]
    elements = {}
    for a in first:
        elements[a.element] = elements.get(a.element, 0) + 1
    atoms = sum(len(m) for m in models)
    hetero = sum(1 for m in models for a in m if a.group == 'HETATM')
    heavy = sum(1 for m in models for a in m if a.element not in HYDROGEN)
    return {'lines': nlines, 'models': len(models), 'atoms': atoms, 'atoms_per_model': len(first),
            'hetero_atoms': hetero, 'heavy_atoms': heavy, 'elements': {k: elements[k] for k in sorted(elements)}}


def _content_hash(models):
    h = hashlib.sha256()
    for m in models:
        for a in m:
            h.update(('%d|%s|%s|%s|%s|%d|%d|%d\n' % (
                a.model, a.group, '|'.join(str(k) for k in a.key), a.res_name, a.element, a.x, a.y, a.z)).encode('ascii'))
    return h.hexdigest()


def analyze(data, fmt=None, limits=None):
    """Returns (report, models). `models` is a list of lists of Atom when the file is valid, otherwise None."""
    if not isinstance(data, (bytes, bytearray)):
        raise TypeError('data must be bytes')
    data = bytes(data)
    lim = _limits(limits)
    problems = Problems(lim['max_problems_scanned'])
    ctx = _Ctx(lim, problems)
    add = ctx.add
    checks_list = PDB_CHECKS
    out_fmt = None
    nlines = None
    models = None
    try:
        if fmt not in (None, 'pdb', 'mmcif'):
            add('bad-format-option', None, value=fmt)
            raise Stop()
        if len(data) > lim['max_bytes']:
            add('file-too-large', None, value='%d bytes' % len(data))
            raise Stop()
        ctx.ran.add('limits')
        if data.strip(b' \t\r\n') == b'':
            add('empty-file', None)
            raise Stop()
        m = _BAD_BYTE.search(data)
        if m:
            add('not-text', data.count(b'\n', 0, m.start()) + 1, value='byte 0x%02x' % data[m.start()])
            raise Stop()
        text = data.decode('ascii')
        pieces = text.split('\n')
        terminated = pieces[:-1]
        last = pieces[-1]
        lines = terminated + ([last] if last != '' else [])
        ends = [p.endswith('\r') for p in terminated]
        if any(ends) and not all(ends):
            # the first line whose ending differs from the ending of the first line
            add('mixed-line-endings', next(i for i, e in enumerate(ends) if e != ends[0]) + 1)
        lines = [p[:-1] if (i < len(terminated) and p.endswith('\r')) else p for i, p in enumerate(lines)]
        for i, p in enumerate(lines):
            if '\r' in p:
                add('bare-carriage-return', i + 1)
                break
        nlines = len(lines)
        ctx.ran.add('encoding')
        detected = _detect(lines)
        out_fmt = fmt or detected
        if out_fmt is None:
            add('unknown-format', None)
            raise Stop()
        checks_list = CIF_CHECKS if out_fmt == 'mmcif' else PDB_CHECKS
        if out_fmt == 'pdb':
            models = pdb.scan(lines, ctx)
        else:
            site = cif.scan(lines, ctx)
            models = cif.atoms(site, ctx) if problems.count == 0 else None
            if models is None:
                ctx.ran.discard('columns')
        if problems.count == 0:
            identity(models, ctx)
        if problems.count == 0:
            same_atoms(models, ctx)
        if problems.count == 0:
            distances(models, ctx)
    except Stop:
        pass
    valid = problems.count == 0 and models is not None
    counts = _counts(models, nlines) if valid else ({'lines': nlines} if nlines is not None else {})
    chash = _content_hash(models) if valid else None
    report = build_report(out_fmt, data, lim, fmt, checks_list, problems, ctx.ran, counts, chash, VERSION)
    return report, (models if valid else None)


def check_bytes(data, fmt=None, limits=None):
    """The report for the bytes of a file."""
    return analyze(data, fmt, limits)[0]


def read_bytes(data, fmt=None, limits=None):
    """Returns (report, models) for a valid file and raises Refused, with the report, for any other."""
    report, models = analyze(data, fmt, limits)
    if models is None:
        raise Refused(report)
    return report, models


def check_file(path, fmt=None, limits=None):
    """The report for a file on disk. An unreadable file raises OSError, as the caller expects."""
    cap = _limits(limits)['max_bytes']
    with open(path, 'rb') as f:
        data = f.read(cap + 1)          # one byte more than the limit is enough for the check to refuse the file
    return check_bytes(data, fmt, limits)
