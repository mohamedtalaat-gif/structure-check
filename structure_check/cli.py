"""
The command line. Exit code 0 when every file is valid, 1 when any file is refused, 2 when a file cannot be read or the
options are wrong. The output holds no date, no machine name and no path other than the one the caller typed. MIT licence.
"""
import argparse
import json
import sys

from .api import VERSION, check_bytes
from .rules import DEFAULT_LIMITS


def _positive(text):
    try:
        v = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError('must be a whole number')
    if v < 1:
        raise argparse.ArgumentTypeError('must be at least 1')
    return v


def _parser():
    p = argparse.ArgumentParser(
        prog='structure-check',
        description='Check PDB and mmCIF files strictly. A file is refused and never repaired.')
    p.add_argument('files', nargs='+', help='files to check; - reads standard input')
    p.add_argument('--format', choices=['pdb', 'mmcif'], default=None,
                   help='the format to read; by default it is decided by the first record')
    p.add_argument('--json', action='store_true', help='print one report as JSON for each file instead of one line for each problem')
    p.add_argument('--max-atoms', type=_positive, default=None, metavar='N',
                   help='refuse a file with more atoms (default %d)' % DEFAULT_LIMITS['max_atoms'])
    p.add_argument('--max-bytes', type=_positive, default=None, metavar='N',
                   help='refuse a file with more bytes (default %d)' % DEFAULT_LIMITS['max_bytes'])
    p.add_argument('--version', action='version', version='structure-check ' + VERSION)
    return p


def main(argv=None, stdout=None, stderr=None, stdin=None):
    out = stdout or sys.stdout
    err = stderr or sys.stderr
    args = _parser().parse_args(argv)
    limits = {}
    if args.max_atoms is not None:
        limits['max_atoms'] = args.max_atoms
    if args.max_bytes is not None:
        limits['max_bytes'] = args.max_bytes
    cap = limits.get('max_bytes', DEFAULT_LIMITS['max_bytes'])
    status = 0
    for name in args.files:
        try:
            if name == '-':
                src = stdin or sys.stdin.buffer
                data = src.read(cap + 1)
            else:
                with open(name, 'rb') as f:
                    data = f.read(cap + 1)
        except OSError:
            err.write('%s: the file cannot be read\n' % name)
            status = max(status, 2)
            continue
        report = check_bytes(data, args.format, limits or None)
        if args.json:
            out.write(json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + '\n')
        elif report['verdict'] == 'valid':
            c = report['counts']
            out.write('%s: valid, %s, %d model%s, %d atoms in all (%d in the first model), content %s\n' % (
                name, report['format'], c['models'], '' if c['models'] == 1 else 's', c['atoms'], c['atoms_per_model'],
                report['content_sha256'][:16]))
        else:
            out.write('%s: refused, %d problem%s\n' % (name, report['problem_count'], '' if report['problem_count'] == 1 else 's'))
            for q in report['problems']:
                where = 'line %d' % q['line'] if q['line'] else 'file'
                extra = ''
                if 'columns' in q:
                    extra += ' columns %s' % q['columns']
                if 'value' in q:
                    extra += ' [%s]' % q['value']
                out.write('  %s: %s: %s%s\n' % (where, q['code'], q['message'], extra))
            if report['problem_count'] > len(report['problems']):
                out.write('  and %d more\n' % (report['problem_count'] - len(report['problems'])))
        if report['verdict'] != 'valid':
            status = max(status, 1)
    return status
