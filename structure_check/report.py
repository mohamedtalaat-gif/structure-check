"""
The collection of problems and the report: canonical text, hashes and the provenance block.

A report holds no date, no machine name and no path, so the same input and the same limits give the same bytes on any
machine. MIT licence.
"""
import hashlib
import json

from .rules import CHECK_OF, CODES, DEFAULT_LIMITS, FIXED, NOT_CHECKED, RULES


def canonical(obj) -> str:
    """Keys sorted at every level, no spaces, ASCII only: the same content always gives the same text."""
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True)


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def rules_sha256() -> str:
    """The hash of every rule, limit, code, table and pattern in rules.py."""
    return sha256_text(canonical(RULES))


def shown(value, width=40) -> str:
    """A value as it is written into a report: printable ASCII, with anything else escaped, and cut at `width`."""
    out = []
    for ch in str(value):
        out.append(ch if ' ' <= ch <= '~' else '\\x%02x' % ord(ch))
    text = ''.join(out)
    return text if len(text) <= width else text[:width] + '...'


class Stop(Exception):
    """Raised inside a scan when the number of problems reaches the limit; never leaves this package."""


class Problems:
    def __init__(self, max_scanned: int):
        self.max_scanned = max_scanned
        self.items = []
        self.count = 0
        self.codes = set()
        self.stopped = False

    def add(self, code, line=None, field=None, columns=None, value=None):
        if code not in CODES:
            raise KeyError('internal: unknown problem code')
        self.count += 1
        self.codes.add(code)
        if len(self.items) < FIXED['max_problems_reported']:
            item = {'code': code, 'message': CODES[code], 'line': line}
            if field is not None:
                item['field'] = field
            if columns is not None:
                item['columns'] = columns
            if value is not None:
                item['value'] = shown(value)
            self.items.append(item)
        if self.count >= self.max_scanned:
            self.stopped = True
            raise Stop()


def build_report(fmt, data, limits, option, checks_list, problems, ran, counts, content_sha256, version):
    """
    Assemble the report. `ran` is the set of checks that were run to the end; a check with a problem is failed, a check
    that ran without one is passed, and any other is not run.
    """
    failed = {CHECK_OF[c] for c in problems.codes}
    checks = {}
    for c in checks_list:
        checks[c] = 'failed' if c in failed else ('passed' if c in ran else 'not run')
    items = list(problems.items)
    if problems.stopped:
        items.append({'code': 'too-many-problems', 'message': CODES['too-many-problems'], 'line': None})
        checks['limits'] = 'failed'
    verdict = 'refused' if problems.count else 'valid'
    return {
        'tool': 'structure-check',
        'verdict': verdict,
        'format': fmt,
        'counts': counts,
        'content_sha256': content_sha256 if verdict == 'valid' else None,
        'checks': checks,
        'problems': items,
        'problem_count': problems.count,
        'scan_stopped': problems.stopped,
        'not_checked': [{'id': a, 'reason': b} for a, b in NOT_CHECKED],
        'provenance': {
            'input_sha256': hashlib.sha256(data).hexdigest(),
            'input_bytes': len(data),
            'rules_sha256': rules_sha256(),
            'parameters': {'format_requested': option, 'limits': limits,
                           'fixed': {k: FIXED[k] for k in sorted(FIXED)}},
            'tool_version': version,
        },
    }
