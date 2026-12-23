"""
The provenance block holds what the result depends on and nothing else: the hash of the input, its size, the hash of the rules,
the parameters and the version of the tool. It holds no date, no machine, no path and no platform, so the same input gives the
same bytes everywhere.
"""
import ast
import hashlib
import os
import re
import sys
import unittest
from unittest import mock

import structure_check as sc
from structure_check.report import canonical, rules_sha256

from tests.helpers import fixture

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PINNED_CONTENT = {
    'valid/single.pdb': '4ec0e8c374899a5574b2ea3be6cbc2153bddce31d37b71f88076428ba823fe67',
    'valid/single.cif': 'ff8664f3b851118bb3670e6bf7984f713fb73e8dfb573e2719c1f1e7d80f2a96',
}


class Provenance(unittest.TestCase):
    def test_the_input_hash_and_size_are_those_of_the_bytes(self):
        for name in ('valid/single.pdb', 'valid/three_models.cif', 'hostile/pdb_nan_x.pdb', 'hostile/pdb_empty.pdb'):
            data = fixture(name)
            p = sc.check_bytes(data)['provenance']
            self.assertEqual(p['input_sha256'], hashlib.sha256(data).hexdigest(), name)
            self.assertEqual(p['input_bytes'], len(data), name)

    def test_the_rules_hash_is_the_hash_of_the_rules(self):
        self.assertEqual(sc.check_bytes(fixture('valid/single.pdb'))['provenance']['rules_sha256'], rules_sha256())

    def test_the_version_is_the_same_in_the_package_the_report_and_the_project_file(self):
        with open(os.path.join(ROOT, 'pyproject.toml')) as f:
            declared = re.search(r'^version = "([^"]+)"', f.read(), re.M).group(1)
        self.assertEqual(declared, sc.VERSION)
        self.assertEqual(sc.check_bytes(fixture('valid/single.pdb'))['provenance']['tool_version'], sc.VERSION)
        self.assertRegex(sc.VERSION, r'^\d+\.\d+\.\d+$')

    def test_the_hash_of_the_content_is_pinned(self):
        for name, pinned in PINNED_CONTENT.items():
            self.assertEqual(sc.check_bytes(fixture(name))['content_sha256'], pinned, name)

    def test_the_report_holds_no_date_no_platform_and_no_path(self):
        for name in ('valid/single.pdb', 'valid/three_models.cif', 'hostile/cif_nan_x.cif'):
            text = canonical(sc.check_bytes(fixture(name)))
            self.assertNotRegex(text, r'\b(19|20)\d\d-\d\d-\d\d\b')
            self.assertNotRegex(text, r'\d\d:\d\d:\d\d')
            for word in ('Darwin', 'Linux', 'Windows', 'CPython', 'python', 'x86', 'arm64', 'localhost', os.sep + 'Users', ROOT):
                self.assertNotIn(word, text, (name, word))

    def test_the_result_does_not_ask_the_machine_for_the_time_or_the_platform(self):
        data = fixture('valid/three_models.pdb')
        want = canonical(sc.check_bytes(data))
        boom = AssertionError('the package asked the machine')
        with mock.patch('time.time', side_effect=boom), mock.patch('time.perf_counter', side_effect=boom), \
                mock.patch('time.monotonic', side_effect=boom), mock.patch('platform.platform', side_effect=boom), \
                mock.patch('platform.node', side_effect=boom), mock.patch('os.getcwd', side_effect=boom), \
                mock.patch('socket.gethostname', side_effect=boom), mock.patch('os.getpid', side_effect=boom):
            self.assertEqual(canonical(sc.check_bytes(data)), want)

    def test_the_report_text_does_not_depend_on_the_working_folder(self):
        data = fixture('valid/single.cif')
        want = canonical(sc.check_bytes(data))
        old = os.getcwd()
        try:
            os.chdir(os.path.dirname(ROOT))
            self.assertEqual(canonical(sc.check_bytes(data)), want)
        finally:
            os.chdir(old)

    def test_the_package_imports_only_the_standard_library(self):
        folder = os.path.join(ROOT, 'structure_check')
        seen = set()
        for name in sorted(os.listdir(folder)):
            if name.endswith('.py'):
                with open(os.path.join(folder, name), encoding='utf-8') as f:
                    tree = ast.parse(f.read(), name)
                for node in ast.walk(tree):
                    if isinstance(node, ast.Import):
                        seen |= {a.name.split('.')[0] for a in node.names}
                    elif isinstance(node, ast.ImportFrom) and node.level == 0:
                        seen.add(node.module.split('.')[0])
        self.assertTrue(seen)
        self.assertEqual(sorted(seen - set(sys.stdlib_module_names)), [])
        for forbidden in ('socket', 'urllib', 'http', 'subprocess', 'ssl', 'ftplib', 'requests', 'numpy', 'platform', 'time',
                          'random', 'datetime', 'uuid', 'getpass', 'tempfile'):
            self.assertNotIn(forbidden, seen)

    def test_the_package_does_not_write_a_file(self):
        folder = os.path.join(ROOT, 'structure_check')
        for name in sorted(os.listdir(folder)):
            if name.endswith('.py'):
                with open(os.path.join(folder, name), encoding='utf-8') as f:
                    tree = ast.parse(f.read(), name)
                for node in ast.walk(tree):
                    if isinstance(node, ast.Call) and getattr(node.func, 'id', '') == 'open':
                        modes = [a.value for a in node.args[1:2] if isinstance(a, ast.Constant)]
                        self.assertEqual(modes, ['rb'], (name, ast.dump(node)[:80]))


if __name__ == '__main__':
    unittest.main()
