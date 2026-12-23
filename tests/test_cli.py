"""The command line: output, exit codes, standard input and the options."""
import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest

from structure_check import VERSION
from structure_check.cli import main

from tests.helpers import FIX

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GOOD = os.path.join(FIX, 'valid', 'single.pdb')
GOOD_CIF = os.path.join(FIX, 'valid', 'single.cif')
BAD = os.path.join(FIX, 'hostile', 'pdb_nan_x.pdb')


def run(*argv, stdin=b''):
    out, err = io.StringIO(), io.StringIO()
    code = main(list(argv), stdout=out, stderr=err, stdin=io.BytesIO(stdin))
    return code, out.getvalue(), err.getvalue()


class Cli(unittest.TestCase):
    def test_a_valid_file_exits_zero(self):
        code, out, err = run(GOOD)
        self.assertEqual(code, 0)
        self.assertIn('valid, pdb, 1 model, 65 atoms in all (65 in the first model)', out)
        self.assertEqual(err, '')

    def test_models_are_counted_in_the_plural(self):
        self.assertIn('valid, pdb, 3 models, 195 atoms in all (65 in the first model)', run(os.path.join(FIX, 'valid', 'three_models.pdb'))[1])

    def test_a_refused_file_exits_one_and_names_the_line_and_the_columns(self):
        code, out, _ = run(BAD)
        self.assertEqual(code, 1)
        self.assertIn('refused, 1 problem\n', out)
        self.assertIn('line 4: bad-coordinate:', out)
        self.assertIn('columns 31-38', out)

    def test_several_files_give_the_largest_exit_code(self):
        code, out, _ = run(GOOD, BAD, GOOD_CIF)
        self.assertEqual(code, 1)
        self.assertEqual(out.count(': valid,'), 2)
        self.assertEqual(out.count(': refused,'), 1)

    def test_a_file_that_cannot_be_read_exits_two_and_says_so(self):
        code, out, err = run(GOOD, os.path.join(tempfile.gettempdir(), 'there-is-no-such-file.pdb'))
        self.assertEqual(code, 2)
        self.assertIn('the file cannot be read', err)
        self.assertIn(': valid,', out)

    def test_a_folder_cannot_be_read(self):
        code, _, err = run(FIX)
        self.assertEqual(code, 2)
        self.assertIn('cannot be read', err)

    def test_standard_input(self):
        with open(GOOD, 'rb') as f:
            code, out, _ = run('-', stdin=f.read())
        self.assertEqual(code, 0)
        self.assertTrue(out.startswith('-: valid'))

    def test_json_is_one_report_per_file_and_equals_the_api(self):
        from structure_check import check_file
        code, out, _ = run('--json', GOOD)
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out), check_file(GOOD))

    def test_the_json_text_has_its_keys_in_order(self):
        _, out, _ = run('--json', GOOD)
        self.assertEqual(out, json.dumps(json.loads(out), sort_keys=True, indent=2, ensure_ascii=True) + '\n')

    def test_json_of_a_refused_file_lists_the_problems(self):
        code, out, _ = run('--json', BAD)
        self.assertEqual(code, 1)
        r = json.loads(out)
        self.assertEqual(r['verdict'], 'refused')
        self.assertEqual(r['problems'][0]['line'], 4)

    def test_the_format_option(self):
        self.assertEqual(run('--format', 'pdb', GOOD)[0], 0)
        self.assertEqual(run('--format', 'mmcif', GOOD)[0], 1)
        self.assertEqual(run('--format', 'mmcif', GOOD_CIF)[0], 0)

    def test_the_limit_options(self):
        code, out, _ = run('--max-atoms', '10', GOOD)
        self.assertEqual(code, 1)
        self.assertIn('too-many-atoms', out)
        code, out, _ = run('--max-bytes', '100', GOOD)
        self.assertEqual(code, 1)
        self.assertIn('file-too-large', out)

    def test_a_bad_option_exits_two(self):
        for argv in (['--max-atoms', '0', GOOD], ['--max-atoms', 'x', GOOD], ['--format', 'xyz', GOOD], [], ['--nope', GOOD]):
            with contextlib.redirect_stderr(io.StringIO()) as shown:
                with self.assertRaises(SystemExit) as cm:
                    run(*argv)
            self.assertEqual(cm.exception.code, 2, argv)
            self.assertIn('usage: structure-check', shown.getvalue())

    def test_more_problems_than_are_listed_are_counted(self):
        with open(GOOD) as f:
            text = f.read().split('\n')
        out = [x[:30] + '     nan' + x[38:] if x.startswith(('ATOM', 'HETATM')) else x for x in text]
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'many.pdb')
            with open(path, 'w') as f:
                f.write('\n'.join(out))
            code, text_out, _ = run(path)
        self.assertEqual(code, 1)
        self.assertIn('refused, 65 problems', text_out)
        self.assertIn('and 15 more', text_out)

    def test_the_output_has_no_path_but_the_one_typed(self):
        _, out, _ = run(BAD)
        self.assertEqual(out.splitlines()[0], '%s: refused, 1 problem' % BAD)
        self.assertNotIn('/Users', out)

    def test_as_a_module_in_a_new_process(self):
        env = dict(os.environ, PYTHONPATH=ROOT)
        p = subprocess.run([sys.executable, '-m', 'structure_check', GOOD], capture_output=True, text=True, env=env, cwd=ROOT)
        self.assertEqual((p.returncode, p.stderr), (0, ''))
        p = subprocess.run([sys.executable, '-m', 'structure_check', BAD], capture_output=True, text=True, env=env, cwd=ROOT)
        self.assertEqual(p.returncode, 1)
        p = subprocess.run([sys.executable, '-m', 'structure_check', '--version'], capture_output=True, text=True, env=env, cwd=ROOT)
        self.assertEqual((p.returncode, p.stdout.strip()), (0, 'structure-check ' + VERSION))


if __name__ == '__main__':
    unittest.main()
