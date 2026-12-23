"""The rules are data, and the data hangs together: every code has a check, every field has a pattern, and the hash is pinned."""
import re
import unittest

from structure_check import rules
from structure_check.report import canonical, rules_sha256, sha256_text

# The SHA-256 of the rules. A change of any rule, limit, sentence, table or pattern changes it, and then this line changes in the
# same commit as the rule, so that the change is visible in the diff.
PINNED_RULES_SHA256 = 'dba0c0705cc34cd71c3ccf8ff0bfa615c2136518f4c2d389537a0d12716111c7'


class Rules(unittest.TestCase):
    def test_the_hash_of_the_rules_is_pinned(self):
        self.assertEqual(rules_sha256(), PINNED_RULES_SHA256)

    def test_the_hash_is_that_of_the_canonical_text(self):
        self.assertEqual(rules_sha256(), sha256_text(canonical(rules.RULES)))
        self.assertNotEqual(rules_sha256(), sha256_text(canonical(dict(rules.RULES, extra=1))))

    def test_every_code_belongs_to_one_check_and_every_check_has_a_code(self):
        self.assertEqual(set(rules.CODES), set(rules.CHECK_OF))
        used = set(rules.CHECK_OF.values())
        self.assertEqual(used, set(rules.PDB_CHECKS) | set(rules.CIF_CHECKS))

    def test_the_two_lists_of_checks_have_no_repeats(self):
        for checks in (rules.PDB_CHECKS, rules.CIF_CHECKS):
            self.assertEqual(len(checks), len(set(checks)))

    def test_the_closed_list_has_sixty_five_codes(self):
        self.assertEqual(len(rules.CODES), 65)

    def test_the_table_of_elements(self):
        self.assertEqual(len(rules.ELEMENTS), 119)
        for e in rules.ELEMENTS:
            self.assertRegex(e, r'^[A-Z][a-z]?$')          # as written in the periodic table; files are compared in upper case
        self.assertEqual(len({e.upper() for e in rules.ELEMENTS}), 119)
        for e in ('H', 'D', 'C', 'N', 'O', 'S', 'Fe', 'Zn', 'Mg', 'Ca', 'Og'):
            self.assertIn(e, rules.ELEMENTS)
        self.assertEqual(set(rules.HYDROGEN), {'H', 'D'})

    def test_the_field_patterns_compile_and_the_columns_lie_inside_the_line(self):
        spans = []
        for name, spec in rules.PDB_FIELDS.items():
            a, b = spec['columns']
            re.compile(spec['pattern'])
            self.assertTrue(1 <= a <= b <= 80, name)
            spans.append((a, b, name))
        spans.sort()
        for (a1, b1, n1), (a2, b2, n2) in zip(spans, spans[1:]):
            self.assertLess(b1, a2, (n1, n2))

    def test_the_spacers_do_not_overlap_the_fields(self):
        taken = set()
        for name, spec in rules.PDB_FIELDS.items():
            a, b = spec['columns']
            taken |= set(range(a, b + 1))
        for a, b in rules.PDB_SPACERS:
            self.assertFalse(taken & set(range(a, b + 1)), (a, b))

    def test_the_limits_are_whole_positive_numbers(self):
        for k, v in rules.DEFAULT_LIMITS.items():
            self.assertTrue(isinstance(v, int) and v > 0, k)

    def test_the_clash_distance_is_half_an_angstrom(self):
        self.assertEqual(rules.FIXED['min_heavy_distance_um'], 500000)

    def test_what_is_not_checked_has_a_reason_for_each(self):
        self.assertGreaterEqual(len(rules.NOT_CHECKED), 6)
        for name, reason in rules.NOT_CHECKED:
            self.assertTrue(name and reason)

    def test_no_dashes_of_the_long_kinds_in_the_sentences(self):
        for code, sentence in rules.CODES.items():
            self.assertNotRegex(sentence, '[\u2013\u2014]')


if __name__ == '__main__':
    unittest.main()
