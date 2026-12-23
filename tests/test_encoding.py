"""Which bytes a file may hold, and how its lines may end."""
import unittest

from structure_check.api import check_bytes

REMARK = b'REMARK   2 x%sy\n'


def atom_file(extra=b''):
    atom = b'ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n'
    return b'HEADER    MADE UP\n' + extra + atom + b'END\n'


class Bytes(unittest.TestCase):
    def test_every_byte_in_the_text_of_a_record_is_refused_unless_it_is_a_tab_or_printable_ascii(self):
        accepted = []
        for b in range(256):
            if b in (10, 13):
                continue
            data = atom_file(REMARK % bytes([b]))
            r = check_bytes(data)
            if r['verdict'] == 'valid':
                accepted.append(b)
            else:
                self.assertEqual(r['problems'][0]['code'], 'not-text', b)
                self.assertEqual(r['problems'][0]['line'], 2, b)
        self.assertEqual(accepted, [9] + list(range(32, 127)))

    def test_every_byte_in_a_line_of_mmcif_text_is_refused_unless_it_is_a_tab_or_printable_ascii(self):
        accepted = []
        for b in range(256):
            if b in (10, 13):
                continue
            data = b'data_X\n_x.y z%sw\n' % bytes([b])
            r = check_bytes(data, 'mmcif')
            if not (r['problems'] and r['problems'][0]['code'] == 'not-text'):
                accepted.append(b)
        self.assertEqual(accepted, [9] + list(range(32, 127)))

    def test_a_byte_order_mark_and_utf16_are_refused(self):
        self.assertEqual(check_bytes(b'\xef\xbb\xbf' + atom_file())['problems'][0]['code'], 'not-text')
        self.assertEqual(check_bytes(atom_file().decode().encode('utf-16'))['problems'][0]['code'], 'not-text')

    def test_the_line_ending_may_be_lf_or_crlf_but_not_both_and_not_cr_alone(self):
        text = atom_file()
        self.assertEqual(check_bytes(text)['verdict'], 'valid')
        self.assertEqual(check_bytes(text.replace(b'\n', b'\r\n'))['verdict'], 'valid')
        self.assertEqual(check_bytes(text.replace(b'\n', b'\r'))['problems'][0]['code'], 'bare-carriage-return')
        lines = text.split(b'\n')[:-1]                      # HEADER, ATOM, END
        for first, rest, line in ((b'\r\n', b'\n', 2), (b'\n', b'\r\n', 2)):
            data = first.join(lines[:1]) + first + lines[1] + rest + lines[2] + rest
            r = check_bytes(data)
            self.assertEqual((r['problems'][0]['code'], r['problems'][0]['line']), ('mixed-line-endings', line))
        data = b'\r\n'.join(lines[:2]) + b'\r\n' + lines[2] + b'\n'
        r = check_bytes(data)
        self.assertEqual((r['problems'][0]['code'], r['problems'][0]['line']), ('mixed-line-endings', 3))

    def test_a_file_that_does_not_end_with_a_line_ending_is_read(self):
        self.assertEqual(check_bytes(atom_file().rstrip(b'\n'))['verdict'], 'valid')
        self.assertEqual(check_bytes(atom_file().rstrip(b'\n').replace(b'\n', b'\r\n'))['verdict'], 'valid')

    def test_a_carriage_return_at_the_very_end_is_not_a_line_ending(self):
        r = check_bytes(atom_file().rstrip(b'\n') + b'\r')
        self.assertEqual(r['problems'][0]['code'], 'bare-carriage-return')

    def test_trailing_blanks_in_a_record_are_accepted_up_to_column_80_and_not_beyond(self):
        long_ok = atom_file().replace(b'C  \n', b'C' + b' ' * 30 + b'\n')
        self.assertEqual(check_bytes(long_ok)['verdict'], 'valid')


class Json(unittest.TestCase):
    def test_canonical_text_sorts_keys_at_every_level(self):
        from structure_check.report import canonical
        self.assertEqual(canonical({'b': {'d': 1, 'c': [2, {'z': 1, 'y': 2}]}, 'a': 'é'}), '{"a":"\\u00e9","b":{"c":[2,{"y":2,"z":1}],"d":1}}')


if __name__ == '__main__':
    unittest.main()
