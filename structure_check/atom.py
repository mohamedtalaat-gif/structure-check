"""
The atom record that both readers produce, and the exact conversion of a coordinate to an integer.

Coordinates are kept as whole numbers of micro-Angstrom (1e-6 Angstrom), parsed from the text without going through a
floating point number, so a distance test is exact integer arithmetic and gives the same answer on every machine.
MIT licence.
"""
from typing import NamedTuple, Optional


class Atom(NamedTuple):
    model: int                     # model number as written in the file; 1 when the file has no model records
    line: int                      # line of the file, counted from 1 (the first line of the row for mmCIF)
    group: str                     # 'ATOM' or 'HETATM'
    serial: int                    # atom serial number (PDB) or the id of the atom_site row (mmCIF)
    key: tuple                     # what makes the atom unique inside its model
    alt: str                       # alternate location indicator, '' when there is none
    res_name: str
    element: str                   # upper case symbol
    x: int                         # micro-Angstrom
    y: int
    z: int
    occupancy: Optional[float]     # None when the file gives none
    b_factor: Optional[float]

    def xyz(self):
        """The coordinates in Angstrom as floats, for display and for comparison with other programs."""
        return (self.x / 1e6, self.y / 1e6, self.z / 1e6)


def to_micro(text: str) -> int:
    """
    A plain decimal such as '-12.345' as a whole number of micro-Angstrom. The text must already have been checked
    against a pattern of the form -?digits(.digits) with at most six decimals; leading blanks are allowed here.
    """
    t = text.strip()
    neg = t.startswith('-')
    if neg:
        t = t[1:]
    whole, _, frac = t.partition('.')
    v = int(whole) * 1000000 + (int(frac.ljust(6, '0')) if frac else 0)
    return -v if neg else v
