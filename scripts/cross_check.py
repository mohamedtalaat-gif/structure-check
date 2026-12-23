"""
Compare structure-check with gemmi on files, atom by atom.

For each file this reads the file with structure-check and with gemmi (and, when the argument --biopython is given, with
Biopython) and compares the number of models, the number of atoms and the element counts of every model, and the sorted list
of (element, x, y, z) of every model, with the coordinates as whole micro-Angstrom. A file that structure-check refuses is
listed with its first problem. Nothing is written. Run it with a Python that has gemmi, for example:

    python scripts/cross_check.py FILE_OR_FOLDER ...

It is not part of the test run, because the tests of the repository need no other package. MIT licence.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import gemmi  # noqa: E402

import structure_check as sc  # noqa: E402


def gemmi_models(path):
    st = gemmi.read_structure(path)
    out = []
    for model in st:
        atoms = []
        for chain in model:
            for res in chain:
                for a in res:
                    p = a.pos
                    atoms.append((a.element.name.upper(), round(p.x * 1e6), round(p.y * 1e6), round(p.z * 1e6)))
        out.append(sorted(atoms))
    return out


def biopython_models(path, fmt):
    from Bio.PDB import MMCIFParser, PDBParser
    parser = MMCIFParser(QUIET=True) if fmt == 'mmcif' else PDBParser(QUIET=True)
    st = parser.get_structure('x', path)
    out = []
    for model in st:
        atoms = []
        for a in model.get_atoms():
            parts = a.disordered_get_list() if a.is_disordered() else [a]
            for b in parts:
                x, y, z = b.coord
                atoms.append(((b.element or '').upper(), float(x) * 1e3, float(y) * 1e3, float(z) * 1e3))
        out.append(atoms)
    return out


def same_within(mine, other, tol=1.5):
    """True when the atoms of `mine` (micro-Angstrom) and `other` (milli-Angstrom floats) pair off one to one within `tol` milli-Angstrom."""
    if len(mine) != len(other):
        return False
    cells = {}
    for i, (e, x, y, z) in enumerate(other):
        cells.setdefault((e, int(x // 10), int(y // 10), int(z // 10)), []).append(i)
    used = set()
    for e, x, y, z in mine:
        x, y, z = x / 1e3, y / 1e3, z / 1e3
        hit = None
        for gx in (int(x // 10) - 1, int(x // 10), int(x // 10) + 1):
            for gy in (int(y // 10) - 1, int(y // 10), int(y // 10) + 1):
                for gz in (int(z // 10) - 1, int(z // 10), int(z // 10) + 1):
                    for i in cells.get((e, gx, gy, gz), ()):
                        if i not in used and abs(other[i][1] - x) <= tol and abs(other[i][2] - y) <= tol and abs(other[i][3] - z) <= tol:
                            hit = i
                            break
                    if hit is not None:
                        break
                if hit is not None:
                    break
            if hit is not None:
                break
        if hit is None:
            return False
        used.add(hit)
    return True


def ours(path):
    with open(path, 'rb') as f:
        data = f.read()
    report, models = sc.analyze(data)
    if models is None:
        return report, None
    return report, [sorted((a.element, a.x, a.y, a.z) for a in m) for m in models]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('paths', nargs='+')
    ap.add_argument('--biopython', action='store_true')
    args = ap.parse_args()
    files = []
    for p in args.paths:
        if os.path.isdir(p):
            files += sorted(os.path.join(p, f) for f in os.listdir(p) if f.lower().endswith(('.pdb', '.cif', '.ent')))
        else:
            files.append(p)
    same = refused = differ = unreadable = 0
    for path in files:
        report, mine = ours(path)
        if mine is None:
            refused += 1
            q = report['problems'][0] if report['problems'] else {}
            print('refused  %s: %s line %s' % (path, q.get('code'), q.get('line')))
            continue
        try:
            theirs = gemmi_models(path)
        except Exception as exc:  # gemmi cannot read it: report, do not count as a difference
            unreadable += 1
            print('gemmi cannot read %s: %s' % (path, str(exc).splitlines()[0][:80]))
            continue
        ok = mine == theirs
        if ok and args.biopython:
            try:
                # Biopython keeps coordinates as 32-bit floats, so the comparison is to 0.0015 Angstrom
                other = biopython_models(path, report['format'])
                ok = len(other) == len(mine) and all(same_within(m, o) for m, o in zip(mine, other))
            except Exception as exc:
                print('biopython cannot read %s: %s' % (path, str(exc).splitlines()[0][:80]))
        if ok:
            same += 1
        else:
            differ += 1
            print('differs  %s: ours %s models %s atoms, gemmi %s models %s atoms' % (
                path, len(mine), [len(m) for m in mine][:3], len(theirs), [len(m) for m in theirs][:3]))
    print('files %d: same %d, refused %d, differ %d, gemmi cannot read %d' % (len(files), same, refused, differ, unreadable))
    return 1 if (differ or unreadable) else 0


if __name__ == '__main__':
    sys.exit(main())
