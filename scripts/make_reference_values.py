"""
Writes the reference values of tests/test_reference.py: what gemmi (and Biopython, where it can read the file) reads from the
valid fixture files, so that the tests can compare structure-check with another reader without needing either package.

It also writes four more valid files, made by gemmi and by Biopython from the made-up structure, so that the tests read files
that two other programs wrote. Run it from the root of the repository with a Python that has gemmi and Biopython:

    python scripts/make_fixtures.py
    python scripts/make_reference_values.py

MIT licence.
"""
import hashlib
import json
import os
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)

import gemmi  # noqa: E402
from Bio.PDB import MMCIFIO, MMCIFParser, PDBIO, PDBParser  # noqa: E402
import Bio  # noqa: E402

FIX = os.path.join(ROOT, 'tests', 'fixtures')


def atoms_digest(models):
    """SHA-256 of the sorted (element, x, y, z) lines of every model, coordinates as whole micro-Angstrom."""
    h = hashlib.sha256()
    for m in models:
        for line in sorted('%s %d %d %d' % a for a in m):
            h.update((line + '\n').encode())
        h.update(b'--\n')
    return h.hexdigest()


def gemmi_models(path):
    st = gemmi.read_structure(path)
    return [[(a.element.name.upper(), round(a.pos.x * 1e6), round(a.pos.y * 1e6), round(a.pos.z * 1e6))
             for chain in model for res in chain for a in res] for model in st]


def bio_count(path, cif):
    st = (MMCIFParser(QUIET=True) if cif else PDBParser(QUIET=True)).get_structure('x', path)
    return [sum(len(a.disordered_get_list()) if a.is_disordered() else 1 for a in model.get_atoms()) for model in st]


def main():
    # files written by other programs from the made-up structure
    src = os.path.join(FIX, 'valid', 'three_models.pdb')
    st = gemmi.read_structure(src)
    st.write_pdb(os.path.join(FIX, 'valid', 'written_by_gemmi.pdb'))
    st.setup_entities()      # without this gemmi writes '.' for label_asym_id and structure-check refuses the file
    st.make_mmcif_document().write_file(os.path.join(FIX, 'valid', 'written_by_gemmi.cif'))
    bio = PDBParser(QUIET=True).get_structure('x', os.path.join(FIX, 'valid', 'single.pdb'))
    io = PDBIO()
    io.set_structure(bio)
    io.save(os.path.join(FIX, 'valid', 'written_by_biopython.pdb'))
    io = MMCIFIO()
    io.set_structure(bio)
    io.save(os.path.join(FIX, 'valid', 'written_by_biopython.cif'))

    out = {'readers': {'gemmi': gemmi.__version__, 'biopython': Bio.__version__}, 'files': {}}
    for name in sorted(os.listdir(os.path.join(FIX, 'valid'))):
        path = os.path.join(FIX, 'valid', name)
        models = gemmi_models(path)
        first = models[0]
        elements = {}
        for e, *_ in first:
            elements[e] = elements.get(e, 0) + 1
        out['files']['valid/' + name] = {
            'models': len(models), 'atoms': sum(len(m) for m in models), 'atoms_per_model': len(first),
            'elements': {k: elements[k] for k in sorted(elements)}, 'atoms_sha256': atoms_digest(models),
            'biopython_atoms_per_model': bio_count(path, name.endswith('.cif')),
        }
    with open(os.path.join(FIX, 'reference-values.json'), 'w') as f:
        json.dump(out, f, sort_keys=True, indent=1)
        f.write('\n')
    print('wrote reference values for %d files' % len(out['files']))


if __name__ == '__main__':
    main()
