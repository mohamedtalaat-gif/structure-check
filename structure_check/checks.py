"""
The checks that both formats share, run on the atoms the readers return: identity inside a model, the same atoms in every
model, and the distance between heavy atoms. All of them use whole numbers only. MIT licence.
"""
from .rules import FIXED, HYDROGEN


def identity(models, ctx):
    """Every model has atoms, and no two atoms of one model have the same identity."""
    add = ctx.add
    if not any(models):
        add('no-atoms', None)
    else:
        for m in models:
            if not m:
                add('no-atoms', None, value='a model without atoms')
                continue
            seen = {}
            for a in m:
                first = seen.get(a.key)
                if first is None:
                    seen[a.key] = a.line
                else:
                    add('duplicate-atom', a.line, value='same as line %d' % first)
    ctx.ran.add('identity')


def _order(a):
    """A sort key for an atom. A part of the identity may be None (an mmCIF row without a label sequence number), and None
    cannot be compared with a number, so each part is paired with whether it is there."""
    return tuple((p is not None, '' if p is None else p) for p in a.key), a.res_name, a.element


def same_atoms(models, ctx):
    """Every model holds the same atoms as the first one, in any order."""
    add = ctx.add
    if len(models) > 1:
        ref = sorted(_order(a) for a in models[0])
        for m in models[1:]:
            if sorted(_order(a) for a in m) != ref:
                add('models-differ', m[0].line if m else None, value='model %d' % m[0].model if m else None)
    ctx.ran.add('models')


def distances(models, ctx):
    """
    No two heavy atoms of one model are closer than 0.5 Angstrom, strictly. Two atoms that both have an alternate location
    indicator and different ones are never compared. The test is exact: whole micro-Angstrom, squared, compared with the
    square of the limit. The scan stops after `max_close_pairs` pairs and the report then says that the scan was stopped.
    """
    add = ctx.add
    limit = FIXED['min_heavy_distance_um']
    lim2 = limit * limit
    cap = ctx.limits['max_close_pairs']
    found = 0
    for m in models:
        grid = {}
        for a in m:
            if a.element in HYDROGEN:
                continue
            cx, cy, cz = a.x // limit, a.y // limit, a.z // limit
            for gx in (cx - 1, cx, cx + 1):
                for gy in (cy - 1, cy, cy + 1):
                    for gz in (cz - 1, cz, cz + 1):
                        for b in grid.get((gx, gy, gz), ()):
                            if a.alt and b.alt and a.alt != b.alt:
                                continue
                            d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
                            if d2 < lim2:
                                add('atoms-too-close', a.line,
                                    value='lines %d and %d, %.3f A apart' % (b.line, a.line, d2 ** 0.5 / 1e6))
                                found += 1
                                if found >= cap:
                                    ctx.problems.stopped = True     # the list of pairs is cut here, and the report says so
                                    return
            grid.setdefault((cx, cy, cz), []).append(a)
    ctx.ran.add('distances')
