"""Exact finite illustrations of the prescribed-pair results. Python 3.10+."""
from collections import Counter
from itertools import combinations
import json


def join(rows):
    out = 0
    for row in rows:
        out |= row
    return out


def ranks(rows):
    depth = {0: 0}
    for x in sorted(set(rows) - {0}, key=int.bit_count):
        depth[x] = 1 + max(d for y, d in depth.items() if y | x == x)
    return depth


def closed(rows):
    return all(x | y in rows for x, y in combinations(rows, 2))


def pencil(b):
    line = (1 << b) - 1
    p = 1 << b
    sides = {0, line, *(line ^ (1 << i) for i in range(b))}
    return {z | t for z in sides for t in (0, p)}


def standard(lattice, a, j, optional=()):
    return ({e | s for e in lattice for s in (0, a, a | j)} |
            {j | e for e in optional}) - {0}


def margin(family, a, j):
    return sum(bool(x & a) + bool(x & j) for x in family) - len(family)


def check_upsets(b):
    lattice = pencil(b)
    a, j = 1 << (b+1), 1 << (b+2)
    nonzero = sorted(lattice - {0})
    upper = [sum(1 << k for k, f in enumerate(nonzero) if e | f == f)
             for e in nonzero]
    sizes = Counter()
    for mask in range(1 << len(nonzero)):
        if any(mask & (1 << i) and above & ~mask for i, above in enumerate(upper)):
            continue
        optional = {e for i, e in enumerate(nonzero) if mask & (1 << i)}
        family = standard(lattice, a, j, optional)
        assert closed(family) and max(ranks(family).values()) == 5
        assert margin(family, a, j) == 1
        assert {x ^ j for x in family if x & j and not x & a} == optional
        sizes[len(family)] += 1
    assert sum(sizes.values()) == 3**b + 2**(b+1) + 2
    assert set(sizes) == set(range(6*b+11, 8*b+15))
    return sum(sizes.values())


def check_rank_cases():
    lattice = pencil(2)
    a, j, z = 8, 16, 32
    rho = ranks(lattice)
    passing = higher = 0
    for mask in range(1 << 7):
        avoiding = {i for i in range(1, 8) if mask & (1 << (i-1))}
        if not closed(avoiding):
            continue
        # Common hidden label z, except at the formal bottom.
        base = {e | mark for e in lattice for mark in (a, a | j)} | avoiding
        family = {x | z for x in base}
        d = ranks(family)
        gens = [e for e in avoiding
                if not any(g | h == e for g, h in combinations(avoiding - {e}, 2))]
        passed = all(d[e | z] >= rho[e] for e in gens)
        assert passed == all(d[e | z] == rho[e] for e in avoiding)
        if passed:
            passing += 1
            higher += any(rho[e] >= 2 for e in gens)
            assert margin(family, a, j) == 1 + len(lattice - (avoiding | {0}))
    assert higher > 0
    return passing, higher


def check_boundaries():
    for b in range(2, 8):
        p, a, j, z = (1 << i for i in range(b, b+4))
        family = {r | z for r in standard(pencil(b), a, j)}
        for new, h, excess in [(p | a, 5, 1), (p-1, 5, 0), (p, 6, 0)]:
            model = family | {new}
            assert closed(model) and max(ranks(model).values()) == h
            assert margin(model, a, j) == excess
        lifted = set()
        ground = [1 << i for i in range(b+1)]
        for r in standard(pencil(b), a, j):
            s = r
            for i, e in enumerate(ground):
                if r & (a | e):
                    s |= 1 << (b+3+2*i)
                if r & (j | e):
                    s |= 1 << (b+4+2*i)
            lifted.add(s)
        cols = [frozenset(r for r in lifted if r & (1 << i))
                for i in range(join(lifted).bit_length())]
        assert len(set(cols)) == len(cols) and min(map(int.bit_count, lifted)) >= 3
        assert closed(lifted) and margin(lifted, a, j) == 1


def check_fano():
    lines = sorted({frozenset((a, b, a ^ b)) for a, b in combinations(range(1, 8), 2)},
                   key=lambda line: sorted(line))
    flats = [frozenset(), *map(lambda x: frozenset((x,)), range(1, 8)),
             *lines, frozenset(range(1, 8))]
    lattice = {sum(1 << i for i, line in enumerate(lines) if not flat <= line)
               for flat in flats}
    assert len(lattice) == 16 and closed(lattice)
    family = standard(lattice, 128, 256)
    assert max(ranks(family).values()) == 5 and margin(family, 128, 256) == 1


if __name__ == '__main__':
    counts = {b: check_upsets(b) for b in range(2, 6)}
    passing, higher = check_rank_cases()
    check_boundaries()
    check_fano()
    print(json.dumps(dict(status='passed', labeled_upsets=counts,
                          rank_passing_models=passing,
                          models_with_higher_rank_generator=higher), indent=2))
