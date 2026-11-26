"""Checks for height slack and the change-of-mark theorem."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
import random

from check_pair import closed, join, margin, pencil, ranks


def closure(seeds):
    rows = {0}
    for g in seeds:
        rows.update(x | g for x in list(rows))
    return rows - {0}


def check(family, lattice, a, j, hidden, s):
    d = ranks(family)
    rho = ranks(lattice)
    exterior = join(lattice)
    assert closed(family) and max(d.values()) <= max(rho.values()) + 2 + s
    fibers = defaultdict(set)
    both = []
    for x in family:
        mask = x & (a | j)
        if mask == 0:
            fibers[x & exterior].add(x)
        elif mask == a | j:
            both.append(x)
    assert 0 not in fibers
    assert all(d[x] >= rho[e] for e, rows in fibers.items() for x in rows)
    k = hidden.bit_count()
    cap = sum(comb(k, i) for i in range(min(s, k)+1))
    assert all(len(rows) <= cap for rows in fibers.values())
    assert margin(family, a, j) >= len(lattice) - (len(lattice)-1)*cap
    tested = 0
    if s == 1:
        for e, rows in fibers.items():
            if len(rows) < 2:
                continue
            top = join(rows)
            for f, others in fibers.items():
                dest = join(fibers[e | f])
                assert all(top | r == dest for r in others)
            varies = join(top & ~r for r in rows)
            for i in range(varies.bit_length()):
                z = 1 << i
                if z & varies and all(z & x for x in both):
                    assert max(margin(family, z, a), margin(family, z, j)) >= 1
                    tested += 1
    return tested


def sharp_cases():
    tests = Counter()
    for r in range(1, 5):
        lattice = set(range(1 << r))
        a, j = 1 << r, 2 << r
        for k in range(1, 6):
            hidden = ((1 << k)-1) << (r+2)
            for s in range(k+1):
                omissions = [i << (r+2) for i in range(1 << k) if i.bit_count() <= s]
                family = {e | m | hidden for e in lattice for m in (a, a | j)}
                family.update(e | (hidden ^ i) for e in lattice - {0} for i in omissions)
                assert max(ranks(family).values()) == r+2+s
                assert margin(family, a, j) == len(lattice)-(len(lattice)-1)*len(omissions)
                tests['switch_tests'] += check(family, lattice, a, j, hidden, s)
                tests['sharp_examples'] += 1
    return tests


def varied_cases():
    tests = Counter()
    rng = random.Random(4117)
    lattice = pencil(2)
    a, j, hidden = 8, 16, 96
    seeds = [e | a | j | hidden for e in lattice] + [a | hidden]
    atoms = (1, 2, 4)
    optional = [e | inner for e in atoms for inner in (0, 32, 64, 96)]
    mixed = [e | m | inner for e in sorted(lattice - {0})
             for m in (a, j, a | j) for inner in (0, 32, 64)]
    for _ in range(600):
        chosen = rng.sample(optional, rng.randint(4, 9)) + rng.sample(mixed, 2)
        family = closure(seeds + chosen)
        if max(ranks(family).values()) <= 6:
            tests['switch_tests'] += check(family, lattice, a, j, hidden, 1)
            tests['sampled_families'] += 1
    return tests


if __name__ == '__main__':
    counts = sharp_cases() + varied_cases()
    assert counts['switch_tests'] and counts['sampled_families']
    print(dict(status='passed', **counts))
