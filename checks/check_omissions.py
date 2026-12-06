"""Finite checks for Section 7. Coordinates and omission sets are bit masks."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations
import json

from check_pair import closed, join, ranks


def bits(mask):
    return [1 << i for i in range(mask.bit_length()) if mask & (1 << i)]


def deficiency(long_side, short_side):
    """Unmatched short-side rows when a disjoint omission pair is an edge."""
    neighbors = [[i for i, x in enumerate(long_side) if not x & y]
                 for y in short_side]
    owners = {}

    def augment(j, seen):
        for i in neighbors[j]:
            if i in seen:
                continue
            seen.add(i)
            if i not in owners or augment(owners[i], seen):
                owners[i] = j
                return True
        return False

    for j in range(len(short_side)):
        augment(j, set())
    return len(short_side) - len(owners)


def validate(rows, core, counts, expected=None):
    a, j = 1, 2
    ground = join(rows)
    exterior = ground ^ core
    lattice = {x ^ core for x in rows if x & core == core}
    # The examples below use a Boolean exterior. Check its rank, the chain
    # A < Q, and the generator condition before applying the statements.
    assert closed(rows) and 0 not in rows and core in rows
    assert any(x & a and x & core == x and x != core and not x & j for x in rows)
    assert len(lattice) == 2 ** exterior.bit_count()
    if max(ranks(rows).values()) > exterior.bit_count() + 3:
        return
    cells = [sorted(x for x in rows if x & 3 == i) for i in range(4)]
    avoid, left, right, both = cells
    if any(not x & exterior for x in avoid):
        return
    for x in avoid:
        if join(y for y in avoid if y != x and y & x == y) != x:
            if (x & exterior).bit_count() > 1:
                return
    counts['rank_models'] += 1
    fibers = defaultdict(list)
    for x in avoid:
        fibers[x & exterior].append(x)
    examples = [x for x in both if x & core != core]
    missing = len(lattice) - 1 - len(fibers)
    unrepairable = []
    images = set()
    varying = 0
    for e, fiber in fibers.items():
        top = join(fiber)
        assert top in fiber
        used = 0
        for x in fiber:
            if x == top:
                continue
            block = top ^ x
            assert not block & used
            used |= block
            witnesses = [s for s in examples if not s & exterior & ~e and block & ~s]
            if witnesses:
                image = x | witnesses[0]
                assert image in examples and image not in images
                images.add(image)
            else:
                unrepairable.append((e, block))
        varying |= used
    assert len(both) - len(avoid) >= 1 + missing - len(unrepairable)
    counts['witnessed_rows'] += len(images)
    coordinates = bits(ground)
    freq = {z: sum(bool(x & z) for x in rows) for z in coordinates}
    columns = {tuple(x for x in sorted(rows) if x & z) for z in coordinates}
    if len(columns) != len(coordinates) or not varying:
        return
    if freq[a] < freq[j] or any(freq[z] > freq[j] for z in coordinates if z > j):
        return
    counts['top_pair_models'] += 1
    counts['unequal_top_pair_models'] += freq[a] > freq[j]
    size, c = len(lattice), len(examples)
    t, k, d = freq[a], freq[a] - freq[j], len(rows) - 2 * freq[a]
    y = len(right)
    assert len(left) == y + k and len(avoid) == size + c + d + k
    maximal_avoiders = {z: join(x for x in rows if not x & z)
                        for z in coordinates if z > j}
    assert len(set(maximal_avoiders.values())) == len(maximal_avoiders)
    assert all(x in both for x in maximal_avoiders.values())
    assert all(maximal_avoiders[z] in examples for z in bits(core ^ 3))
    local_slack = {}
    for z in bits(varying):
        u, ell, r, w = (sum(not x & z for x in cell) for cell in cells)
        s = size - 1 - u
        local_slack[z] = t - freq[z] + s
        assert s >= sum(bool(e & ~maximal_avoiders[z]) for e in lattice)
        assert ell + r - (y + k) == 1 + d + c - w + local_slack[z]
        for e, block in unrepairable:
            if not z & block:
                continue
            available = sum(freq[p] - sum(bool(h & p) for h in avoid)
                            - sum(bool(h & p) for h in lattice) for p in bits(exterior ^ e))
            assert available >= 1 + c + d + local_slack[z]
            counts['exterior_capacity_checks'] += 1
    for n in range(1, len(bits(varying)) + 1):
        for coords in combinations(bits(varying), n):
            mask = join(coords)
            omissions = [(mask & ~x).bit_count() for x in examples]
            omega = max(omissions, default=0)
            incidence = sum(omissions)
            eta = deficiency([mask & ~x for x in left], [mask & ~x for x in right])
            universal = []
            for side in (left, right):
                forced = {e | (x & exterior) for e, fiber in fibers.items()
                          if len(fiber) > 1 for x in side}
                covered = [x for x in side if x & mask == mask]
                assert forced <= {x & exterior for x in covered}
                universal.append(len(covered))
            assert eta <= max(0, y - sum(universal))
            slack = sum(local_slack[z] for z in coords)
            assert omega * eta >= n * (1 + d + c) - incidence + slack
            assert omega * (c + eta) >= n * (c + 1 + d) + slack
            ties = sum(freq[x] == freq[z] for x, z in combinations(coords, 2))
            assert n * c - incidence >= n * (n - 1) // 2 + ties
            counts['matching_bounds'] += 1
            if expected is not None and mask == varying:
                assert (c, y, k, d, omega, eta, slack) == expected


def rendered_table():
    sections = {0: [1, 7], 8: [0, 1, 3, 4, 5, 7], 16: [2, 3, 7],
                24: [2, 3, 6, 7]}
    return {e | x for e, section in sections.items() for x in section}


def unrestricted(rows, a, j, core, w, counts):
    """Theorem 7.5. Uses actual rows, even at the empty trace."""
    exterior = join(rows) ^ core
    trace = {x & exterior for x in rows}
    assert {core | e for e in trace} <= rows
    both = [x for x in rows if x & (a | j) == a | j]
    left = [x for x in rows if x & (a | j) == a]
    right = [x for x in rows if x & (a | j) == j]
    avoiding = [x for x in rows if not x & (a | j)]
    exceptions = [x for x in both if x & core != core]
    counts_per_row = [(w & ~x).bit_count() for x in exceptions]
    omega = max(counts_per_row, default=0)
    eta = deficiency([w & ~x for x in left], [w & ~x for x in right])
    t = len(both) + len(left)
    d, v = len(rows) - 2 * t, w.bit_count()
    h = repeats = delta = 0
    for z in bits(w):
        by_trace = Counter(x & exterior for x in avoiding if not x & z)
        h += sum(e != 0 and not by_trace[e] for e in trace)
        repeats += by_trace[0] + sum(max(0, by_trace[e] - 1) for e in trace if e)
        delta += t - sum(bool(x & z) for x in rows)
    rhs = v * (1 + d + len(exceptions)) - sum(counts_per_row) + delta + h
    assert omega * eta + repeats >= rhs
    if omega <= 1:
        assert eta + repeats >= v * (1 + d) + (v - 1) * (core ^ (a | j)).bit_count() + delta + h
    counts['unrestricted_tests'] += 1
    counts['unrestricted_with_repeats'] += repeats > 0
    return repeats, h, eta, rhs


def four_coordinates(counts):
    # Every nonempty-set family on four labeled coordinates with full union
    # contains 15 if it is union-closed. Check every admissible Q and W.
    ground = 15
    for mask in range(1 << 14):
        rows = {ground} | {x for x in range(1, ground) if mask & (1 << (x - 1))}
        if not closed(rows):
            continue
        cols = {z: frozenset(x for x in rows if x & z) for z in bits(ground)}
        if len(set(cols.values())) != 4:
            continue
        counts['four_coordinate_separating_families'] += 1
        for a, j in combinations(bits(ground), 2):
            if len(cols[a]) < len(cols[j]):
                a, j = j, a
            if any(len(cols[z]) > len(cols[j]) for z in bits(ground ^ (a | j))):
                continue
            for core in cols[a] & cols[j]:
                hidden = core ^ (a | j)
                w = hidden
                while w:
                    unrestricted(rows, a, j, core, w, counts)
                    w = (w - 1) & hidden


def section_models(counts):
    # Exhaust all choices of the three other trace sections over a fixed
    # empty section {a,Q}. Closing each section against {a,Q} is necessary.
    zero = {1, 7}
    options = []
    for mask in range(256):
        section = frozenset(i for i in range(8) if mask & (1 << i))
        if 7 in section and closed(section) and all(x | 1 in section for x in section):
            options.append(section)
    for top in options:
        stable = [s for s in options if all(x | h in top for x in s for h in top)]
        for p in stable:
            for q in stable:
                if all(x | h in top for x in p for h in q):
                    rows = zero | {8 | x for x in p} | {16 | x for x in q} | {24 | x for x in top}
                    counts['four_section_families'] += 1
                    validate(rows, 7, counts)


def examples(counts):
    base = rendered_table()
    assert [sum(bool(x & z) for x in base) for z in bits(31)] == [10, 10, 7, 10, 7]
    for b in range(4):
        rows = {(e << 5) | x for e in range(1 << b) for x in base | {0}} - {0}
        assert max(ranks(rows).values()) == 5 + b and 3 not in rows
        validate(rows, 7, counts, (3, 3, 0, -5, 1, 1, 5) if b == 0 else None)
        n = 1 << b
        assert unrestricted(rows, 1, 2, 7 | ((n - 1) << 5), 4, counts) == (
            2 * (n - 1), 2, n, 3 * n - 2)
    # Two varying coordinates share exceptional omissions. The two
    # proper rows at p miss disjoint blocks in the same multiple fiber.
    rows = {e | mark | hidden for e in (0, 16, 32, 48) for mark in (1, 2, 3)
            for hidden in (4, 8, 12)}
    rows |= {3 | e for e in (16, 32, 48)} | {16 | h for h in (4, 8, 12)}
    validate(rows, 15, counts)


def mixed_patterns(counts):
    # Independent of realizability by a set family. Exhaust the two-label
    # omission multisets with 3 short rows and either 3 or 4 long rows.
    for length in (3, 4):
        for left in combinations_with_replacement(range(4), length):
            for right in combinations_with_replacement(range(4), 3):
                best = min(sum(bool(x & z) for x, z in zip(p, right))
                           for p in permutations(left, len(right)))
                assert deficiency(left, right) == best
                assert best <= max(0, len(right) - left.count(0) - right.count(0))
                counts['abstract_matching_instances'] += 1
                if any(x & z == 3 for x in left for z in right):
                    continue
                ell = [sum(bool(x & z) for x in left) for z in (1, 2)]
                r = [sum(bool(x & z) for x in right) for z in (1, 2)]
                if all(l + h > length for l, h in zip(ell, r)):
                    assert (3 in left) == (sum(ell) > length)
                    assert (3 in left) != (3 in right)
                    counts['strict_threshold_instances'] += 1


if __name__ == '__main__':
    totals = Counter()
    examples(totals)
    section_models(totals)
    four_coordinates(totals)
    mixed_patterns(totals)
    assert all(totals[key] for key in ('unequal_top_pair_models', 'exterior_capacity_checks',
                                      'strict_threshold_instances'))
    print(json.dumps(dict(status='passed', **totals), indent=2))
