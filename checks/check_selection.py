"""Independent finite checks for the selection criteria in Section 8."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import comb

from check_pair import closed, join
from check_omissions import bits, deficiency


def generators(rows):
    return {x for x in rows if join(y for y in rows if y != x and y & x == y) != x}


def direct_repeats(avoiding, q, z):
    sizes = Counter(x & ~q for x in avoiding if not x & z)
    return sizes[0] + sum(n - 1 for e, n in sizes.items() if e)


def two_label_formula(left, right, w):
    z, u = bits(w)
    if any(x & w == 0 for x in right):
        left, right = right, left
    assert all(x & w for x in right)
    y = len(right)
    rz, ru = (sum(not x & i for x in right) for i in (z, u))
    lz, lu = (sum(not x & i for x in left) for i in (z, u))
    s = sum(not x & w for x in left)
    return max(0, rz + lz - y, ru + lu - y, rz + ru + s - y)


def four_coordinates(counts):
    ground = 15
    for mask in range(1 << 14):
        rows = {ground} | {x for x in range(1, ground) if mask & (1 << (x - 1))}
        if not closed(rows):
            continue
        cols = {z: frozenset(x for x in rows if x & z) for z in bits(ground)}
        if len(set(cols.values())) < 4:
            continue
        gens = generators(rows)
        counts['four_coordinate_families'] += 1
        for a, j in combinations(bits(ground), 2):
            if len(cols[a]) < len(cols[j]):
                a, j = j, a
            hidden = ground ^ (a | j)
            if max(len(cols[z]) for z in bits(hidden)) > len(cols[j]):
                continue
            both = cols[a] & cols[j]
            avoid = rows - (cols[a] | cols[j])
            left, right = cols[a] - both, cols[j] - both
            for w in (*bits(hidden), hidden):
                if w == hidden:
                    sparse = all(x & w for x in both)
                    assert sparse == any(all(g & w for g in gens if g & i) for i in (a, j))
                    if not sparse:
                        continue
                eta = deficiency([w & ~x for x in left], [w & ~x for x in right])
                if w == hidden and len(left) == len(right):
                    assert eta == two_label_formula(left, right, w)
                    counts['two_label_hall_checks'] += 1
                elif w.bit_count() == 1:
                    assert eta == max(0, sum(not x & w for x in left | right) - len(left))
                candidates = {q for q in both if q & w == w}
                costs = {q: sum(direct_repeats(avoid, q, z) for z in bits(w))
                         for q in candidates}
                mins = {q for q in candidates if not any(p != q and p & q == p for p in candidates)}
                assert min(costs.values()) == min(costs[q] for q in mins)
                for q in candidates:
                    assert all(costs[p] <= costs[q] for p in candidates if p & q == p)
                for q in mins:
                    suppliers = [next(g for g in gens if g & q == g and g & z)
                                 for z in bits(a | j | w)]
                    assert join(suppliers) == q
                counts['selection_checks'] += 1
                if eta + min(costs.values()) < w.bit_count() ** 2:
                    counts['certifying_mark_and_hidden_choices'] += 1


def intersecting_edge_sets(edges):
    yield ()
    for i, edge in enumerate(edges):
        compatible = [other for other in edges[i+1:] if edge & other]
        for tail in intersecting_edge_sets(compatible):
            yield (edge, *tail)


def critical_traces(counts):
    # Generate every support system of singleton and pair traces with
    # full ground and no disjoint generator edges. These are abstract
    # trace systems; critical frequencies are not imposed in this check.
    for k in (4, 5, 6):
        ground = (1 << k) - 1
        pairs = [x | y for x, y in combinations(bits(ground), 2)]
        for edges in intersecting_edge_sets(pairs):
            for singles in range(1 << k):
                supports = (*bits(singles), *edges)
                if join(supports) != ground:
                    continue
                traces = {0}
                for g in supports:
                    traces |= {s | g for s in traces}
                # Direct test on double-containing rows, without a
                # generator-neighborhood test or classification.
                obstructs = all(any(s & p == p and not s & w for s in traces)
                                for p in pairs for w in pairs if not p & w)
                full = len(traces) == 1 << k
                star = False
                if not full:
                    missing = [z for z in bits(ground) if z not in traces]
                    if len(missing) == 1:
                        c = missing[0]
                        partners = join(g ^ c for g in edges if g & c)
                        star = (partners.bit_count() >= 3 and all(g & c for g in edges)
                                and all((s in traces) == (not s & c or bool(s & partners))
                                        for s in range(1 << k)))
                assert obstructs == (full or star)
                counts['abstract_generator_systems'] += 1
                counts['full_trace_obstructions'] += full
                counts['star_trace_obstructions'] += star


def upper_tails(counts):
    for n in range(8, 12):
        rows = {x for x in range(1 << n) if x.bit_count() >= 4}
        left = {x for x in rows if x & 3 == 1}
        right = {x for x in rows if x & 3 == 2}
        avoid = {x for x in rows if not x & 3}
        z = 4
        assert all(x | z in side for side in (left, right) for x in side)
        if n == 8:
            assert deficiency([z & ~x for x in left], [z & ~x for x in right]) == 0
        costs = [direct_repeats(avoid, q, z) for q in rows if q & 7 == 7]
        expected = sum(comb(n - 4, i) for i in range(4, n - 3))
        assert min(costs) == expected
        assert 2 * sum(bool(x & 1) for x in rows) - len(rows) == comb(n-1, 3)
        counts['tail_minimum_' + str(n)] = expected


def joint_example():
    rows = {0}
    for g in (1 | 4, 1 | 8, 2 | 16, 2 | 32):
        rows |= {x | g for x in rows}
    rows.remove(0)
    left, right = ({x for x in rows if x & 3 == i} for i in (1, 2))
    assert [sum(bool(x & z) for x in rows) for z in bits(63)] == [12, 12, 8, 8, 8, 8]
    assert all(x & 3 for x in rows)
    for w in (4, 8, 16, 32, 48):
        assert deficiency([w & ~x for x in left], [w & ~x for x in right]) == (2 if w == 48 else 1)
    assert 55 in rows and all(x & 48 for x in rows if x & 3 == 3)


def mixed_tables(counts):
    for y in (1, 2, 3, 4):
        types = list(combinations_with_replacement(range(4), y))
        for left in types:
            for right in types:
                if 0 in left and 0 in right:
                    continue
                actual = min(sum(x | z != 3 for x, z in zip(partners, right))
                             for partners in permutations(left))
                assert two_label_formula(left, right, 3) == actual
                counts['abstract_hall_tables'] += 1
                counts['abstract_positive_deficiencies'] += actual > 0


def balanced_star_tables(counts):
    # We test trace multiplicities, without asserting an ambient realization.
    for k in range(4, 11):
        for p in range(3, k):
            neighbors = (1 << (p + 1)) - 2
            g = 1 << (k - p - 1)
            b = (p * g + p - 2) // (p - 1)
            table = Counter({s: 1 for s in range(1 << k) if not s & 1 or s & neighbors})
            extra = [1] * b
            position = 0
            for z in bits(neighbors):
                for _ in range(b - g):
                    extra[position % b] |= z
                    position += 1
            for z in bits(((1 << k) - 1) ^ (1 | neighbors)):
                for i in range(b - g // 2):
                    extra[i] |= z
            assert all(row in table for row in extra)
            table.update(extra)
            table[0] += b - g
            total = sum(table.values())
            assert total == (1 << k) + 2 * (b - g)
            assert all(2 * sum(n for s, n in table.items() if s & z) == total
                       for z in bits((1 << k) - 1))
            assert sum(n - 1 for s, n in table.items() if s & 1) == b
            counts['balanced_star_tables'] += 1


if __name__ == '__main__':
    counts = Counter()
    four_coordinates(counts)
    critical_traces(counts)
    upper_tails(counts)
    joint_example()
    mixed_tables(counts)
    balanced_star_tables(counts)
    assert counts['two_label_hall_checks'] and counts['star_trace_obstructions']
    print(json.dumps(dict(status='passed', **counts), indent=2))
