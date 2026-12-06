"""Exact finite checks for the external-coordinate arguments in Section 9."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
import json

from check_pair import closed, join
from check_selection import intersecting_edge_sets
from check_omissions import bits


def sharp_lift():
    critical, z, u = 15, 16, 32
    p, h = 1 | 2 | 8, 1 | 4
    traces = set(range(16)) - {1}
    rows = {s | z | u for s in traces} | {z, p | u, h | z}
    sizes = Counter(s & critical for s in rows)
    assert sizes == Counter(traces) + Counter([0, p, h])
    assert closed(rows) and 0 not in rows and len(rows) == 18
    assert [sum(bool(s & i) for s in rows) for i in bits(63)] == [9, 9, 9, 9, 17, 16]
    return rows


def fiber_bounds(rows, critical, totals):
    outer = join(rows) & ~critical
    by_trace = Counter(x & critical for x in rows)
    bottom = {x for x in rows if not x & critical}
    for z in bits(join(bottom)):
        h = sum(bool(x & z) for x in bottom)
        capacity = {s: n - (h if s == 0 else 1) for s, n in by_trace.items()}
        omissions = sum(not x & z for x in rows)
        bound = max((sum(n for s, n in capacity.items() if s & p == s)
                     for p, cap in capacity.items() if cap > 0), default=0)
        assert omissions <= bound
        totals['empty_trace_bounds'] += 1
    full = [x for x in rows if x & critical == critical]
    for x, y in combinations(bits(outer), 2):
        w = x | y
        hits_top = all(row & w for row in full)
        found_marks = any(all(row & w for row in rows if row & (a | j) == a | j)
                          for a, j in combinations(bits(critical), 2))
        assert hits_top == found_marks
        totals['full_fiber_hitting_tests'] += 1
        totals['full_fiber_hitting_successes'] += hits_top


def four_coordinates(totals):
    for mask in range(1 << 14):
        family = {15} | {x for x in range(1, 15) if mask & (1 << (x - 1))}
        if not closed(family):
            continue
        totals['four_coordinate_families'] += 1
        for k in range(2, 4):
            for labels in combinations(bits(15), k):
                fiber_bounds(family, join(labels), totals)


def maximal_supports(totals):
    # The additional rows may repeat a support. Test only union-closed
    # supports; this is a necessary relaxation of full-fiber realizability.
    for k in range(3, 7):
        ground = (1 << k) - 1
        required = {ground} | {ground ^ x for x in bits(ground)}
        pairs = [a | b for a, b in combinations(bits(ground), 2)]
        for r in range(4):
            for extra in combinations_with_replacement(range(1, ground + 1), r):
                support = required | set(extra)
                if any(a | b not in support for a, b in combinations(extra, 2)):
                    continue
                no_pair = not any(all(w & s for s in support) for w in pairs)
                assert no_pair == (r == k == 3 and set(extra) == set(bits(ground)))
                totals['maximal_support_tables'] += 1
                totals['three_surplus_obstructions'] += no_pair


def single_external_rows(totals):
    # For one fixed external label the eligible critical parts are unions
    # of nonempty collections of pair traces on generators.
    for k in range(4, 8):
        ground = (1 << k) - 1
        pairs = [x | y for x, y in combinations(bits(ground), 2)]
        for edge_set in intersecting_edge_sets(pairs):
            if not edge_set:
                continue
            traces = {0}
            for edge in edge_set:
                traces |= {s | edge for s in traces}
            traces.remove(0)
            assert any(all(s & z for s in traces) or all(not s & z for s in traces)
                       for z in bits(ground))
            totals['intersecting_generator_graphs'] += 1


if __name__ == '__main__':
    counts = Counter()
    fiber_bounds(sharp_lift(), 15, counts)
    four_coordinates(counts)
    maximal_supports(counts)
    single_external_rows(counts)
    assert counts['three_surplus_obstructions'] == 1
    print(json.dumps(dict(status='passed', **counts), indent=2))
