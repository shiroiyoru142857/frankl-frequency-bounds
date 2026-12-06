"""Exact checks for the numerical transfer test in Section 10."""
from collections import Counter
from itertools import combinations
from random import Random
import json

from check_omissions import bits, deficiency
from check_pair import closed, join
from check_slack import closure


def check_choice(rows, a, j, x, y, counts):
    w, marks = x | y, a | j
    right = [r for r in rows if r & marks == a]
    left = [r for r in rows if r & marks == j]
    if len(right) != len(left) or any(not r & w for r in rows if r & a):
        return
    candidates = [r for r in rows if r & (marks | w) == marks | w]
    eta = deficiency([w & ~r for r in left], [w & ~r for r in right])
    avoiding = {0} | {r for r in rows if not r & marks}
    h0 = sum(not r & w for r in avoiding) - 1
    d0 = sum(not r & a and r & w == w for r in rows)
    freq = {i: sum(bool(r & i) for r in rows) for i in (x, y)}
    lower = 1 + len(rows) - freq[x] - freq[y] + d0 + abs(h0 + 1 - len(candidates))
    least = join(rows)
    successes = []
    tracked = marks | w
    for q in candidates:
        least &= q
        repeats = 0
        for z in (x, y):
            omitting = [r for r in avoiding if not r & z]
            loss = len(omitting) - len({r & ~q for r in omitting})
            extra = q & ~tracked
            if extra.bit_count() == 1:
                traces = {r & ~tracked for r in omitting}
                toggles = sum(not e & extra and e | extra in traces for e in traces)
                assert loss == len(omitting) - len(traces) + toggles
                counts['one_auxiliary_identities'] += 1
            repeats += loss
        assert eta + repeats >= lower
        counts['candidate_bounds'] += 1
        if eta + repeats <= 3:
            successes.append((q, eta, repeats))
    if len(rows) % 2 or 2 * max(freq.values()) >= len(rows):
        return
    counts['even_below_half_choices'] += 1
    images = {least | r for r in avoiding}
    bijective = images == set(candidates) and len(images) == len(avoiding)
    forcing = any(all(r & a for r in rows if r & z)
                  and sum(not r & z for r in right) <= 3 for z in (x, y))
    predicted = (least in rows and all(f == len(rows) // 2 - 1 for f in freq.values())
                 and all(not r & w for r in avoiding) and bijective and forcing)
    assert successes == ([(least, 3, 0)] if predicted else [])
    counts['rigid_successes'] += predicted


def inspect(rows, counts):
    ground = join(rows)
    labels = bits(ground)
    cols = {i: frozenset(r for r in rows if r & i) for i in labels}
    for a, j in combinations(labels, 2):
        if len(cols[a]) != len(cols[j]):
            continue
        for x, y in combinations(bits(ground ^ (a | j)), 2):
            check_choice(rows, a, j, x, y, counts)
            check_choice(rows, j, a, x, y, counts)
    for x in labels:
        free = rows - cols[x]
        pairs = {r for r in free if r | x in rows}
        assert len({r & ~x for r in rows}) == len(rows) - len(pairs)
        if pairs:
            assert join(free) in pairs
        for z in labels:
            if z != x and cols[x] <= cols[z]:
                assert len(pairs) <= len(cols[z]) - len(cols[x])
                counts['domination_counts'] += 1


def thin_graphs(counts):
    for b in (5, 6, 7):
        vertices = bits((1 << b) - 1)
        edges = [u | v for u, v in combinations(vertices, 2)]
        marks = [1 << (b + i) for i in range(len(edges))]
        rows = {s | join(mark for edge, mark in zip(edges, marks) if s & edge)
                for s in range(1, 1 << b)}
        assert closed(rows)
        full = [r for r in rows if r & join(marks) == join(marks)]
        assert len(full) == b + 1
        for w, a in zip(edges, marks):
            for j in marks:
                if j == a:
                    continue
                left = [w & ~r for r in rows if r & (a | j) == j]
                right = [w & ~r for r in rows if r & (a | j) == a]
                assert deficiency(left, right) == 1 << (b - 3)
                counts['thin_graph_matchings'] += 1


def equality_subfamilies(family, counts):
    # All nonempty subfamilies retaining the top row of the equality
    # example. Filter by closure and the hypotheses on the fixed labels.
    top = join(family)
    rest = sorted(family - {top})
    for mask in range(1 << len(rest)):
        rows = {top} | {s for i, s in enumerate(rest) if mask & (1 << i)}
        if closed(rows):
            check_choice(rows, 1, 2, 4, 8, counts)
            counts['equality_example_subfamilies'] += 1


def equality_extensions(family, counts):
    universe = join(family)
    optional = [s for s in range(1, universe + 1)
                if s not in family and (not s & 1 or s & 12)]
    tested = set()
    for chosen in combinations(optional, 2):
        enlarged = set(family)
        for seed in chosen:
            enlarged |= {seed} | {s | seed for s in enlarged}
        key = frozenset(enlarged)
        if key not in tested:
            tested.add(key)
            check_choice(enlarged, 1, 2, 4, 8, counts)
    counts['distinct_two_seed_extensions'] += len(tested)


if __name__ == '__main__':
    totals = Counter()
    for mask in range(1 << 14):
        rows = {15} | {i for i in range(1, 15) if mask & (1 << (i - 1))}
        if closed(rows):
            inspect(rows, totals)
            totals['four_coordinate_families'] += 1
    rng = Random(9410)
    for k in (5, 6):
        for _ in range(500):
            inspect(closure(rng.sample(range(1, 1 << k), rng.randint(4, 12))), totals)
    equality = closure([2, 18, 21, 27, 32, 41])
    assert len(equality) == 16
    old = totals['rigid_successes']
    check_choice(equality, 1, 2, 4, 8, totals)
    assert totals['rigid_successes'] == old + 1
    equality_subfamilies(equality, totals)
    equality_extensions(equality, totals)
    doubled = equality | {r | 64 for r in equality}
    assert closed(doubled) and len(doubled) == 32
    left = [12 & ~r for r in doubled if r & 3 == 2]
    right = [12 & ~r for r in doubled if r & 3 == 1]
    assert deficiency(left, right) == 6
    avoid = {0} | {r for r in doubled if not r & 3}
    assert all(not r & 12 for r in avoid) and len({r & ~31 for r in avoid}) == len(avoid)
    check_choice(doubled, 1, 2, 4, 8, totals)
    thin_graphs(totals)
    print(json.dumps(dict(status='passed', **totals), indent=2))
