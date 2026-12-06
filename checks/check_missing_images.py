"""Exact local checks for Section 12. All families used for checks are ordinary families."""
from collections import Counter
from itertools import combinations
from random import Random

from check_cover_endpoints import bits, cover_size, generators
from check_omissions import deficiency
from check_pair import closed, join
from check_slack import closure


def missing_images(rows, counts):
    ground = bits(join(rows))
    for a in ground:
        for j in ground:
            if a == j:
                continue
            right = [r for r in rows if r & (a | j) == a]
            left = [r for r in rows if r & (a | j) == j]
            if len(right) != len(left):
                continue
            avoiding = {0} | {r for r in rows if not r & (a | j)}
            for x, y in combinations([i for i in ground if i not in (a, j)], 2):
                w = x | y
                if any(not r & w for r in rows if r & a):
                    continue
                tracked = a | j | w
                candidates = {r for r in rows if r & tracked == tracked}
                bottom = {r for r in avoiding if not r & w}
                eta = deficiency([w & ~r for r in left], [w & ~r for r in right])
                d0 = sum(not r & a and r & w == w for r in rows)
                base = 1 + len(rows) + d0 - sum((r & w).bit_count() for r in rows)
                for q in candidates:
                    images = {q | r for r in bottom}
                    assert images <= candidates
                    e, g = len(bottom) - len(images), len(candidates - images)
                    cost = eta
                    eleven = {r for r in rows if r & (a | j) == a | j}
                    missed_from_eleven = sum(q & ~r != 0 for r in eleven)
                    for z in (x, y):
                        domain = {r for r in avoiding if not r & z}
                        loss = len(domain) - len({q | r for r in domain})
                        assert loss >= len(domain) - len(eleven) + missed_from_eleven
                        cost += loss
                    assert cost >= base + e + g
                    counts["missing_image_bounds"] += 1
                    if min(e, g) > 0:
                        counts["strict_improvements_over_absolute_difference"] += 1


def p_free_completions(counts):
    for k in range(4, 9):
        critical = (1 << k) - 1
        a, j, b, *other = bits(critical)
        x, y, p, s, u = [1 << (k + i) for i in range(5)]
        seeds = [a | x | s, a | x | p, j | s | u, j | y | p,
                 b | y | s, b | x | p, *(i | s | u for i in other)]
        rows = closure(seeds)
        tracked = a | j | x | y
        assert all(r & (x | y) for r in rows if r & a)
        assert tracked | p in rows
        assert cover_size(generators(rows), critical) == k
        missing = {r for r in rows if r & tracked == tracked and not r & p}
        assert len(missing) == 1 << (k - 3)
        eleven = {r for r in rows if r & (a | j) == a | j}
        assert len({r for r in eleven if (tracked | p) & ~r}) >= (1 << (k - 2)) + 2
        counts["sharp_p_free_completion_counts"] += 1


def avoiding_blocks(counts):
    # P consists of p,q. The omitted block z is indivisible in the avoiding slice.
    b, c, d, p, q, z = [1 << i for i in range(6)]
    for nt in (0, 1, 2):
        for labels in combinations((b, c, d), nt):
            triples = [i | p | q for i in labels]
            assert len(closure(triples)) <= 3
            if d not in labels:
                continue
            optional = [z | d | s for s in (0, p, q, p | q)]
            for mask in range(1, 1 << len(optional)):
                rows = closure(triples + [g for i, g in enumerate(optional) if mask >> i & 1])
                assert sum(bool(r & z) for r in rows) <= 5
                assert len(rows) <= 8
                counts["avoiding_block_models"] += 1
                counts["maximum_avoiding_block_size"] = max(
                    counts["maximum_avoiding_block_size"], len(rows))


def two_supports(counts):
    # Two critical supports on the x side and one on the y side.
    # Vary auxiliary coordinates, retaining the cases with exactly three double rows.
    b, c, d, x, y, p, u = [1 << i for i in range(7)]
    for other_x in (c | x | p, c | x | u, c | x | p | u):
        for other_y in (d | y | p, d | y | u, d | y | p | u):
            extra = [p | u, b | p | u, c | p | u, d | p | u]
            for mask in range(1 << len(extra)):
                rows = closure([b | x | p, other_x, other_y,
                                *(g for i, g in enumerate(extra) if mask >> i & 1)])
                double = {r for r in rows if r & (x | y) == x | y}
                if len(double) != 3:
                    continue
                assert {r & (b | c | d) for r in double} == {b | d, c | d, b | c | d}
                assert sum(bool(r & y) and not r & b for r in rows) <= 5
                counts["two_support_models"] += 1


def exterior_pairs(q, counts):
    # h_E is the number of singleton-critical triples with external pair E.
    # Enumerate all labeled multigraphs of maximum degree two.
    pairs = list(combinations(range(q), 2))
    degrees = [0] * q

    def visit(index, unions):
        if index == len(pairs):
            assert unions <= (3 * q) // 2
            counts[f"exterior_pair_tables_q{q}"] += 1
            counts[f"maximum_pair_unions_q{q}"] = max(counts[f"maximum_pair_unions_q{q}"], unions)
            return
        i, j = pairs[index]
        for h in range(3 - max(degrees[i], degrees[j])):
            degrees[i] += h
            degrees[j] += h
            visit(index + 1, unions + (1 << h) - 1)
            degrees[i] -= h
            degrees[j] -= h

    visit(0, 0)


def triangle_rows(counts):
    edges = [3, 5, 6]
    for n in range(4):
        for chosen in combinations(edges, n):
            for h in range(3):
                for labels in combinations((1, 2, 4, 8, 16), h):
                    assert len(closure([*chosen, *labels])) <= 5 * 2**h - 1
                    counts["triangle_trace_models"] += 1


if __name__ == "__main__":
    counts = Counter()
    for mask in range(1 << 14):
        family = {15} | {r for r in range(1, 15) if mask >> (r - 1) & 1}
        if closed(family):
            missing_images(family, counts)
            counts["four_coordinate_families"] += 1
    rng = Random(1202)
    for n in (5, 6):
        for _ in range(300):
            family = closure(rng.sample(range(1, 1 << n), rng.randrange(4, 13)))
            missing_images(family, counts)
    p_free_completions(counts)
    avoiding_blocks(counts)
    two_supports(counts)
    for q in (5, 6):
        exterior_pairs(q, counts)
    triangle_rows(counts)
    assert counts["four_coordinate_families"] == 2271
    assert counts["strict_improvements_over_absolute_difference"] > 0
    assert counts["maximum_avoiding_block_size"] == 8
    for key, value in sorted(counts.items()):
        print(f"{key}: {value}")
