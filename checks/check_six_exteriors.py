"""Finite checks for the loss and surplus counts in Section 13."""
from collections import Counter
from itertools import combinations, product
from random import Random

from check_cover_endpoints import bits
from check_pair import join
from check_slack import closure


def graph_deficits(counts):
    edges = [i | j for i, j in combinations(bits(63), 2)]
    for mask in range(1 << len(edges)):
        unions = closure(e for idx, e in enumerate(edges) if mask & (1 << idx))
        score = sum(3 - r.bit_count() for r in unions)
        assert score <= 5
        counts["labeled_graphs"] += 1
        if score == 5:
            support = join(unions)
            assert support.bit_count() == 4 and mask.bit_count() == 6
            counts["graphs_at_five"] += 1


def check_partition(seeds, critical, center, is_triangle, counts):
    rows = closure(seeds)
    pairs = {g & critical for g in seeds if (g & critical).bit_count() == 2
             and (is_triangle or (g & ~critical).bit_count() <= 2)}
    core = closure(pairs) | {0}
    outside = critical & ~join(pairs)
    if not is_triangle:
        outside &= ~center
    set_aside = set()
    for trace in core - {0}:
        exterior_pairs = [r & ~critical for r in rows
                          if r & critical == trace and (r & ~critical).bit_count() == 2]
        set_aside.update(trace | e for e in closure(exterior_pairs))
    assert set_aside <= rows
    assert sum(3 - (r & ~critical).bit_count() for r in set_aside) <= 5 * (len(core) - 1)
    uncharged_pairs = {r for r in rows - set_aside if (r & ~critical).bit_count() == 2}
    triples = Counter(g & ~critical for g in seeds if (g & critical).bit_count() == 1
                      and (g & ~critical).bit_count() == 2)
    assert len(uncharged_pairs) <= len(core) * sum(2**h - 1 for h in triples.values())

    large = set()
    for selection in range(1, 1 << outside.bit_count()):
        selected = [i for pos, i in enumerate(bits(outside)) if selection & (1 << pos)]
        seed = join(g for i in selected for g in seeds if g & i)
        for trace in core:
            edge_suppliers = [g for g in seeds if (g & critical) in pairs
                              and not (g & critical) & ~trace]
            row = seed | join(edge_suppliers)
            assert row in rows and row not in set_aside and (row & ~critical).bit_count() >= 4
            large.add(row)
    assert len(large) == len(core) * (2**outside.bit_count() - 1)
    counts["actual_fiber_partitions"] += 1
    counts["large_rows_checked"] += len(large)


def ordinary_families(counts):
    rng = Random(1302)
    for ncrit in (6, 7, 8):
        critical = (1 << ncrit) - 1
        labels = bits(critical)
        ext = [1 << (ncrit + i) for i in range(6)]
        for is_triangle in (False, True):
            for _ in range(12):
                if is_triangle:
                    edges = [i | j for i, j in combinations(labels[:3], 2)]
                else:
                    edges = [labels[0] | leaf for leaf in labels[1:1 + rng.randrange(2, ncrit)]]
                seeds = {edge | join(rng.sample(ext, rng.choice((2, 3)))) for edge in edges}
                for i in labels:
                    perm = rng.sample(ext, 6)
                    seeds.update((i | join(perm[:3]), i | join(perm[3:])))
                for z, w in combinations(ext[:3], 2):
                    seeds.add(rng.choice(labels) | z | w)
                check_partition(seeds, critical, labels[0], is_triangle, counts)


def three_positions(counts):
    # External bits 0..2 and critical bits 3..5. Check all allowable
    # assignments of critical triples to the three exterior pairs.
    p = 7
    crit = bits(56)
    edges = [p ^ z for z in bits(p)]
    for choices in product(range(8), repeat=3):
        triples = [label | edge for mask, edge in zip(choices, edges)
                   for pos, label in enumerate(crit) if mask & (1 << pos)]
        if any(sum(bool(r & i) for r in triples) > 2 for i in bits(63)):
            continue
        small = {r for r in closure(triples) if (r & p).bit_count() == 2}
        assert len(small) <= 3
        counts["three_position_tables"] += 1
    for sides in product(crit[:2], repeat=3):
        triples = {side | edge for side, edge in zip(sides, edges)}
        assert len(triples) == 3 and join(triples).bit_count() <= 5
        counts["five_point_obstructions"] += 1


def small_trace_presentations(n, counts):
    # Adding a supplier cannot decrease the union count. Pruning above
    # n+3 therefore exhausts every presentation relevant to the lemma.
    top = (1 << n) - 1
    suppliers = [s for s in range(1, top + 1) if s.bit_count() <= 2]

    def visit(start, chosen, unions):
        if top in unions:
            columns = {tuple(bool(i & row) for row in chosen) for i in bits(top)}
            if len(columns) == n:
                assert n == 4 and len(unions) - 1 >= 6
                counts["small_separating_presentations"] += 1
        for pos in range(start, len(suppliers)):
            s = suppliers[pos]
            enlarged = unions | {r | s for r in unions}
            if len(enlarged) - 1 <= n + 3:
                visit(pos + 1, chosen + (s,), enlarged)

    visit(0, (), {0})


def two_supplier_rows(counts):
    # The two generators on the y side may initially have different
    # exterior parts. Test which possibilities survive the local conditions.
    b, c, d, x, y, p, u, v, w, z = [1 << i for i in range(10)]
    first = b | x | p | u
    optional = [mark | y | i | j for mark in (c, d)
                for i, j in combinations((v, w, z), 2)]
    for left, right in combinations(optional, 2):
        for c_pair in (p | u, v | w, w | z):
            for d_pair in (p | u, v | w, w | z):
                rows = closure([first, left, right, c | c_pair, d | d_pair])
                top = join(rows)
                double = {r for r in rows if r & (x | y) == x | y}
                if len(double) > 3:
                    continue
                seeds = [first | left, first | right]
                if not all(s | (b | c | d) in rows for s in seeds):
                    continue
                assert (left ^ right) == c | d
                assert (top & ~(b | c | d)).bit_count() == 6
                counts["two_supplier_tables"] += 1


def chains_from_unit_edges(counts):
    for n in range(1, 6):
        top = (1 << n) - 1
        for interior in combinations(range(1, top), n - 1):
            rows = {0, top, *interior}
            if all(any(not r & z and r | z in rows for r in rows) for z in bits(top)):
                ordered = sorted(rows, key=int.bit_count)
                assert all(a | b == b for a, b in zip(ordered, ordered[1:]))
                counts["unit_edge_chains"] += 1


if __name__ == "__main__":
    totals = Counter()
    graph_deficits(totals)
    ordinary_families(totals)
    three_positions(totals)
    for n in (4, 5, 6):
        small_trace_presentations(n, totals)
    two_supplier_rows(totals)
    chains_from_unit_edges(totals)
    assert totals["labeled_graphs"] == 32768 and totals["graphs_at_five"] > 0
    assert totals["two_supplier_tables"] > 0
    print(dict(sorted(totals.items())))
