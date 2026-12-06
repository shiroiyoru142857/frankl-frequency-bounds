"""Finite checks of the counting steps in Section 11, without assuming a counterexample."""
from collections import Counter
from itertools import combinations

from check_omissions import deficiency
from check_pair import closed, join
from check_slack import closure


def bits(mask):
    return [1 << i for i in range(mask.bit_length()) if mask & (1 << i)]


def generators(rows):
    return {r for r in rows if join(s for s in rows if s != r and s | r == r) != r}


def cover_size(seeds, target):
    best = {0: 0}
    for seed in seeds:
        for old, distance in list(best.items()):
            new = old | (seed & target)
            if new not in best or best[new] > distance + 1:
                best[new] = distance + 1
    return best[target]


def sharp_seeds(counts):
    for k in range(4, 10):
        critical = (1 << k) - 1
        labels = bits(critical)
        x, y, z = [1 << (k + i) for i in range(3)]
        a = labels[-1]
        seeds = [labels[0] | x, labels[1] | y, *labels[2:], a | z]
        rows = closure(seeds)
        assert cover_size(generators(rows), critical) == k
        assert sum(not r & a and r & (x | y) == x | y for r in rows) == 2 ** (k - 3)
        assert all(r & a for r in rows if r & z)
        assert join(r for r in rows if not r & z) & critical == critical
        assert sum(bool(r & a) and not r & z for r in rows) == 2 ** (k - 1)
        counts["sharp_seed_examples"] += 1


def full_fibers(counts):
    # Model the compulsory universe and all one-coordinate omissions.
    # Two optional rows exhaust the surplus allowed in this model.
    for n in range(3, 7):
        top = (1 << n) - 1
        labels = bits(top)
        compulsory = {top} | {top ^ i for i in labels}
        others = sorted(set(range(top + 1)) - compulsory)
        for surplus in range(3):
            for extra in combinations(others, surplus):
                full = compulsory | set(extra)
                if not closed(full):
                    continue
                for z in labels:
                    paired = {r for r in full if not r & z and r | z in full}
                    for i in labels:
                        if i != z:
                            assert sum(bool(r & i) for r in paired) >= len(paired) - 1
                    counts[f"full_fiber_b{len(paired)}"] += 1


def no_five_rows(counts):
    for k in (4, 5):
        for q in (6, 7):
            critical = (1 << k) - 1
            external = ((1 << q) - 1) << k
            seeds = {i | (external ^ z) for i in bits(critical) for z in bits(external)}
            rows = closure(seeds)
            assert min(r.bit_count() for r in rows) == q
            assert generators(rows) == seeds and cover_size(seeds, critical) == k
            full = {r for r in rows if r & critical == critical}
            assert len(full) == q + 1
            for z in bits(external):
                paired = {r for r in rows if not r & z and r | z in rows}
                assert len(paired & full) == 1 and len(paired - full) == (1 << k) - 2
                assert sum(bool(r & z) for r in rows) == q * ((1 << k) - 1)
            assert all(sum(bool(r & i) for r in rows) == (q + 1) * (1 << (k - 1))
                       for i in bits(critical))
            counts["no_five_examples"] += 1


def mark_averages(counts):
    # Symmetry ties the marked frequencies. These are ordinary families
    # with actual five-element candidates, chosen to test the cost calculation.
    for k in (3, 4, 5):
        critical = (1 << k) - 1
        labels = bits(critical)
        a, marks = labels[0], labels[1:]
        x, y, p, u, v = [1 << (k + i) for i in range(5)]
        for extra in ([], [x | u | v], [y | u | v], [x | u | v, y | u | v],
                      [u | v | (1 << (k + 5))]):
            seeds = [p | u | v, *extra]
            for i in labels:
                seeds.extend([i | x | p, i | y | p, i | x | y])
            rows = closure(seeds)
            assert cover_size(generators(rows), critical) == k
            weight = {}
            for z in (x, y, p):
                free = {r for r in rows if not r & z}
                assert join(free) & critical == critical
                paired = {r for r in free if r | z in rows}
                nonfull = sum(r & critical != critical for r in paired)
                h = min(len(marks), (nonfull + 1).bit_length() - 1)
                weight[z] = h * sum(not r & a for r in paired)
            # The common witness p|u|v uses two coordinates outside each Q.
            upper = 5 * (weight[x] + weight[y]) + 2 * weight[p]
            actual = 0
            for j in marks:
                q = a | j | x | y | p
                assert q in rows
                avoiding = {r for r in rows if not r & (a | j)} | {0}
                mixed = [[(x | y) & ~r for r in rows if r & (a | j) == i]
                         for i in (a, j)]
                right, left = mixed
                assert len(right) == len(left)
                eta = deficiency(left, right)
                upper += max(0, len(left) - left.count(0) - right.count(0))
                losses = 0
                for z in (x, y):
                    domain = {r for r in avoiding if not r & z}
                    losses += len(domain) - len({q | r for r in domain})
                actual += eta + losses
            assert actual <= upper, (k, extra, actual, upper)
            if actual:
                counts["positive_aggregate_costs"] += 1
            counts["aggregate_mark_tests"] += 1


def local_counts(rows, counts):
    top = join(rows)
    seeds = generators(rows)
    for z in bits(top):
        free = {r for r in rows if not r & z}
        paired = {r for r in free if r | z in rows}
        if not paired:
            continue
        ceiling = join(free)
        for critical in range(1, top + 1):
            if critical & ~ceiling or critical.bit_count() < 2:
                continue
            k = critical.bit_count()
            if cover_size(seeds, critical) < k - 1:
                continue
            nonfull = {r for r in paired if critical & ~r}
            if not nonfull:
                continue
            missing = join(critical & ~r for r in nonfull)
            for r in nonfull:
                h = (critical & ~r).bit_count()
                assert len(nonfull) >= 2 ** max(1, h - 1) - 1
                counts["endpoint_inequalities"] += 1
            for witness in bits(ceiling & ~join(nonfull)):
                suppliers = {g for g in seeds if g & witness and not g & z}
                assert suppliers
                assert all(not missing & ~g for g in suppliers)
                assert missing.bit_count() <= 2
                counts["common_witness_tests"] += 1


def projected_pairs(rows, counts):
    augmented = rows | {0}
    for x, y in combinations(bits(join(rows)), 2):
        clean = not any(r | z in augmented for z in (x, y)
                        for r in augmented if not r & z)
        for p in bits(join(rows) & ~(x | y)):
            if not all(any(r & p and not r & w for r in rows) for w in (x, y)):
                continue
            actual = sum((x | y).bit_count() - (r & (x | y)).bit_count()
                         for r in augmented if not r & p and r | p in augmented)
            projected = 0
            for z, w in ((x, y), (y, x)):
                domain = {r for r in augmented if not r & z}
                traces = {r & ~(x | y) for r in domain}
                pairs = {r for r in traces if not r & p and r | p in traces}
                projected += len(pairs)
                direct = {r & ~(x | y) for r in domain if not r & p and r | p in domain}
                assert direct <= pairs
                diagonal = pairs - direct
                witness = min((r for r in rows if r & p and not r & w),
                              key=lambda r: (r & ~(x | y | p)).bit_count())
                images = Counter()
                for trace in diagonal:
                    low = next(r for r in domain if r & ~(x | y) == trace)
                    high = next(r for r in domain if r & ~(x | y) == trace | p)
                    first, second = low | witness, high | witness
                    assert first ^ second == w and {first, second} <= rows
                    images[first & second] += 1
                cap = 1 << (witness & ~(x | y | p)).bit_count()
                assert max(images.values(), default=0) <= cap
                counts["diagonal_bounds"] += 1
                counts["diagonal_traces"] += len(diagonal)
            if clean:
                assert projected == actual
                counts["lift_identities"] += 1
                if actual:
                    counts["positive_lift_identities"] += 1


if __name__ == "__main__":
    counts = Counter()
    for mask in range(1 << 14):
        rows = {15} | {i for i in range(1, 15) if mask & (1 << (i - 1))}
        if closed(rows):
            local_counts(rows, counts)
            projected_pairs(rows, counts)
            counts["four_coordinate_families"] += 1
    sharp_seeds(counts)
    full_fibers(counts)
    no_five_rows(counts)
    mark_averages(counts)
    assert counts["four_coordinate_families"] == 2271
    assert min(counts[key] for key in ("positive_lift_identities", "positive_aggregate_costs", "common_witness_tests",
                                       "full_fiber_b3")) > 0
    for key, value in sorted(counts.items()):
        print(f"{key}: {value}")
