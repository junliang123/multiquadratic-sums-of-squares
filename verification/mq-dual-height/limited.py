"""Finite integer checks for gram-limited-independence.md, Python 3.10+."""

from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import comb, factorial
from pathlib import Path


def check(test, label: str) -> None:
    if not test:
        raise AssertionError(label)


def check_permutations() -> dict:
    # Rescaled sizes, testing the grouping rule rather than (B) or (D).
    m = 8
    sizes = {2: 4, 3: 4, 4: 3, 5: 3, 6: 2, 7: 2}
    expected = {2: (0, 1), 3: (0, 1), 4: (0, 2), 5: (1, 3),
                6: (0, 2, 4), 7: (1, 3, 5)}
    rows = [(i, j) for j, sources in expected.items() for i in sources]
    for i in range(m):
        rows.extend([(i,)]*(4-sum(i in row for row in rows)))
    check(all(sum(i in row for row in rows) == 4 for i in range(m)), "degree padding")
    earlier = {j: set(range(2*(j//2))) for j in sizes}
    active = {j: {i for i in earlier[j] if any(i in row and j in row for row in rows)}
              for j in sizes}
    check(all(active[j] == set(expected[j]) for j in sizes), "effective sets")
    hist = Counter()
    global_max = Counter()
    no_padding_ok = mixed = 0
    witness = None
    for order in permutations(range(m)):
        maximum = 0
        cross_block = False
        for j, p in sizes.items():
            for start in range(0, m, p):
                raw = order[start:start+p]
                group = earlier[j].intersection(raw)
                hits = len(active[j].intersection(group))
                check(hits == len(active[j].intersection(raw)), "discarding empty slots")
                hist[j, start, hits] += 1
                maximum = max(maximum, hits)
                if len({i//2 for i in group}) > 1:
                    cross_block = True
        global_max[maximum] += 1
        if maximum <= 1 and cross_block:
            mixed += 1
            if witness is None:
                witness = list(order)
        # Removing unused positions before chopping fails already at j=2.
        first = [i for i in order if i in earlier[2]][:sizes[2]]
        no_padding_ok += len(active[2].intersection(first)) <= 1
    checks = 0
    for j, p in sizes.items():
        count = len(active[j])
        for start in range(0, m, p):
            width = min(p, m-start)
            for hits in range(width+1):
                actual = hist[j, start, hits]
                numerator = comb(count, hits)*comb(m-count, width-hits)
                check(actual*comb(m, width) == numerator*factorial(m), "hypergeometric count")
                if hits:
                    tail = sum(hist[j, start, z] for z in range(hits, width+1))
                    check(tail*m**hits <= factorial(m)*comb(width, hits)*count**hits,
                          "union bound for specified positions")
                checks += 1
    check(sum(global_max.values()) == factorial(m) and mixed > 0 and no_padding_ok == 0,
          "permutation controls")
    return {"m": m, "blocks": [[i, i+1] for i in range(0, m, 2)],
            "segment_widths": [4, 3, 2], "effective_sets": list(expected.values()),
            "support_rows_after_padding": len(rows), "permutations": factorial(m),
            "segment_histogram_checks": checks,
            "max_hits_counts": {str(k): global_max[k] for k in sorted(global_max)},
            "good_with_cross_block_group": mixed, "one_good_order": witness,
            "good_if_drop_before_cut": no_padding_ok}


def signs(mask: int, n: int) -> tuple[int, ...]:
    return tuple(1 if (mask >> i) & 1 == 0 else -1 for i in range(n))


def table_pair(h: int, z: int) -> int:
    # Both vectors are supported on the first column in the source group.
    # The table with b=1 uses the same positive unit vector and odd coefficients.
    check(h in (-1, 1) and z in (-1, 1), "unit table inputs")
    return h*z


def check_parity_small() -> dict:
    # Four source columns with two signs each. Target columns have four
    # signs each. Each pair of rows is supported on (i,j), then (i,l).
    g = 4
    width = [2]*g+[g, g]
    views = [Counter() for _ in width]
    full = Counter()
    even = Counter()
    for mask in range(1 << sum(width)):
        columns = []
        v = mask
        for w in width:
            columns.append(v & ((1 << w)-1))
            v >>= w
        left, right = (signs(z, g) for z in columns[-2:])
        sources = [signs(z, 2) for z in columns[:-2]]
        x = [table_pair(a*left[i], b*right[i]) for i, (a, b) in enumerate(sources)]
        full[sum(x)] += 1
        if mask.bit_count() % 2 == 0:
            check(sum(y < 0 for y in x) % 2 == 0, "source parity identity")
            even[sum(x)] += 1
            key = tuple(columns)
            for i, view in enumerate(views):
                view[key[:i]+key[i+1:]] += 1
    for i, view in enumerate(views):
        check(len(view) == 1 << (sum(width)-width[i]), "all five-column values")
        check(set(view.values()) == {1 << (width[i]-1)}, "uniform five-column projections")
    for k in range(g+1):
        check(full[g-2*k] == comb(g, k)*2**(3*g), "binomial signs")
        check(even[g-2*k] == (1-k % 2)*full[g-2*k], "parity-restricted signs")
    moments = []
    for power in range(1, 5):
        a = sum(z**power*n for z, n in full.items())
        b = sum(z**power*n for z, n in even.items())
        check((a == 2*b) == (power < 4), "moment agreement cutoff")
        moments.append([a//full.total(), b//even.total()])
    check(moments == [[0, 0], [4, 4], [0, 0], [40, 64]], "small exact moments")
    return {"column_widths": width, "full_assignments": full.total(),
            "even_assignments": even.total(), "uniform_five_column_projections": len(views),
            "moments_1_to_4_full_even": moments}


def check_fortieth() -> dict:
    # As above with 82 active sources. A singleton padding column may be
    # added to each group without changing its effective source set.
    g = 82
    check(2+80 <= g+1 < g+2, "fortieth-order dependency budget")
    # With one omitted column, at least one free bit absorbs the parity
    # constraint. The joint law on any g+1 whole columns is unchanged.
    for width in (2, g):
        check(2**(4*g-width)*2**(width-1) == 2**(4*g-1), "parity extension count")
    sample = 1 << g
    moment40 = 0
    for k in range(g+1):
        a = sum(comb(g, r)*(g-2*r)**k for r in range(g+1))
        b = sum(comb(g, r)*(g-2*r)**k for r in range(0, g+1, 2))
        check((a == 2*b) == (k < g), "compressed moment transfer")
        if k == 40:
            check(a % sample == 0, "integral fortieth moment")
            moment40 = a//sample
        if k == g:
            check(2*b-a == sample*factorial(g), "higher moment gap")
    return {"effective_sources": g, "active_columns": g+2,
            "independent_whole_columns": g+1, "matching_orders": [0, g-1],
            "common_moment_40": str(moment40), "first_mismatch_order": g,
            "even_minus_full_at_mismatch": str(factorial(g))}


def binary(z: int, bits: tuple[int, ...]) -> tuple[int, ...]:
    out = []
    for bit in bits:
        low = bit if z % 2 else 0
        out.append(low)
        z = (z-low)//2
    return (*out, z)


@lru_cache(maxsize=None)
def auxiliary(h: int, z: int) -> tuple[int, int]:
    # Two independent encodings, a=4. Return 16 times each raw moment.
    bits = list(product((-1, 1), repeat=2))
    pairs = [sum(x*y for x, y in zip(binary(h, a), binary(z, b), strict=True))
             for a, b in product(bits, repeat=2)]
    check(sum(pairs) == h*z, "binary rounding mean")
    return sum(pairs), sum(x*x for x in pairs)


def check_conditional() -> dict:
    # One row on all six columns and four rows on (i,j,l), i=0,...,3.
    # The global parity constraint leaves any five columns independent.
    g = 4
    sources = [signs(mask, 2*g) for mask in range(1 << (2*g))]
    targets = [signs(mask, 2*(g+1)) for mask in range(1 << (2*(g+1)))]
    nonzero = positive_variance = 0
    for tmask, target in enumerate(targets):
        left, right = target[:g+1], target[g+1:]
        expected = g*left[0]*right[0]+sum(left[i]*right[i] for i in range(1, g+1))
        full1 = full2 = even1 = even2 = count = 0
        for smask, src in enumerate(sources):
            total1 = sum_squares = total2 = 0
            for i in range(g):
                h = src[2*i]*left[0]+src[2*i+1]*left[i+1]
                z = src[2*i]*right[0]+src[2*i+1]*right[i+1]
                first, second = auxiliary(h, z)
                total1 += first
                sum_squares += first**2
                total2 += 16*second
            # Multiply the raw second moment by 256. Auxiliary randomness
            # across sources is independent after all original signs are fixed.
            total2 += total1**2-sum_squares
            full1 += total1
            full2 += total2
            if (smask.bit_count()+tmask.bit_count()) % 2 == 0:
                count += 1
                even1 += total1
                even2 += total2
        check(count*2 == len(sources), "conditional parity count")
        check(full1 == 2*even1 == expected*len(sources), "weighted conditional mean")
        check(full2 == 2*even2, "conditional second moment")
        check(full2 >= len(sources)*expected**2, "nonnegative variance")
        positive_variance += full2 > len(sources)*expected**2
        nonzero += expected != 0
    check(nonzero > 0 and positive_variance > 0, "nontrivial conditioning example")
    return {"support_rows": [list(range(6))]+[[i, 4, 5] for i in range(g)],
            "binary_top_weight": 4, "target_choices": len(targets),
            "source_choices_per_target_full": len(sources),
            "source_choices_per_target_even": len(sources)//2,
            "nonzero_conditional_means": nonzero,
            "positive_conditional_variances": positive_variance}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Exact finite checks for grouping with dummy slots, whole-column "
                      "independence under one parity constraint, and moment transfer. "
                      "Grouping sizes are hand-scaled. No test of asymptotic constants, "
                      "large-m probability, or minimal Gram length."),
            "grouping": check_permutations(), "small_parity": check_parity_small(),
            "fortieth_moment": check_fortieth(), "conditional": check_conditional()}
    target = source.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == encoded, "stored JSON or source hash changed")
    else:
        target.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
