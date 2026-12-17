"""Exact squarefree support bounds, dependent inertia projectors, and a layered cut certificate."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ValueError(label)


def factors(n):
    """Prime factors with multiplicity, including an empty result at n=1."""
    result = []
    p = 2
    while p*p <= n:
        while n % p == 0:
            result.append(p)
            n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        result.append(n)
    return result


def weighted_support(primes):
    return prod((Fraction(p, 4) for p in primes if p >= 5), start=Fraction(1))


def all_d_bound():
    favorable = [p for p in range(5, 16) if len(factors(p)) == 1]
    equality_at = 6*prod(favorable)
    constant = 6*prod(Fraction(16, p) for p in favorable)
    check(constant == Fraction(6*16**4, 5*7*11*13) and constant < 79, "universal constant")
    check(equality_at/weighted_support(factors(equality_at))**2 == constant, "sharpness")
    maximum, maximizers, tested = Fraction(0), [], 0
    for d in range(1, 10_001):
        primes = factors(d)
        if len(primes) != len(set(primes)):
            continue
        tested += 1
        W = weighted_support(primes)
        ratio = d/W**2
        factor_product = prod(Fraction(p) if p in (2, 3) else Fraction(16, p) for p in primes)
        check(ratio == factor_product and ratio <= constant, "squarefree factor formula")
        if ratio > maximum:
            maximum, maximizers = ratio, [d]
        elif ratio == maximum:
            maximizers.append(d)
    return {"constant": str(constant), "strict_integer_upper_bound": 79,
            "exact_global_maximum_attained_at": equality_at, "enumerated_through": 10_000,
            "squarefree_tested": tested, "finite_maximum": str(maximum), "finite_maximizers": maximizers}


def span(generators):
    result = {0}
    for g in generators:
        if g not in result:
            result.update([x ^ g for x in result])
    return result


def bit_parity(x, y):
    return (x & y).bit_count() % 2


def projector_fixture(vertices, edges, labels):
    # Finite cut code: a choice of bits at vertices, with the final vertex fixed at zero.
    columns = [((1 << u) | (1 << v)) & ((1 << (vertices-1))-1) for u, v in edges]
    vertex_masks = range(1 << (vertices-1))
    words = {a: sum(bit_parity(a, col) << i for i,col in enumerate(columns))
             for a in vertex_masks}
    check(len(set(words.values())) == len(words), "connected cut-code rank")
    counts, character_pairs, dependent = Counter(), 0, 0
    for J in range(1 << len(edges)):
        group = span(c for i,c in enumerate(columns) if J & (1 << i))
        k = len(group).bit_length()-1
        check(2**k == len(group), "inertia rank")
        counts[k] += 1
        dependent += int(k < J.bit_count())
        for a in vertex_masks:
            target = words[a] & J
            for b in vertex_masks:
                multiplier = sum((-1)**bit_parity(a ^ b, sigma) for sigma in group)
                expected = len(group) if (words[b] & J) == target else 0
                check(multiplier == expected, "projector character orthogonality")
                character_pairs += 1
    for a in vertex_masks:
        J = sum(1 << i for i,p in enumerate(labels) if p >= 5 and words[a] & (1 << i))
        group = span(c for i,c in enumerate(columns) if J & (1 << i))
        supported = [p for i,p in enumerate(labels) if J & (1 << i)]
        lower = Fraction(prod(supported), len(group)**2)
        check(lower >= weighted_support(supported), "dependent inertia improves or preserves W")
    return {"vertices": vertices, "edges": edges, "prime_labels": labels,
            "cut_code_rank": vertices-1, "coordinate_subsets_by_inertia_rank": dict(sorted(counts.items())),
            "dependent_coordinate_subsets": dependent, "projector_multipliers_checked": character_pairs}


def primes_one_mod_four():
    p = 13
    while True:
        if all(p % q for q in range(3, isqrt(p)+1, 2)):
            yield p
        p += 4


def layered_certificate():
    sizes = [4, 4, 16, 64]
    stream = primes_one_mod_four()
    special = {(0, 0): 2, (1, 1): 3, (2, 2): 7}
    bands, serialized = [], []
    for b, (left, right) in enumerate(zip(sizes, sizes[1:])):
        band = []
        for u in range(left):
            row = []
            for v in range(right):
                p = special[(u, v)] if b == 0 and (u,v) in special else next(stream)
                row.append(p)
                serialized.append(f"{b},{u},{v},{p}\n")
            band.append(row)
        bands.append(band)
    all_primes = [p for band in bands for row in band for p in row]
    check(len(all_primes) == len(set(all_primes)), "globally distinct labels")
    check(all(factors(p) == [p] for p in all_primes), "all labels prime")
    dyadic_rows = []
    for row in bands[0]:
        v2 = int(2 in row)
        odd_sign = sum(p % 4 == 3 for p in row if p != 2) % 2
        dyadic_rows.append(v2 + 2*odd_sign)
    check(len(span(dyadic_rows)) == 4, "initial stars generate both dyadic coordinates")
    incoming, outgoing = bands[1], bands[2]
    pivots = [row[0] for row in outgoing]  # All point to the same vertex of layer 64.
    stars = []
    for u in range(16):
        star = [row[u] for row in incoming] + outgoing[u]
        d = prod(star)
        check(len(star) == len(set(star)) == 68 and d % 4 == 1, "complete selected star")
        check([d % p == 0 for p in pivots] == [j == u for j in range(16)],
              "outgoing pivot evaluation is identity")
        stars.append(d)
    # With no active vertex in layer 64 or beyond, the outgoing cut of a set
    # of selected vertices is exactly the disjoint union of their 64-edge fans.
    edge_columns = {p: j for j,p in enumerate(p for row in outgoing for p in row)}
    outward_fans = [sum(1 << edge_columns[p] for p in row) for row in outgoing]
    pivot_mask = sum(1 << edge_columns[p] for p in pivots)
    outward_cuts = [0] * (1 << 16)
    outward_counts = Counter()
    for mask in range(1 << 16):
        if mask:
            lowest = mask & -mask
            outward_cuts[mask] = outward_cuts[mask ^ lowest] ^ outward_fans[lowest.bit_length()-1]
        cardinality = mask.bit_count()
        cut = outward_cuts[mask]
        check(cut.bit_count() == 64*cardinality and (cut & pivot_mask).bit_count() == cardinality,
              "selected vertex mask versus actual 1024-edge cut and pivot support")
        if cardinality >= 2:
            outward_counts[cut.bit_count()] += 1
    check(min(outward_counts) == 128, "two selected pivots force 128 outgoing edges")
    # t_u = 1 + sqrt(d_u), S = sum t_u^2. Each nontrivial sqrt(d_u) has trace zero.
    T = 4*sum(1+d for d in stars)
    minimum = min(p for row in outgoing for p in row)
    numerator = minimum**128
    denominator = 4**128
    check(numerator > denominator*T, "128-edge lower bound exceeds the target trace")
    return {
        "layer_sizes": sizes, "finite_bands": [len(band)*len(band[0]) for band in bands],
        "label_order": "band, then left vertex, then right vertex, all zero-based; first-band special labels override list without consuming a prime; ordinary labels are all successive primes 1 mod 4 starting with 13",
        "special_edges_first_band": [[u, v, p] for (u,v),p in special.items()],
        "edge_record_sha256_comma_separated_LF": sha256("".join(serialized).encode("ascii")).hexdigest(),
        "minimum_and_maximum_label_by_band": [[min(map(min,b)), max(map(max,b))] for b in bands],
        "early_star_dyadic_masks_v2_plus_twice_odd_sign": dyadic_rows, "dyadic_inertia_rank": 2,
        "pivot_primes_to_vertex_zero_of_last_layer": pivots, "radicands_in_layer_16": [str(d) for d in stars],
        "summands": "(1+sqrt(d))^2", "target": "4 S", "target_normalized_trace": str(T),
        "target_trace_bits": T.bit_length(), "threshold_prime": minimum, "outward_edge_count": 128,
        "lower_bound_numerator": str(numerator), "lower_bound_denominator": str(denominator),
        "floor_ratio_to_trace": str(numerator//(denominator*T)),
        "exact_comparison_bit_lengths": [numerator.bit_length(), (denominator*T).bit_length()],
        "subsets_with_at_least_two_selected_vertices": sum(outward_counts.values()),
        "conditional_tail": "Infinitely many subsequent complete bipartite bands, each next layer finite with at least 128 vertices, and each new edge has a distinct odd prime label larger than all labels of the displayed prefix. Only cuts of finite vertex sets are used. Any deepest active vertex from layer 64 onwards has at least 128 outward cut edges.",
        "conditional_orthogonal_rank_lower_bound": 16,
    }


def main():
    script = Path(__file__).resolve()
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "all_d": all_d_bound(), "dependent_projectors": [
                  projector_fixture(4, [(0,1),(1,2),(2,3),(3,0)], [2,3,5,7]),
                  projector_fixture(4, list(combinations(range(4), 2)), [2,3,5,7,11,13])],
              "layered_cut_graph": layered_certificate()}
    script.with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS:", result["all_d"]["squarefree_tested"], "squarefree inputs; two dependent inertia fixtures; layered rank >= 16 under the stated tail")


if __name__ == "__main__":
    main()
