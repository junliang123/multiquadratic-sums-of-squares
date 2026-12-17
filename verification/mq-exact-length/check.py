"""Finite checks for the variable-width exact-length construction.

Python 3.10+, standard library only. Toy examples and comparisons of
rational exponents do not certify asymptotic probability statements.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, factorial, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def gram(rows):
    columns = list(zip(*rows))
    return tuple(tuple(sum(a*b for a, b in zip(x, y)) for y in columns) for x in columns)


def canonical(row):
    first = next(x for x in row if x)
    return tuple(x if first > 0 else -x for x in row)


def signed_decoding():
    # Toy thresholds only. This matrix need not have full column rank.
    m, k, missing = 21, 8, 2
    planted = [
        (tuple(range(8)), {4, 7}),
        ((0, 1, 8, 9, 10, 11, 12, 13, 14), {1, 10, 11, 13}),
        ((2, 3, 8, 9, 15, 16, 17, 18, 19, 20), {3, 15}),
        ((6,), set()),
        ((4, 5), {5}),
        ((12, 13, 14), {13}),
        ((15, 16), set()),
    ]
    rows = [tuple(int(i in S)*(1-2*int(i in neg)) for i in range(m)) for S, neg in planted]
    G = gram(rows)
    expected = {S for S, neg in planted if len(S) >= k}
    short = [S for S, neg in planted if len(S) < k]
    check(sum(map(len, short)) == len(set().union(*short)), "disjoint short rows")
    canceled = [(i, j) for i, j in combinations(range(m), 2)
                if G[i][j] == 0 and any(r[i]*r[j] for r in rows)]
    check(canceled == [(0, 1), (2, 3), (15, 16)], "signed cancellations")
    graph = [sum(1 << j for j in range(m) if i != j and G[i][j]) for i in range(m)]
    candidates = Counter()
    subsets = 0
    for S in combinations(range(m), k):
        subsets += 1
        mask = sum(1 << i for i in S)
        twice_edges = sum((graph[i] & mask).bit_count() for i in S)
        if twice_edges >= k*(k-1)-2*missing:
            recovered = tuple(i for i, nb in enumerate(graph) if 2*(nb & mask).bit_count() > k)
            if len(recovered) >= k:
                candidates[recovered] += 1
    check(subsets == comb(m, k) and set(candidates) == expected, "all long supports")
    # Recover the signs before the short rows are known.
    decoded = []
    comparisons = 0
    for S in sorted(candidates):
        relations = {}
        for i, j in combinations(S, 2):
            votes = Counter(G[i][w]*G[w][j] for w in S if w != i and w != j)
            value, count = votes.most_common(1)[0]
            check(abs(value) == 1 and 2*count > len(S)-2, "strict signed majority")
            relations[i, j] = value
            comparisons += 1
        v = [0]*m
        v[S[0]] = 1
        for j in S[1:]:
            v[j] = relations[S[0], j]
        check(all(v[i]*v[j] == x for (i, j), x in relations.items()), "relative signs")
        decoded.append(tuple(v))
    long_gram = gram(decoded)
    residual = [[a-b for a, b in zip(row1, row2)] for row1, row2 in zip(G, long_gram)]
    active = {i for i in range(m) if residual[i][i]}
    short_decoded = []
    while active:
        first = min(active)
        row = tuple(residual[first])
        S = {i for i, a in enumerate(row) if a}
        check(S <= active and first in S and len(S) < k, "residual component")
        check(all(abs(row[i]) == 1 for i in S), "residual signs")
        active -= S
        short_decoded.append(row)
    output = decoded+short_decoded
    check(sorted(output) == sorted(canonical(row) for row in rows), "signed rows recovered")
    check(gram(output) == G, "residual reconstruction")
    return {"scope": "toy; relaxed cutoff; only the decoding step",
            "m": m, "k": k, "max_missing_pairs": missing,
            "tested_subsets": subsets, "dense_cores": sum(candidates.values()),
            "long_widths": sorted(map(len, candidates)), "pair_majorities": comparisons,
            "short_widths": sorted(sum(a != 0 for a in row) for row in short_decoded),
            "canceled_pairs": canceled, "canonical_rows": output}


def all_lengths(m):
    # Target I+11^t. The diagonal 2 forces all integral entries into {0,+1,-1}.
    # Search unordered rows in nondecreasing index order, with repetitions.
    G = tuple(tuple(1+int(i == j) for j in range(m)) for i in range(m))
    upper = list(combinations(range(m), 2))
    rows = sorted({canonical(r) for r in product((-1, 0, 1), repeat=m) if any(r)})
    outer = [(tuple(x*x for x in r), tuple(r[i]*r[j] for i, j in upper)) for r in rows]

    @lru_cache(None)
    def search(start, diag, off):
        if not any(diag):
            return ((),) if not any(off) else ()
        solutions = []
        for j in range(start, len(rows)):
            squares, products = outer[j]
            d = tuple(x-y for x, y in zip(diag, squares))
            if min(d) < 0:
                continue
            c = tuple(x-y for x, y in zip(off, products))
            # Every remaining 2-by-2 Gram minor must be nonnegative.
            if any(x*x > d[a]*d[b] for (a, b), x in zip(upper, c)):
                continue
            solutions.extend((j,)+suffix for suffix in search(j, d, c))
        return tuple(solutions)

    solutions = [[rows[j] for j in labels] for labels in search(0, (2,)*m, (1,)*len(upper))]
    counts = Counter(map(len, solutions))
    check(all(gram(sol) == G for sol in solutions), "integral Gram representations")
    check(counts == ({3: 1, 4: 1} if m == 3 else {5: 1}), "exact length profile")
    return {"scope": "all integral rows modulo signs, permutations and zeros",
            "gram": G, "row_types": len(rows), "trace_upper_bound_on_rows": 2*m,
            "counts_by_length": dict(sorted(counts.items())), "solutions": solutions}


def multiset_series():
    # Compute every coefficient through X^limit. Rows of higher norm cannot contribute.
    m, limit = 2, 16
    rows = sorted({canonical(row) for row in product(range(-isqrt(limit), isqrt(limit)+1),
                                                    repeat=m)
                   if 0 < sum(x*x for x in row) <= limit})
    costs = [sum(x*x for x in row) for row in rows]
    direct = [0]*(limit+1)

    def extend(start, cost):
        direct[cost] += 1
        for j in range(start, len(costs)):
            if cost+costs[j] <= limit:
                extend(j, cost+costs[j])

    extend(0, 0)
    # Expand the grouped factors (1-X^a)^(-b) and compare with the enumeration.
    factors = Counter(costs)
    coeff = [1]+[0]*limit
    for a, b in sorted(factors.items()):
        updated = [0]*(limit+1)
        for j, cj in enumerate(coeff):
            for l in range((limit-j)//a+1):
                updated[j+l*a] += cj*comb(b+l-1, l)
        coeff = updated
    check(direct == coeff, "full multiset product")
    for i in range(1, limit+1):
        check(i*coeff[i] == sum(a*b*coeff[i-j] for a, b in factors.items()
                                for j in range(a, i+1, a)), "logarithmic derivative")
    # In the ordinary signed subset all nonzero entries have absolute value one.
    unit_rows = Counter(cost for row, cost in zip(rows, costs) if max(map(abs, row)) == 1)
    check(unit_rows == {i: comb(m, i)*2**(i-1) for i in range(1, m+1)}, "signed row series")
    return {"m": m, "degree_limit": limit, "nonzero_row_types": len(rows),
            "types_by_cost": dict(sorted(factors.items())), "multisets": sum(coeff),
            "coefficients": coeff}


def star_interpolation():
    # Four identical patterns (*,*,*,+). Each star is +/-sqrt(2).
    # Balanced columns give integral Gram matrices. Unbalanced columns
    # supply actual zero patterns of Q-sigma(Q), for sigma(sqrt(2))=-sqrt(2).
    k, h, width = 8, 3, 4
    columns = list(product((-1, 1), repeat=4))
    outputs, patterns = set(), {}
    balanced = 0
    for cols in product(columns, repeat=h):
        sums = tuple(map(sum, cols))
        idx = frozenset(i for i, a in enumerate(sums) if a)
        # The three potentially nonzero differences are 2*sqrt(2)*sums.
        patterns.setdefault(idx, sums)
        if idx:
            continue
        balanced += 1
        # The upper off-diagonal list, including the three mixed terms.
        outputs.add(tuple(2*sum(x*y for x, y in zip(cols[i], cols[j]))
                          for i, j in combinations(range(h), 2))+(0, 0, 0))
    check(balanced == 6**3 and len(patterns) == 8, "balanced and unbalanced star models")
    labels = range(-k, k+1)
    lagrange = {(a, b): prod(F(b-j, a-j) for j in labels if j != a)
                for a in labels for b in labels}
    for D, U in product(outputs, repeat=2):
        check(prod(lagrange[a, b] for a, b in zip(D, U)) == int(D == U),
              "off-diagonal interpolation")
    # The total degree in a single group of stars is at most 4*k*h*width.
    block_dimension = comb(4*k*h*width+h, h)
    check(4*k*comb(width, 2) <= 4*k*h*width and len(outputs) <= block_dimension**4,
          "per-row interpolation bound")
    ordered = sorted(patterns, key=lambda S: (len(S), sorted(S)))
    for i, A in enumerate(ordered):
        for j, B in enumerate(ordered[:i+1]):
            check((prod(patterns[B][a] for a in A) != 0) == (j == i),
                  "triangular zero-pattern evaluations")
    return {"field": "Q(sqrt(2))", "pattern": "***+", "rows": 4, "k": k,
            "assignments": len(columns)**h, "balanced_assignments": balanced,
            "integral_grams": len(outputs), "identity_matrix_entries": len(outputs)**2,
            "difference_zero_patterns": len(ordered), "single_block_dimension_bound": block_dimension}


def coloring():
    # An abstract witness system. There is one position already in H per
    # candidate. Each other position is shared with exactly one other row.
    b = k = 8
    H = set(range(b))
    pairs = list(combinations(range(b), 2))
    supports = [{i} | {b+j for j, e in enumerate(pairs) if i in e} for i in range(b)]
    totals = []
    best = 0
    for colors in product((0, 1), repeat=b):
        blue = H.union(*(supports[i] for i in range(b) if not colors[i]))
        hits = [len(supports[i] & blue) if colors[i] else 0 for i in range(b)]
        totals.append(sum(hits))
        if 4*sum(hits) >= b*k:
            kept = {i for i, z in enumerate(hits) if 8*z >= k}
            enlarged = H.union(*(supports[i] for i in range(b) if i not in kept))
            check(all(8*len(supports[i] & enlarged) >= k for i in kept), "retained witnesses")
            check(16*len(kept) >= b, "red class size")
            best = max(best, len(kept))
    mean = F(sum(totals), len(totals))
    check(4*mean >= b*k and 16*best >= b, "red-blue averaging")
    return {"scope": "abstract incidence test", "candidate_rows": b, "positions_per_row": k,
            "colorings": len(totals), "mean_witnessed": str(mean), "best_retained": best}


def exponents():
    # Coefficients of log(m) in asymptotic estimates, without rounding or
    # evaluating m or exp(-10^7). The o(1) terms are not tested numerically.
    check(sum(F(6**i, factorial(i)) for i in range(9)) > 200, "log(200)<6")
    check(F(11, 5)**2 < 5, "sqrt(5)-1>6/5")
    log_q = -10**7
    k0 = F(1, 100)
    d0 = F(1, 6400)
    check(64*d0 == k0, "limiting k/log(m)")
    # Use log(2)<1, e<3, log(16q)<4+log(q).
    repeated = 3+d0*(27+1+log_q)
    dense = 100+F(1, 40)+(F(1, 40)-F(1, 128))*(4+log_q)
    check(repeated < -1000 and dense < -100000, "support recovery exponents")
    # Poisson and binomial tails. Mean = (2+o(1))*log(m).
    low = 6*k0-F(199, 200)*2
    upper = -2**16*k0+4
    check(4+2*low-1 < 0 and 2+upper < 0, "short intersections and large rows")
    ordinary_star = 2-F(1, 5)
    low_star = ordinary_star+low
    wide_star = ordinary_star-2**15*k0+4
    # Even k/16 witnessed positions suffice for the hypergeometric estimate:
    # binom(2^16 k,k/16)*(2 exp(-10^6))^(k/16).
    red_star = ordinary_star+k0/F(16)*(22-10**6)
    check(low_star < -F(12, 100), "low-width star power")
    check(ordinary_star < F(181, 100), "generic star power")
    check(max(wide_star, red_star) < -100, "wide and restricted row powers")
    check((15*F(181, 100)-100)/16 < 0, "one red in sixteen")
    return {"scope": "rational comparisons of leading exponents only",
            "log_q": log_q, "k_over_log_m_limit": str(k0), "width_factor": 2**16,
            "repetition_upper": str(repeated), "dense_core_upper_per_k_squared": str(dense),
            "short_row_upper": str(low), "short_pair_overlap_upper": str(4+2*low-1),
            "wide_row_upper": str(upper), "star_low_upper": str(low_star),
            "star_generic_upper": str(ordinary_star), "star_wide_upper": str(wide_star),
            "star_red_upper": str(red_star)}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "decoding": signed_decoding(), "integer_full_uniqueness": all_lengths(4),
            "integer_shortest_only": all_lengths(3), "multiset_series": multiset_series(),
            "stars": star_interpolation(), "red_blue": coloring(), "exponents": exponents()}


if __name__ == "__main__":
    result = main()
    Path(__file__).with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(result["status"], result["script_sha256"])
