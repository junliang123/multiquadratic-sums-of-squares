"""Exact toy checks for the nonrational part of mq-exact-length.

Python 3.10+, standard library. Same pattern multiset, varying algebraic
realizations. No claim about asymptotic cutoffs or uniqueness of the toy Gram.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, gcd, prod
from pathlib import Path
import argparse
import json


def check(test, label):
    if not test:
        raise ValueError(label)


# Numerators in the basis 1, sqrt(5), sqrt(13), sqrt(65).
# Each input entry has denominator 2 and each Gram entry denominator 4.
D = (1, 5, 13, 65)
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def multiply(a, b):
    out = [0]*4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i ^ j] += x*y*gcd(D[i], D[j])
    return tuple(out)


def delta(a, sigma):
    return tuple(2*x if (i & sigma).bit_count() % 2 else 0
                 for i, x in enumerate(a))


def make_rows(fields):
    # Each row has one star f*(1+sign*sqrt(d))/2, all d = 1 (mod 4).
    # A mixed pair of candidate rows has three sources of witnesses.
    # A simple pair can use only the opposite candidate.
    rows = []
    labels = iter(range(7, 1000))

    def slots(n):
        return [next(labels) for _ in range(n)]

    def row(i, d, sign, factor, positive, negative=()):
        star = [factor, 0, 0, 0]
        star[d] = sign*factor
        numbers = {j: 1 for j in positive}
        numbers.update({j: -1 for j in negative})
        check(i not in numbers and len(numbers) == len(positive)+len(negative), "support")
        rows.append((i, tuple(star), numbers))

    for i, d in enumerate(fields):
        common, fillers = slots(6), slots(9)
        for sign in (-1, 1):
            wide, short = slots(2)
            row(i, d, sign, 2, common+[wide, short])
            row(i, d, -sign, 2, [short])
            row(i, d, -sign, 1, [wide]+fillers)
            row(i, d, -sign, 1, [wide], fillers)
        simple = slots(8)
        for sign in (-1, 1):
            row(3+i, d, sign, 1, simple)
    for _ in range(2):
        heavy = slots(8)
        for sign in (-1, 1):
            row(6, 1, sign, 1, heavy)
    return rows


def gram(rows, indices):
    entries = {}
    for r in indices:
        i, star, numbers = rows[r]
        v = {j: (2*a, 0, 0, 0) for j, a in numbers.items()}
        v[i] = star
        for j, l in combinations_with_replacement(sorted(v), 2):
            key = j, l
            term = multiply(v[j], v[l])
            entries[key] = tuple(x+y for x, y in zip(entries.get(key, ZERO), term))
    return entries


def colors(rows, candidates, nonwide, H, sigma, k, cutoff):
    moved = [r for r in candidates if any(delta(rows[r][1], sigma))]
    check(2*len(moved) >= len(candidates), "common automorphism")
    supports = [{i, *a} for i, _, a in rows]
    witnesses = {}
    kinds = Counter()
    for r in moved:
        i, x, a = rows[r]
        chosen = []
        for j in sorted(a)[:k]:
            if (i, j) in H:
                chosen.append(None)
                kinds["wide_difference"] += 1
                continue
            other = [u for u in nonwide if u != r and {i, j} <= supports[u]]
            check(len(other) == 1, "toy unique off-H witness")
            u = other[0]
            ii, y, b = rows[u]
            check(ii == i and all(a[j]*s+b[j]*t == 0
                                  for s, t in zip(delta(x, sigma), delta(y, sigma))),
                  "exact mixed-entry cancellation")
            chosen.append(u)
            kinds["other_candidate" if u in candidates else "fixed_blue"] += 1
        witnesses[r] = chosen
    check(len(kinds) == 3, "all three witness sources")
    total, qualified, minimum = 0, 0, len(candidates)
    for bits in product((0, 1), repeat=len(candidates)):
        red = {r for r, bit in zip(candidates, bits) if bit}
        hits = {r: sum(u not in red for u in witnesses[r]) for r in moved if r in red}
        count = sum(hits.values())
        total += count
        if 4*count < k*len(moved):
            continue
        qualified += 1
        kept = {r for r, value in hits.items() if 8*value >= k}
        minimum = min(minimum, len(kept))
        check(8*len(kept) >= len(moved) and 16*len(kept) >= len(candidates), "red count")
        for r in kept:
            i, _, a = rows[r]
            neighbours = {j for a1, b1 in H for j in (a1, b1) if i in (a1, b1) and j != i}
            U = neighbours.union(*(supports[u] for u in nonwide-kept if i in supports[u]))
            check(len(U) <= cutoff and len(U.intersection(a)) >= hits[r], "retained positions")
    expected = F(kinds["wide_difference"]+kinds["fixed_blue"], 2)+F(kinds["other_candidate"], 4)
    num = 2**len(candidates)
    check(F(total, num) == expected and 4*expected >= k*len(moved) and qualified,
          "coloring mean")
    return {"moved": len(moved), "witnesses": dict(sorted(kinds.items())),
            "colorings": num, "mean": str(expected), "qualifying": qualified,
            "minimum_retained_among_qualifying": minimum}


def galois():
    k, W, cutoff = 8, 10, 23
    reps, sizes, selected = {}, Counter(), {}
    reference = None
    for fields in product((1, 2, 3), repeat=3):
        rows = make_rows(fields)
        patterns = tuple((i, tuple(sorted(a.items()))) for i, _, a in rows)
        if reference is None:
            reference = patterns
        check(reference == patterns, "patterns fixed before Galois restriction")
        all_rows = set(range(len(rows)))
        nonwide = {r for r, (_, _, a) in enumerate(rows) if len(a)+1 <= W}
        wide = all_rows-nonwide
        L = Counter()
        for r in nonwide:
            i, _, a = rows[r]
            for j in {i, *a}:
                L[j] += len(a)+1
        V = {i for i in L if L[i] > cutoff}
        small = {r for r in nonwide if len(rows[r][2]) < k}
        busy = {r for r in nonwide-small if rows[r][0] in V}
        candidates = sorted(nonwide-small-busy)
        check(V == {6} and (len(wide), len(small), len(busy), len(candidates)) == (12, 6, 4, 12),
              "classes")
        check(sum(L.values()) <= W**2*len(rows), "total incidences")
        G = gram(rows, all_rows)
        check(all(a[0] % 4 == 0 and not any(a[1:]) for a in G.values()), "integral Gram")
        cost = sum(multiply(x, x)[0]+4*len(a) for _, x, a in rows)
        check(all(5*multiply(x, x)[0] >= 24 for _, x, _ in rows), "trace cost")
        check(cost == sum(a[0] for (i, j), a in G.items() if i == j), "Gram trace")
        Q = gram(rows, wide)
        for sigma in range(4):
            H = {e: delta(a, sigma) for e, a in Q.items()
                 if e[0] != e[1] and any(delta(a, sigma))}
            sizes[len(H)] += 1
            reps.setdefault(frozenset(H), H)
            check(len(H) <= W*len(rows), "support size")
            for i, j in H:
                check(any(rows[r][0] == i and j in rows[r][2] for r in nonwide),
                      "H supplied by nonwide starred rows")
            degrees = Counter(i for pair in H for i in pair)
            check(all(degrees[i] <= L[i] for i in degrees), "vertex bound")
            if fields == (1, 2, 3) and sigma:
                selected[str(sigma)] = colors(rows, candidates, nonwide, H, sigma, k, cutoff)
    check(len(reps) == 8 and max(v["moved"] for v in selected.values()) == 8, "properly correlated")
    ordered = sorted(reps, key=lambda J: (len(J), sorted(J)))
    for j, pattern in enumerate(ordered):
        for i, earlier in enumerate(ordered[:j+1]):
            val = ONE
            for edge in pattern:
                val = multiply(val, reps[earlier].get(edge, ZERO))
            check(any(val) == (i == j), "triangular products in the biquadratic field")
    return {"field": "Q(sqrt(5),sqrt(13))", "toy_k": k, "toy_W": W, "toy_cutoff": cutoff,
            "rows": len(rows), "columns": len({v for e in G for v in e}),
            "distinct_patterns": len(set(reference)), "wide": len(wide), "small": len(small),
            "busy": len(busy), "candidates": len(candidates), "integral_realizations": 27,
            "difference_size_frequencies": {str(j): sizes[j] for j in sorted(sizes)},
            "nonzero_patterns": len(reps), "triangular_entries": comb(len(reps)+1, 2),
            "distinct_radicals_colorings": selected}


def positions():
    m = 9
    vertices = set(range(m))
    tests = 0
    for h in range(1, m):
        sets = list(combinations(range(m), h))
        for v in range(m+1):
            busy = set(range(v))
            hits = sum(bool(busy.intersection(stars)) for stars in sets)
            check(F(hits, len(sets)) <= F(h*v, m), "any star in a specified set")
        for stars in sets:
            remaining = sorted(vertices.difference(stars))
            n = len(remaining)
            U = set(remaining[:(n+1)//2])
            for c in range(1, n+1):
                histogram = Counter(len(U.intersection(C)) for C in combinations(remaining, c))
                for d in range(1, c+1):
                    actual = F(sum(histogram[i] for i in range(d, c+1)), comb(n, c))
                    bound = comb(c, d)*F(comb(len(U), d), comb(n, d))
                    check(actual <= bound <= comb(c, d)*F(len(U), n)**d, "sampling without replacement")
                    tests += 1
    return {"columns": m, "busy_set_bounds": (m-1)*(m+1), "ordinary_position_bounds": tests}


def multisets():
    # All patterns have their sole star at position 0. A retained row must
    # hit {1} or a slot in a blue support. Equal types may occur in both.
    supports = [{1, 2}, {2, 3}, {2, 3}, {4, 5}, {5, 6}]
    x = F(1, 32)
    weights = [120*F(1, 64)*x**(a*a+1) for a in (1, 1, 2, 1, 2)]
    types = tuple(range(len(supports)))

    def mass(M):
        return prod((weights[j] for j in M), start=F(1))

    def bound(I, j):
        Z = sum(weights[i] for i in I)
        mu = max(weights[i] for i in I)
        return prod(Z+i*mu for i in range(j))/factorial(j)

    comparisons, collisions, pairs = 0, 0, 0
    for b, r in product(range(5), range(1, 5)):
        total, red_bound, seen = F(0), F(0), set()
        for B in combinations_with_replacement(types, b):
            U = {1}.union(*(supports[i] for i in B))
            allowed = [j for j in types if U & supports[j]]
            red_mass = F(0)
            for R in combinations_with_replacement(allowed, r):
                key = tuple(sorted(B+R))
                collisions += int(key in seen)
                seen.add(key)
                red_mass += mass(R)
                pairs += 1
            check(red_mass <= bound(allowed, r), "conditional multiset estimate")
            red_bound = max(red_bound, bound(allowed, r))
            total += mass(B)*red_mass
            comparisons += 1
        check(sum(map(mass, seen)) <= total <= bound(types, b)*red_bound,
              "reverse sum and overcount")
    check(collisions > 0, "overlapping classes exercised")
    return {"types": len(types), "size_vectors": 20, "fixed_blue_checks": comparisons,
            "colored_multiset_pairs": pairs, "repeated_uncolored_multisets": collisions}


def exponents():
    # Bounds for coefficients of log(m) only. log(200)<6, log(2)<1, e<3.
    check(sum(F(6**j, factorial(j)) for j in range(7)) > 200, "log(200)<6")
    check(F(11, 5)**2 < 5, "trace gap")
    plain = 2-F(1, 5)
    small = F(6, 100)+F(2, 200)-F(1, 5)
    wide_c = 6-F(2**15, 100)-F(1, 5)
    red_probability = F(21-10**6, 800)
    tail = F(191, 100)-3
    heavy = F(181, 100)-2
    combined = (15*F(181, 100)-100)/16
    check(plain < F(181, 100) and plain+F(1, 10) < F(191, 100), "single row")
    check(small < -F(12, 100) and heavy < -F(18, 100), "small and busy")
    check(wide_c < -100 and red_probability < -1000 and combined < -4 and tail < -1, "tails")
    return {key: str(val) for key, val in (
        ("stars", plain), ("small", small), ("wide_integer_tail", wide_c),
        ("retained_position_fraction", red_probability), ("tilted_tail", tail),
        ("busy_before_log_factors", heavy), ("blue_red", combined))}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    record = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
              "scope": ("Exact toy Galois, coloring and multiset tests with modified cutoffs. "
                        "Exponent comparisons omit lower order terms. No test of the good "
                        "sample hypothesis, asymptotic theorem or uniqueness of the toy Gram."),
              "galois": galois(), "positions": positions(), "multisets": multisets(),
              "leading_exponents": exponents()}
    output = source.with_suffix(".json")
    data = (json.dumps(record, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(output.read_bytes() == data, "stored JSON or source hash changed")
    else:
        output.write_bytes(data)
    print(record["status"], record["script_sha256"])


if __name__ == "__main__":
    main()
