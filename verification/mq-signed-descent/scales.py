"""Exact finite checks for mq-two-scales.md, Python 3.10+ standard library.

The ratio tests use arithmetic candidates, not competing square representations.
The finite fields test the prescribed roots and sums only, not their uniqueness.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def xor(a, b):
    return a * b // gcd(a, b)**2


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def root(d, n):
    lo, hi = 0, 1 << ((d.bit_length() + n - 1) // n)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**n <= d:
            lo = mid
        else:
            hi = mid
    return lo


def close(z, g, d, n):
    """Test |z-sqrt(g)|^n <= d without floating-point arithmetic, n even."""
    a, b = z.numerator, z.denominator
    # (a-b*sqrt(g))^n = x-y*sqrt(g), with y >= 0.
    x, y = 1, 0
    for _ in range(n):
        x, y = a*x + g*b*y, b*x + a*y
    gap = x - d*b**n
    return gap <= 0 or gap**2 <= g*y**2


def ratio_case(primes, r, p):
    g = prod(primes)
    d = xor(g, r)
    a = gcd(d, r)
    check(len(set(primes)) == len(primes) and all(prime(z) for z in primes), "g squarefree")
    check(d % 4 == r % 4 and d % p == 0 and p > r and p in primes, "scale parameters")
    check(g == d*r // a**2, "shared factor a")
    bounds = {n: root(d, n) + 1 for n in (20, 10)}
    candidates = {20: [], 10: []}
    for bits in product((0, 1), repeat=len(primes)):
        u = prod(z for z, bit in zip(primes, bits, strict=True) if bit)
        v = g // u
        if v % p:
            continue
        # Pick the smallest admissible t with t*v>d and reject a large gap.
        t = d // v + 1
        while t % 2 == 0 or gcd(t, g) != 1 or any(t % (j*j) == 0 for j in range(3, isqrt(t)+1, 2)):
            t += 1
        e, f = t * v, t * u
        check(xor(e, g) == f and gcd(e, g) == v and f % p, "paired indices")
        check(Fraction(e-d, d) == Fraction(r*t-a*a*u, a*a*u) > 0, "gap identity (9)")
        if (e-d)**2 > 256**2*d:
            continue
        for i, j in product(range(1, 25), range(1, 13)):
            if gcd(i, j) != 1:
                continue
            q = Fraction(i, j)
            z = q * u
            if abs(z - isqrt(g)) > bounds[10] + 1:
                continue
            # The formal coefficients b=j/16, c=i/16 give q=c/b.
            b, c = Fraction(j, 16), Fraction(i, 16)
            check(q*q*f/e == z*z/g, "q sqrt(f/e) = qu/L")
            check((b*c)**2 * e*f/d == (b*b*e*z)**2 / (d*g), "weighted term")
            for n in (20, 10):
                if close(z, g, d, n):
                    candidates[n].append((u, v, t, q, z))
    counts = {"same_value": 0, "reciprocal": 0, "both_nonzero": 0,
              "prior_bound_forces_dichotomy": 0, "different_partitions_same": 0,
              "different_partitions_reciprocal": 0, "with_denominators": 0}
    examples = {}
    # Ceiling bounds are deliberately conservative and independent of the pair.
    E, F = bounds[20], bounds[10]
    for first, second in product(candidates[20], candidates[10]):
        u1, v1, t1, q1, z1 = first
        u2, v2, t2, q2, z2 = second
        R1 = z1 - z2
        R2 = q1*q2*u1 - v2
        B = q1.denominator*q2.denominator
        h, k = gcd(u1, u2), gcd(u1, v2)
        check(R2 == (z1*z2-g)/u2, "reciprocal remainder")
        check(h*k == u1 and B*R1 % h == B*R2 % k == 0, "gcd divisibility")
        check(abs(R1) <= E+F, "R1 triangle bound")
        bound2 = (isqrt(g)+1)*(E+F) + E*F
        check(u2*abs(R2) <= bound2, "R2 product bound")
        forced = B**2 * (E+F) * bound2 < u1*u2
        counts["prior_bound_forces_dichotomy"] += int(forced)
        counts["with_denominators"] += int(B > 1)
        if R1 and R2:
            check(not forced and u1 <= B**2 * abs(R1*R2), "two nonzero remainders")
            counts["both_nonzero"] += 1
            continue
        check((R1 == 0) != (R2 == 0), "g nonsquare")
        same = R1 == 0
        check(z2 == (z1 if same else g/z1), "equal or reciprocal")
        check(4*z1*z1 >= g and close(z2, g, d*2**20, 20), "transferred error")
        label = "same_value" if same else "reciprocal"
        counts[label] += 1
        if {u1, v1} != {u2, v2}:
            counts["different_partitions_same" if same else "different_partitions_reciprocal"] += 1
            if forced and label not in examples:
                examples[label] = [[u, v, t, str(q), str(z)] for u, v, t, q, z in (first, second)]
    return {"d": d, "r": r, "a": a, "g": g, "p": p,
            "small_candidates": len(candidates[20]), "large_candidates": len(candidates[10]),
            "pairs": len(candidates[20])*len(candidates[10]), "counts": counts,
            "forced_examples_u_v_t_q_qu": examples}


def beta_grid():
    # Test the final scalar inequality independently of the formal ratio cases.
    total = premise = excluded = 0
    for x, error, T, j in product((4, 8, 16, 32, 64, 128), (1, 2, 4), (0, 1, 4, 16), range(65)):
        beta = Fraction(j, 64)
        total += 1
        left = x - beta*error
        possible = left <= 0 or left**2 <= (1-beta)*(x*x+4*T)
        if possible:
            premise += 1
            check(beta*(Fraction(x, 2)-error) <= Fraction(2*T, x), "beta bound")
        if beta and Fraction(x, 2)-error > Fraction(128*T, x):
            check(not possible, "positive beta >= 1/64 excluded")
            excluded += 1
    return {"cases": total, "satisfying_premise": premise,
            "positive_beta_excluded_by_denominator": excluded}


def nearest_odd(d, r, n):
    # Integer intervals certify strict inclusion between consecutive even numbers.
    scale = 10**12
    m = isqrt(d*scale**2)
    h = root(d*scale**n, n)
    s = isqrt(r*scale**2)
    k = 2*((m-h)//(2*s)) + 1
    check((k-1)*(s+1) < m-h-1 and m-h+1 < (k+1)*s, "nearest positive odd k")
    check(k*k*r < d and (d-k*k*r) % 4 == 0, "positive x and integral equation")
    return k


def add(a, b, sign=1):
    out = a.copy()
    for e, c in b.items():
        out[e] = out.get(e, 0) + sign*c
    return {e: c for e, c in out.items() if c}


def mul(a, b):
    out = {}
    for e, x in a.items():
        for f, y in b.items():
            h = xor(e, f)
            out[h] = out.get(h, 0) + x*y*gcd(e, f)
    return {e: c for e, c in out.items() if c}


def identities(d, r, p, k, shift):
    # Dictionaries denote sum_e c_e sqrt(e), with normalized trace c_1.
    # The old target is allowed to be a fixed-by-tau square sum. These are
    # arithmetic examples and do not impose a uniform bound on the old target.
    y = add({d: Fraction(1, 2), r: Fraction(k, 2)}, {1: shift})
    lam = {xor(d, r): Fraction(k*gcd(d, r), d)}
    check(mul(lam, {d: 1}) == {r: k}, "lambda times sqrt(d)")
    second = add({d: 1}, {r: 1}, -1)
    artificial = add(y, {r: 2})
    cases = [
        ([y], {}, 0),
        ([y, {1: 2}, {r: 1}], {1: 4+r}, 0),
        ([y, {p: 1}], {1: p}, 4*p),
        ([y, add({p: 1}, {1: 1}), add({p: 1}, {1: -1})], {1: 2*p+2}, 8*p),
        ([artificial, second], add({1: d+(2*k+5)*r}, {r: 4*shift}), 4*d),
    ]
    for rows, S, predicted in cases:
        squared = {}
        trace_z = residual = 0
        cross = {}
        for row in rows:
            image = {e: (-c if e % p == 0 else c) for e, c in row.items()}
            Z, W = add(row, image, -1), add(row, image)
            squared = add(squared, mul(row, row))
            cross = add(cross, mul(Z, W))
            trace_z += mul(Z, Z).get(1, 0)
            diff = add(W, mul(lam, Z), -1)
            residual += mul(diff, diff).get(1, 0)
        check(all(e % p for e in S) and squared == add(S, mul(y, y)), "prescribed target")
        check(cross == mul({d: 1}, add({r: k}, {1: 2*shift})), "Z dot W")
        excess = trace_z - d
        check(excess == predicted, "nontrivial excess")
        check(residual + (1-Fraction(k*k*r, d))*excess == 4*S.get(1, 0) + 4*shift,
              "scaled residual trace identity")
    return len(cases)


def field_case(r):
    # In the r=15 example, d and r share 3 and g=5*p. Include all subsets
    # and all assignments of the two rounding scales to the three new roots.
    primes = [10000121, 100000037, 1000000009]
    check(all(prime(p) and p % 4 == 1 for p in primes), "new primes")
    ds = [p if r == 1 else 3*p for p in primes]
    basis = ds + ([r] if r != 1 else [])
    words = [1]
    for a in basis:
        words.extend([xor(e, a) for e in words])
    check(len(set(words)) == len(words), "field degree")
    masks = {a: i for i, a in enumerate(words)}
    for d, p in zip(ds, primes, strict=True):
        check(min(e for e in words if e % p == 0) == d, "minimum at p")
    ks = [[nearest_odd(d, r, n) for n in (20, 10)] for d in ds]
    identities_by_shift = {
        str(shift): sum(identities(d, r, p, k, shift)
                        for d, p, row in zip(ds, primes, ks, strict=True) for k in row)
        for shift in range(1 + int(r > 1))
    }
    degrees = {}
    tests = 0
    for choices in product((0, 1), repeat=len(ds)):
        # Coefficient dictionaries for 2*y and 4*y^2 in the radical basis.
        roots = [{1: 2}]
        squares = []
        for i, d in enumerate(ds):
            roots.append({d: 1, r: ks[i][choices[i]]})
        for i, y in enumerate(roots):
            sq = {}
            for a, b in product(y, repeat=2):
                f = xor(a, b)
                sq[f] = sq.get(f, 0) + y[a]*y[b]*gcd(a, b)
            if i:
                d, k = ds[i-1], y[r]
                check(sq == {1: d+k*k*r, xor(d, r): 2*k*gcd(d, r)}, "square coefficients")
                check(sq[1] > sum(s[1] for s in squares), "superincreasing traces")
            squares.append(sq)
        traces = set()
        for mask in range(1 << len(roots)):
            selected = [i for i in range(len(roots)) if mask >> i & 1]
            support = sorted({a for i in selected for a in squares[i]})
            trace = sum(squares[i][1] for i in selected)
            check(trace not in traces, "different traces")
            traces.add(trace)
            # Coefficients are strictly positive, so no cancellations in this sum.
            def orbit_size(radicals):
                return len({tuple((masks[a] & g).bit_count() % 2 for a in radicals)
                            for g in range(len(words))})

            E = orbit_size(support)
            F = orbit_size([a for i in selected for a in roots[i]])
            size = (mask >> 1).bit_count()
            check(E == 1 << size, "sum field degree")
            check(F == E * (2 if size and r != 1 else 1), "root field degree")
            degrees[size] = [E, F]
            tests += 1
    return {"r": r, "d": ds, "k_by_denominator_20_then_10": ks,
            "trace_identity_tests_by_shift": identities_by_shift,
            "ambient_degree": len(words), "subset_and_scale_tests": tests,
            "degrees_sum_then_roots_by_number_of_new_indices": degrees}


def main():
    large = (3, 7, 13, 37, 5, 43, 47)  # 10101*10105
    cases = [ratio_case(large, 1, 5), ratio_case(large, 3, 5),
             ratio_case((7, 1483, 5, 31, 67), 3, 5), ratio_case((5, 13), 1, 5)]
    check(all(sum(c["counts"][key] for c in cases) > 0 for key in cases[0]["counts"]),
          "coverage of the gcd alternatives")
    check(any(len(c["forced_examples_u_v_t_q_qu"]) == 2 for c in cases),
          "both alternatives with different partitions")
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite arithmetic candidates and explicit radical fields only. "
                      "No competing representations or infinite families certified."),
            "filters": ("For each u*v=g with p|v use the least odd squarefree t>d/v coprime to g. "
                        "Require e-d <= 256 sqrt(d), q=i/j reduced, 1<=i<=24, 1<=j<=12, "
                        "and |qu-sqrt(g)|^n <= d, n=20 or 10 respectively."),
            "ratios": cases, "beta_grid": beta_grid(), "fields": [field_case(1), field_case(15)]}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
