"""Finite binary subspaces, conditioning costs and reflected shift intervals."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path


def subspaces(n):
    """Generate every reduced row echelon form with n columns exactly once."""
    for dim in range(n+1):
        for piv in combinations(range(n), dim):
            free = [(row, col) for row, p in enumerate(piv)
                    for col in range(p+1, n) if col not in piv]
            for mask in range(1 << len(free)):
                rows = [1 << p for p in piv]
                for j, (r, col) in enumerate(free):
                    if (mask >> j) & 1:
                        rows[r] |= 1 << col
                yield rows


def binary(n):
    total = Counter()
    forced = singles = pairs = neither = exact = 0
    for rows in subspaces(n):
        dim = len(rows)
        total[dim] += 1
        space = {0}
        for row in rows:
            space |= {z ^ row for z in space}
        assert len(space) == 2**dim
        # Coset leaders encode the characters on the relative sign group.
        unit = [1 << i for i in range(n)]
        tag = [min(x ^ v for v in space) for x in unit]
        degree = 2**(n-dim)
        has_one = any(x in space for x in unit)
        has_two = any((x ^ y) in space for x, y in combinations(unit, 2))
        assert has_one == (0 in tag)
        assert has_two == (len(set(tag)) < n)
        if n > degree:
            forced += 1
            assert has_two
        if n >= degree:
            assert has_one or has_two
        singles += has_one
        pairs += has_two
        neither += not (has_one or has_two)
        exact += n == degree and not has_two
    # Gaussian binomial coefficients checked independently by recursion.
    coeff = [1]
    for d in range(1, n+1):
        coeff = [1]+[coeff[k]+(1 << (d-k))*coeff[k-1] for k in range(1, d)]+[1]
    assert [total[k] for k in range(n+1)] == coeff
    return dict(blocks=n, by_dimension=coeff, spaces=sum(coeff), forced=forced,
                contains_single=singles, contains_pair=pairs, neither=neither,
                equality_without_pair=exact)


def clusters():
    # All ordered triples of disjoint two-element blocks in a small bin.
    # The arbitrary forbidden sets here are unrelated to recovery failure.
    full, size, t, h = 19, 9, 2, 3
    pool = range(size)
    blocks = [sum(1 << i for i in c) for c in combinations(pool, t)]
    singles = [Counter() for _ in range(h)]
    pairs = [Counter() for _ in range(comb(h, 2))]
    total = good = 0
    unions_bad = {15, 30}
    single_bad = {3, 24}
    for a in blocks:
        for b in blocks:
            if a & b:
                continue
            for c in blocks:
                if (a | b) & c:
                    continue
                total += 1
                for j, u in enumerate([a, b, c]):
                    singles[j][u] += 1
                for j, u in enumerate([a | b, a | c, b | c]):
                    pairs[j][u] += 1
                good += (not single_bad.intersection([a, b, c])
                         and not unions_bad.intersection([a | b, a | c, b | c]))
    costs = {}
    for j, stats in [(t, singles), (2*t, pairs)]:
        assert all(len(z) == comb(size, j) and len(set(z.values())) == 1 for z in stats)
        bins = (full + size - 1)//size
        assert comb(full, j) <= comb(size, j)*(2*bins)**j
        costs[j] = [comb(full, j), comb(size, j), next(iter(stats[0].values()))]
    union = (h*len(single_bad)*total//comb(size, t)
             + comb(h, 2)*len(unions_bad)*total//comb(size, 2*t))
    assert 0 < total - good <= union < total
    return dict(ordered_clusters=total, accepted=good, loss_bound=union,
                bin_size=size, total_pool=full, counts=costs)


def reflected():
    count = flips = negative = 0
    for n in range(1, 10):
        step = 2*n+1
        for a in range(1, 11):
            width = 4*n+2*(1+(a-1)*step)
            for m in [1, 3, 17, 51, 201, 511]:
                for start in sorted({0, 1, m//2, m, m+1, 3*m+10} |
                                    {max(0, m//2-width//2+i) for i in range(-4, 5)}):
                    lo, hi = start, start+width-1
                    left_end = min(hi, m//2 - 2*n)
                    right_start = max(lo, m//2+1+2*n)
                    left = max(0, left_end-lo+1)
                    right = max(0, hi-right_start+1)
                    assert width-left-right <= 4*n
                    flip = right > left
                    first = m-hi if flip else lo
                    new = [first+j*step for j in range(a)]
                    flips += flip
                    negative += first < 0
                    count += 1
                    for j, x in enumerate(new):
                        k = m-x if flip else x
                        assert lo <= k <= hi and m-2*x > 4*n
                        # Twice the two coefficients of theta-x. Under
                        # reflection this equals minus the conjugate at k.
                        assert m-2*x == (-(m-2*k) if flip else m-2*k)
                        for y in new[:j]:
                            assert x-y > 2*n and m-x-y > 4*n
    return dict(intervals=count, reflected=flips, negative=negative)



def single_shift():
    """Algebraic identities of the signed shear, independent of good-shift existence."""
    tests = negatives = reflected = 0
    for w in [5, 13, 21, 33, 65, 85, 105, 1105, 12345, 65537]:
        m = 1
        while (m+2)**2 < w:
            m += 2
        c = (w-m*m)//4
        assert w == m*m+4*c and 0<c<=m
        for k in sorted({0, 1, m//2, m//2+1, m, m+1, 2*m+3, 10**9}):
            k0 = min(k, m-k)
            assert m-2*k0 == abs(m-2*k)
            for x in range(-3, 4):
                for z in range(-3, 4):
                    n = max(1, x*x, z*z)
                    j = 2*n+1
                    for i in range(1, 6):
                        tests += 1
                        shift = k0-i*j
                        negatives += shift < 0
                        reflected += k != k0
                        assert m-2*shift > 4*n
                        s = x+i*j*z
                        assert s*s <= n*(1+5*j)**2
                        # (s+(theta-k0)z) = x+(theta-shift)z
                        assert s-k0*z == x-shift*z
                        # Compare in the basis 1,theta after conjugation.
                        if k0 != k:
                            assert s-k0*z+m*z == s+k*z
                        # Recover Gram data after undoing the integral shear.
                        gram = (s*s, s*z, z*z)
                        a, b, d = gram
                        h = i*j
                        assert (a-2*h*b+h*h*d, b-h*d, d) == (x*x, x*z, z*z)
                        assert a-2*k0*b+(k0*k0+c)*d == (x-shift*z)**2+c*d
                        assert 2*b+(m-2*k0)*d == 2*x*z+(m-2*shift)*d
    return dict(cases=tests, negative=negatives, reflected=reflected)


def distant():
    # Test the explicit three-row obstruction outside the finite search range.
    from math import isqrt
    blocks = tests = 0
    smallest = None
    for w in range(5, 2**15, 4):
        m = isqrt(w-1)
        m -= 1-m % 2
        c = (w-m*m)//4
        if c > m:  # w=(m+2)^2
            continue
        blocks += 1
        for k in (2*m+2, 2*m+3, 2*m+4, 5*m+7, 10**8):
            q, r = divmod(-k-m, 3)
            shifts = [q+1]*r+[q]*(3-r)
            gap = k*k-sum(z*z for z in shifts)-2*c
            assert gap >= m*m+2*m+2
            assert 3*m+2*sum(shifts) == m-2*k
            assert gap+3*c+sum(z*z for z in shifts) == c+k*k
            smallest = min(gap, smallest) if smallest is not None else gap
            tests += 1
    return dict(nonsquare_arguments=blocks, positions=tests, minimum_gap=smallest)

def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    path = src.with_suffix(".json")
    result = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="Combinatorial and reflection checks only. No number field search.",
                  binary=[binary(n) for n in range(1, 8)],
                  toy=clusters(), shifts=reflected(), shear=single_shift(), distant=distant())
    raw = (json.dumps(result, ensure_ascii=False, indent=2)+"\n").encode()
    if args.check:
        if raw != path.read_bytes():
            raise SystemExit("record mismatch")
    else:
        path.write_bytes(raw)
    print("PASS", sum(s["spaces"] for s in result["binary"]),
          sum(s["forced"] for s in result["binary"]), result["toy"], result["shifts"], result["shear"], result["distant"])


if __name__ == "__main__":
    main()
