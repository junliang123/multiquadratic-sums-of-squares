"""Exact, finite checks for the paired and reused-prime transfer arguments.

No random signs, analytic estimates of prime density or search over competing
representations. The miniature field uses deliberately small shifts.
"""
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path


def add(*xs):
    out = {}
    for x in xs:
        for d, c in x.items():
            out[d] = out.get(d, 0) + c
    return {d: c for d, c in out.items() if c}


def scale(x, k):
    return {d: c*k for d, c in x.items() if c*k}


def mul(x, y):
    out = {}
    for d, c in x.items():
        for e, b in y.items():
            f = gcd(d, e)
            u = (d//f)*(e//f)
            out[u] = out.get(u, 0)+c*b*f
    return {d: c for d, c in out.items() if c}


def flip(x, p):
    return {d: (-c if d % p == 0 else c) for d, c in x.items()}


def integral(x):
    # Expand sqrt(p) = 2 X_p - 1, X_p = (1+sqrt(p))/2 integral.
    out = {}
    for d, c in x.items():
        terms = {1: c}
        for p in (5, 13, 17, 29, 37):
            if d % p == 0:
                d //= p
                terms = add(scale(terms, -1), {j*p: 2*a for j, a in terms.items()})
        assert d == 1
        out = add(out, terms)
    return all(c.denominator == 1 for c in out.values())


def merge(u, v, d, f, shift, prime):
    assert shift % 2 and d % 4 == 1 and (d//prime) % prime
    t = {d: F(1, f)}
    y = add(u, mul(add({1: F(shift, 2)}, scale(t, F(1, 2))), v))
    vinv = scale(mul(add(y, scale(flip(y, prime), -1)), t), F(f*f, d))
    uinv = add(scale(add(y, flip(y, prime)), F(1, 2)),
               scale(vinv, F(-shift, 2)))
    assert vinv == v and uinv == u
    return y


def field():
    d1, d2 = 5*13, 17*29
    w = d1*d2
    d3 = w*37
    lam = 5*17
    # A small positive instance of the same path algebra.
    data = [(1, 2, 3, 5), (3, 7, 11, 17), (5, 13, 23, 31),
            (9, 29, 47, 63), (22, 62, 101, 147)]
    squares = []
    checks = 0
    for row in data:
        a, b, c, d = [{1: F(v)} for v in row]
        x = merge(a, b, d1, 5, 3, 13)
        y = merge(c, d, d1, 5, 11, 13)
        z = merge(x, y, d2, 17, 3*d1, 29)
        for t, h in [(x, 5), (y, 5), (z, lam)]:
            assert integral(scale(mul(t, t), h))
            checks += 1
        shift = lam*3
        assert gcd(shift, w) == lam
        root = mul(z, {1: F(shift, 2), d3: F(1, 2)})
        assert integral(root)
        assert add(root, flip(root, 37)) == scale(z, shift)
        assert mul(add(root, scale(flip(root, 37), -1)), {d3: F(1, d3)}) == z
        squares.append(mul(root, root))
    sums = [add(*(z for i, z in enumerate(squares) if mask >> i & 1))
            for mask in range(1 << len(squares))]
    assert len({y.get(1, 0) for y in sums}) == len(sums)
    assert all(integral(y) for y in sums)
    support = {1, d1, d2, w, 37, d1*37, d2*37, d3}
    diffs = []
    for i, x in enumerate(sums):
        for y in sums[:i]:
            h = add(x, scale(y, -1))
            assert set(h) == support and min(h.values()) > 0
            diffs.append(h)
    for i, h in enumerate(diffs):
        v = mul(h, diffs[-1-i])
        assert set(v) == support and min(v.values()) > 0
    # Wrong gcd in a trial last multiplier fails the forward integral test.
    fail = mul(z, {1: F(1, 2), d3: F(1, 2)})
    assert not integral(fail)
    return dict(degree=8, input_rows=len(data), inverse_merges=3*len(data),
                inverse_multipliers=len(data), type_checks=checks,
                subsets=len(sums), ordered_positive_differences=len(diffs),
                product_samples=len(diffs), wrong_multiplier_integral=False)


def bounds():
    # In log(q) units: Q=q^x, P=q^y, kappa=q^(-loss).
    cases = 0
    for x, loss, extra in product([1000, 1300, 5000, 20000],
                                   [F(0), F(1, 2), F(1)], [0, 1, 100, 10**7]):
        y = x-loss+extra
        # log_q of any constant <= 1000 can be bounded by 1 here.
        # Two terms in recovery, and in weighted maximal height.
        assert 1+9+F(x-998-y, 2) < 0 and 1+15+x-998-y < 0
        assert 1+15+x-998 < x+y-loss
        assert 1+3+x-998+y < x+y-loss
        # W <= Q^.55, c error <= lambda*Q^.1
        assert 2+F(x, 10)+F(F(55*x, 100)-y, 2) < 0
        assert 2+F(55*x, 100)+y < x+y-loss
        # Dominant prime case, and descent containing fixed coefficient.
        assert F(6*x, 10) < F(9*y, 10)
        assert 11+F(x, 10)-F(y, 2) < 0
        assert 17+F(x, 10)-F(9*y, 10) < 0
        assert 17+F(x, 10)+y < 3*(x+y)
        assert 17+F(x, 10)+F(y, 2) < F(6*(x+y), 10)
        cases += 1
    return cases


def halving():
    # Each prime can be in A only, in B only, in both, or in neither.
    primes = [5, 7, 11, 13, 17, 19, 23]
    cases = tight = 0
    for state in product(range(4), repeat=len(primes)):
        bins = [1, 1]
        a = b = support = 1
        for p, j in zip(primes, state):
            if j:
                support *= p
            if j & 1:
                a *= p
            if j & 2:
                b *= p
            if j == 2:
                bins[int(bins[0] > bins[1])] *= p
        for word in (1, b):
            y = word*bins[0]//gcd(word, bins[0])**2
            other = a*y//gcd(a, y)**2
            assert y*other <= support*max(primes)
            cases += 1
            tight += y*other == support*max(primes)
    assert tight
    return dict(patterns=4**len(primes), products=cases, equality=tight)


def reuse():
    # Each stage is a pair of primes. All later words can reuse any
    # subset of the designated pool. Work with actual integer products.
    primes = [(5, 7), (11, 13), (17, 19), (23, 29), (31, 37), (41, 43)]
    pools = [[1, a, b, a*b] for a, b in primes]
    counts = [0, 0, 0]
    for hs in product(*pools):
        c = [1]
        for h in hs:
            c.append(c[-1]*h)
        p = [a*b for a, b in primes]
        phi = [F(t, u) for t, u in zip(p, c[1:])]
        for i, old in enumerate(phi[:-1]):
            if old > min(phi[i+1:]):
                continue
            counts[0] += 1
            for v in range(i+1, len(p)):
                # Paying every reusable prime gives the largest possible cost.
                assert p[i]*c[v+1] <= p[v]*c[i+1]
                assert F(99*p[i], 100)*F(c[v+1], c[i+1]) < p[v]
                counts[1] += 1
    for u, v in product(product(*pools[:3]), repeat=2):
        a = reduce(int.__mul__, u)
        w = reduce(int.__mul__, v)
        f = gcd(a, w)
        child = a*w//(f*f)
        assert a*child == w*(a//f)**2
        counts[2] += 1
    return dict(pool_patterns=4**len(pools), suffix_minima=counts[0],
                gap_inequalities=counts[1], joint_products=counts[2])


if __name__ == '__main__':
    script = Path(__file__)
    result = dict(status='PASS', script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope='Finite arithmetic and path identities. No test of length or uniqueness.',
                  field=field(), logarithmic_bounds=bounds(), reuse=reuse(), halving=halving())
    raw = json.dumps(result, indent=2)+'\n'
    script.with_suffix('.json').write_bytes(raw.encode())
    print(raw, end='')
