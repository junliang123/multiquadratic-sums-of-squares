"""Finite exact tests of private-prime projection and the global merge.

The small examples test the algebra only. A separate growing-prime model
uses the numerical cutoffs. Neither model searches all representations.
"""
from fractions import Fraction as F
from math import prod, isqrt, lcm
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
        for p in (5, 13, 17, 29, 37, 41):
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


SHARED = (5*17, 5*13, 13*17)
PRIVATE = (29, 37, 41)


def xor(a, b):
    return a*b//gcd(a, b)**2


def selected(mask, data):
    return [v for i, v in enumerate(data) if mask >> i & 1]


def word(mask, data):
    d = 1
    for v in selected(mask, data):
        d = xor(d, v)
    return d


def projection():
    # At each shared prime all incidence sets have size at least two.
    count = restricted = sharp = 0
    for cols in product((3, 5, 6, 7), repeat=3):
        a = [prod(p for p, c in zip((5, 13, 17), cols) if c >> j & 1)
             for j in range(3)]
        w = [j*b for j, b in zip(PRIVATE, a)]
        for imask in range(1, 8):
            d = word(imask, w)
            j = prod(selected(imask, PRIVATE))
            for smask in range(8):
                s = prod(selected(smask, (5, 13, 17)))
                f = gcd(d, s)
                assert d*prod(selected(imask, a)) >= j*f*f
                count += 1
                sharp += d*prod(selected(imask, a)) == j*f*f
                if smask < 4:
                    pool = 5*13
                    assert d*prod(gcd(pool, v) for v in selected(imask, a)) >= j*f*f
                    restricted += 1

    w = [a*j for a, j in zip(SHARED, PRIVATE)]
    ds = [word(i, w) for i in range(8)]
    maximal = 0
    for support in range(1, 256):
        x = {d: F((-1)**i, 1) for i, d in enumerate(ds) if support >> i & 1}
        for i, d in enumerate(ds):
            if d not in x or any(e in x and i != j and i & j == i
                                 for j, e in enumerate(ds)):
                continue
            y = x
            for p in selected(i, PRIVATE):
                y = add(y, scale(flip(y, p), -1))
            assert y == {d: x[d]*2**i.bit_count()}
            maximal += 1
    bad = add({ds[1]: F(1)}, {ds[3]: F(1)})
    assert len(add(bad, scale(flip(bad, PRIVATE[0]), -1))) == 2
    for a, j, v in zip(SHARED, PRIVATE, w):
        x = {v: F(1, a)}
        assert integral(scale(mul(x, x), a)) and mul(x, x) == {1: F(j, a)}
        assert flip(x, j) != x
    return dict(incidences=64, inequalities=count, equal=sharp,
                restricted_inequalities=restricted, supports=255, maximal_terms=maximal,
                nonmaximal_terms_remaining=2, singleton_obstructions=3)


def small_field():
    ws = [a*j for a, j in zip(SHARED, PRIVATE)]
    ds = {word(i, ws) for i in range(8)}
    assert len(ds) == 8
    typed = proper = recovered = 0
    den = set()
    sq = []
    for k in (1, 3, 10, 40):
        # All eight paths have their own input. Every test word is 1 mod 4.
        x = {u: {1: F(1+k*(u+1))} for u in range(8)}
        q = 1
        for i, (a, j, w) in enumerate(zip(SHARED, PRIVATE, ws)):
            out = {}
            for u in sorted(x):
                if u >> i & 1:
                    continue
                v = u | (1 << i)
                s = word(u, SHARED)
                f = gcd(a, s)
                den.add(f)
                assert xor(s, a) == word(v, SHARED)
                assert integral(scale(mul(x[u], x[u]), s))
                assert integral(scale(mul(x[v], x[v]), xor(s, a)))
                y = merge(x[u], x[v], w, f, (3+2*u)*q, j)
                assert integral(scale(mul(y, y), s))
                assert flip(x[u], j) == x[u] and flip(x[v], j) == x[v]
                proper += not integral(y)
                recovered += 1
                typed += 3
                out[u] = y
            x = out
            q = lcm(q, w)
        assert integral(x[0]) and set(x[0]) == ds
        sq.append(mul(x[0], x[0]))
    assert proper > 0
    sums = [add(*selected(i, sq)) for i in range(16)]
    assert all(integral(v) for v in sums)
    for k, v in enumerate(sums):
        for u in sums[:k]:
            diff = add(v, scale(u, -1))
            assert set(diff) == ds and min(diff.values()) > 0
    return dict(degree=8, rows=4, width=8, type_checks=typed, nonintegral=proper,
                slope_denominators=sorted(den), inversions=recovered, subsets=16,
                all_coordinates_positive=120)


def primes(n):
    a = bytearray([1])*(n+1)
    for p in range(2, isqrt(n)+1):
        if a[p]:
            a[p*p::p] = bytes(1+(n-p*p)//p)
    return (p for p in range(101, n+1, 4) if a[p] and p != 1009)


def large():
    # Compare every shift and descent error using integer square roots.
    stream = primes(1200000)
    r = 1009
    assert all(r % d for d in range(2, isqrt(r)+1))
    q, n = r, 2
    stats = []
    for i, a in enumerate(SHARED):
        threshold = (100*q**16)**2*a
        j = 1
        factors = 0
        while j <= threshold:
            j *= next(stream)
            factors += 1
        w = j*a
        assert q >= max(n, 800) and gcd(j, q) == 1 and w % 4 == 1
        # Each later ratio is even larger than this cutoff.
        assert j > 36*n*r*r*a
        T = q**6
        lo, hi = isqrt(w), isqrt(w)+1
        previous = 0
        shifts = 0
        for f in sorted(gcd(word(u, SHARED), a)
                        for u in range(0, 8, 2**(i+1))):
            # c=2s an odd multiple of q; target e=(c-t)/2.
            c = ((hi//f+2*(previous+8*n*q))//q+1)*q
            if not (c//q) % 2:
                c += q
            assert (c-2*(previous+8*n*q))*f > hi
            previous = (c-lo//f+1)//2
            assert 1+previous <= T and lo > 2*T*f
            assert 4*q*n*T*f*(hi+T*f) < w
            shifts += 1
        stats.append(dict(primes=factors, private_bits=j.bit_length(),
                          prefix_bits=q.bit_length(), shifts=shifts))
        n *= (hi+T)**2
        q = lcm(q, w)
    return stats


if __name__ == '__main__':
    path = Path(__file__)
    result = dict(status='PASS', script_sha256=sha256(path.read_bytes()).hexdigest(),
                  scope='Exact finite projection, typed entries, inverse merges and growth tests only.',
                  projection=projection(), field=small_field(), scales=large())
    data = json.dumps(result, indent=2)+'\n'
    path.with_suffix('.json').write_bytes(data.encode())
    print(data, end='')
