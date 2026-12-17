"""Exact finite checks for local types and Walsh multipliers, Python 3.10+.

This checks arithmetic identities and examples, not the infinite transfer
or the matrix input. Polynomials use masks for the square roots of p*.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def odd_valuations():
    cases = losses = 0
    for e, s, d, j in product((1, 2, 3, 4, 5, 6, 8), (0, 1), (0, 1), range(-9, 10)):
        b = F(j, e)
        if 2*b+d+s < 0:
            continue
        a = b+s*d
        assert 2*a+(s ^ d) >= 0
        if e == 1 or s == d:
            assert a >= 0
        cases += 1
        losses += int(a < 0)
    # In Q(sqrt(5)), S=5, d=1, x=1/sqrt(5). The old factor is sharp.
    assert 5*F(1, 5) == 1 and losses
    return dict(cases=cases, negative_old_valuations=losses, sharp_old_prime=5)


def bits(mask):
    while mask:
        i = mask & -mask
        yield i.bit_length()-1
        mask ^= i


def chi(i, g):
    return 1-2*((i & g).bit_count() % 2)


def plus(x, y):
    ans = x.copy()
    for i, c in y.items():
        ans[i] = ans.get(i, 0)+c
        if not ans[i]:
            del ans[i]
    return ans


def scale(x, c):
    return {i: v*c for i, v in x.items() if v*c}


def twice_integral(x):
    # Substitute u_p = 2 z_p - 1, z_p = (1+sqrt(p*))/2 integral.
    coeff = {}
    for i, c in x.items():
        sub = i
        while True:
            v = c * ((-1)**((i ^ sub).bit_count())) * (1 << sub.bit_count())
            coeff[sub] = coeff.get(sub, 0)+v
            if sub == 0:
                break
            sub = (sub-1) & i
    return all(v.denominator % 2 for v in coeff.values())


def phase(d, s, bad):
    count = (d & bad).bit_count()
    assert count % 2 == 0
    return (count//2+(d & s & bad).bit_count()) % 2


def operator(xs, j, pstar, shift, reciprocal):
    # L_p x = (x+Tx)/2 + theta*(x-Tx)/2.
    delta = 1 << j
    h = F(1, pstar) if reciprocal else F(1)
    for sign in (1, -1):
        assert twice_integral({0: F(1, 2), delta: sign*h/2})
    out = []
    for i, x in enumerate(xs):
        y = xs[i ^ shift]
        minus = plus(x, scale(y, -1))
        changed = {k ^ delta: v*h*(pstar if k & delta else 1) for k, v in minus.items()}
        out.append(scale(plus(plus(x, y), changed), F(1, 2)))
    return out


def local_transform():
    primes = (11, 19, 31, 13, 17, 29)
    star = tuple(p if p % 4 == 1 else -p for p in primes)
    bad = sum(1 << i for i, p in enumerate(star) if p < 0)
    assert bad == 7
    for p in primes[:3]:
        assert F(1-p, 4).denominator == 2
    # Independent words: all q's, switches 12 and 13. The affine
    # four-point support is indexed by the odd indices of the span.
    basis = (0b111000, 0b011011, 0b101101)
    ds = [0]
    for u in basis:
        ds += [w ^ u for w in ds]
    assert len(set(ds)) == 8
    support = (1, 3, 5, 7)
    shifts = [sum(1 << k for k, b in enumerate(basis) if b >> j & 1)
              for j in range(len(primes))]
    value = [prod(primes[j] for j in bits(i)) for i in range(64)]
    rads = [value[ds[i]] for i in support]
    assert all(76**2 < d < 88**2 for d in rads)
    assert (3*88-76)//4 == 47 < 76
    for s in range(64):
        signs = [(-1)**phase(d, s, bad) for d in ds]
        xs = []
        for g in range(8):
            # sqrt(d) = (-1)^(omega_3(d)/2) times the product of u_p.
            x = {}
            for i in support:
                d = ds[i]
                sign = signs[i]*chi(i, g)*(-1)**((d & bad).bit_count()//2)
                x[d] = F(sign, 4*gcd(value[d], value[s]))
            assert twice_integral(x)
            xs.append(x)
        if s == 0:
            assert [signs[i] for i in support] == [1, -1, -1, -1]
            assert all(prod(signs[i]*chi(i, g) for i in support) == -1 for g in range(8))
        ys = xs
        for j in range(6):
            ys = operator(ys, j, star[j], shifts[j], not (s >> j & 1))
        for g, y in enumerate(ys):
            coefficient = F(sum(chi(i, g) for i in support), 4)
            assert coefficient in (0, -1, 1)
            assert y == ({0: coefficient} if coefficient else {})
        for j in reversed(range(6)):
            ys = operator(ys, j, star[j], shifts[j], bool(s >> j & 1))
        assert ys == xs
    return dict(masks=64, sign_images=8, prime_operators=6, round_trips=64,
                wrong_unsigned_factors=3, rank_two_radicands=rads,
                height_upper_strict=47, unweighted_minimum_above=76)


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def polar(q, x, y):
    return ((q >> x) ^ (q >> y) ^ (q >> (x ^ y)) ^ q) & 1


def polar_rank(q, space):
    return rank(sum(polar(q, x, y) << j for j, y in enumerate(space)) for x in space)


def spectrum(q, n, r):
    coeff = [sum((1-2*((q >> x) & 1))*chi(x, g) for x in range(n)) for g in range(n)]
    assert r % 2 == 0
    assert set(abs(c) for c in coeff) <= {0, n >> (r//2)}
    assert sum(bool(c) for c in coeff) == 1 << r
    for i in range(n):
        assert sum(c*chi(i, g) for g, c in enumerate(coeff)) == n*(1-2*((q >> i) & 1))


def affine_tests():
    # A Boolean function on three bits has degree <= 2 iff its parity is even.
    ranks = {}
    for phase_table in range(256):
        if phase_table.bit_count() % 2 == 0:
            r = polar_rank(phase_table, range(8))
            spectrum(phase_table, 8, r)
            ranks[phase_table] = r
    # All restrictions of x_0 x_1. Affine interpolation may remove the loss.
    q = 0b10001000
    improved = reduced = 0
    for support in range(1, 256):
        indices = list(bits(support))
        diffs = [u ^ indices[0] for u in indices]
        restricted = polar_rank(q, diffs)
        best = min(r for f, r in ranks.items() if not ((q ^ f) & support))
        assert best <= restricted <= ranks[q]
        reduced += int(restricted < ranks[q])
        improved += int(best < restricted)
        if rank(diffs) == len(indices)-1:
            assert best == 0
    assert reduced and improved
    # Even subsets of five primes 3 mod 4 give a nondegenerate rank-four form.
    words = [i | ((i.bit_count() % 2) << 4) for i in range(16)]
    for s in range(32):
        q = sum(phase(d, s, 31) << i for i, d in enumerate(words))
        assert polar_rank(q, range(16)) == 4
        spectrum(q, 16, 4)
    return dict(three_bit_quadratics=len(ranks), nonempty_supports=255,
                lower_difference_rank=reduced, strict_interpolation_improvements=improved,
                rank_four_masks=32)


def dyadic_prime(k):
    """A proven prime strictly between 2^k and 2^(k+1)."""
    lo = 1 << k
    if k <= 19:
        for p in range(lo+1, 2*lo, 2):
            if all(p % f for f in range(3, isqrt(p)+1, 2)):
                return p
    else:
        step = 1 << ((k+2)//2)
        for p in range(lo+1, 2*lo, step):
            assert (p-1) % step == 0 and step*step > p
            for a in (3, 5, 7, 11, 13, 17):
                residue = pow(a, (p-1)//2, p)
                if residue == p-1:
                    # Every prime factor has order divisible by step for a.
                    return p
                if residue != 1:
                    break
    raise AssertionError("No certified prime in the chosen interval")


def triples():
    def label(k):
        p, q, r = [dyadic_prime(k+j) for j in range(3)]
        chosen = (p, q) if p % 4 == q % 4 else (r, p if r % 4 == p % 4 else q)
        assert prod(chosen) % 4 == 1
        return prod(chosen)

    n = 5
    data = [(label(12*j), label(12*j+3), label(24*j+6)) for j in range(1, n+1)]
    seen = 1
    for a, c, b in data:
        for word in (a, c, b):
            assert gcd(seen, word) == 1
            seen *= word
        assert a < c < b
        # Any pair of labels in a triple must contain at least one shared
        # label in an arbitrary generating set. Every possible choice
        # has a cheap full-space test. The first stops working on ker tau.
        for s, test in ((a, a*c), (c, a*c), (b, b*c)):
            assert F(test, gcd(test, s)**2) <= 1 << 10
    cases = 0
    for mask, ii, jj in product(range(1 << n), repeat=3):
        if mask & ii:
            continue
        s = prod(data[j][1] for j in bits(mask))
        radical = prod(data[j][0] for j in bits(ii))*prod(data[j][2] for j in bits(jj))
        radical *= prod(data[j][1] for j in bits(ii ^ jj))
        lower = prod(data[j][0] for j in bits(ii))
        lower *= prod(F(data[j][2], data[j][1]) for j in bits(jj))
        assert F(radical, gcd(radical, s)**2) >= lower
        cases += 1
    assert cases == 6**n
    return dict(triples=n, intersection_kernel_cases=cases,
                full_space_cheap_tests=3*n, maximum_test_squared_height=1 << 10)


if __name__ == '__main__':
    script = Path(__file__)
    output = dict(status='PASS', script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope='Finite arithmetic and support checks only.',
                  odd=odd_valuations(), dyadic=local_transform(),
                  affine=affine_tests(), kernels=triples())
    raw = json.dumps(output, indent=2)+'\n'
    script.with_suffix('.json').write_bytes(raw.encode('utf-8'))
    print(raw, end='')
