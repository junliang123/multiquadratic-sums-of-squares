"""Finite exact checks of the reused-prime partner and auxiliary steps.

One main pair and one extra radical, with genuine squarefree prime blocks.
The width is deliberately tiny. This is not a test of the Gram input or
of uniqueness. No external packages or floating point arithmetic are used.
"""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path


def primes(limit):
    sieve = bytearray(b"\1") * (limit + 1)
    sieve[0:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p)//p + 1)
    return (p for p in range(5, limit + 1, 4) if sieve[p])


def xor(x, y):
    g = gcd(x, y)
    return (x//g)*(y//g)


def ceil_sqrt(n):
    return isqrt(n - 1) + 1


def nearest(d, residue, modulus):
    # Integer midpoint between two candidates since modulus is even.
    assert modulus % 2 == 0
    return residue + modulus*((isqrt(d) - residue + modulus//2)//modulus)


def pair_add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(x, a):
    return tuple(t*a for t in x)


def mul(x, y, d):
    return x[0]*y[0]+d*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def check_row(d, lam, q, c, aux):
    # X = 1 + (shift + sqrt(d)/lam)/2, with shift an odd multiple of q.
    base = isqrt(d)//lam + 16*q**4
    shift = q*(2*((base+q)//(2*q))+1)
    assert shift % (2*q) == q
    assert (shift - 16*q**4)*lam > isqrt(d)
    assert (shift+2-2*q**6)*lam <= isqrt(d)
    x = (1+F(shift, 2), F(1, 2*lam))
    g = mul(x, x, d)
    a, b = scale(g, lam)
    # In the basis 1,(1+sqrt(d))/2.
    assert (a-b).denominator == (2*b).denominator == 1
    assert g[1].denominator > 2

    # Y = y0 + sqrt(aux)*y1. Expand in the tensor basis for the
    # coprime squarefree radicands d and aux/d, both 1 modulo four.
    assert aux % d == 0 and gcd(d, aux//d) == 1
    assert d % 4 == aux % 4 == 1
    y0, y1 = scale(x, F(c, 2)), scale(x, F(1, 2))
    a, b, e, f = y0[0], y0[1], d*y1[1], y1[0]
    integral = (a-b-e+f, 2*(b-f), 2*(e-f), 4*f)
    assert all(k.denominator == 1 for k in integral)
    z, v = scale(y0, 2), scale(y1, 2)
    assert v == x and z == scale(v, c)
    assert pair_add(mul(z, z, d), scale(mul(v, v, d), aux)) == scale(g, c*c+aux)
    assert mul(z, v, d) == scale(g, c)
    return dict(input_row=[1, 1], old_type_needed=True, integral_output=True,
                exact_inverse=True, norm_coefficients_checked=2)


def run():
    pool = list(primes(850_000))
    marked = [1, 13, 17, 41*53, 29, 1, 61, 1, 5, 1]
    assert all(p in pool for p in [5, 13, 17, 29, 37, 41, 53, 61])
    stream = (p for p in pool if p > 100)

    def bigger_than(n):
        value = 1
        while value <= n:
            value *= next(stream)
        return value

    # r=1, s=3, main i=5, auxiliary partner t=7 and top u=9.
    cprod = [prod(marked[:i+1]) for i in range(10)]
    blocks = [1, 13*37]
    q, n0, degree = blocks[1], 9, 4
    assert q >= 100*degree and 4*n0*cprod[1] < q and n0 <= q**3
    for i in range(2, 9):
        lower = blocks[-1]
        if i == 4:
            lower = max(lower, q**1000)
        if i == 5:
            lower = max(lower, q**1020*cprod[4])
        blocks.append(marked[i]*bigger_than(lower))
    pre = [prod(blocks[:i+1]) for i in range(9)]
    qlast, cap = pre[5], pre[7]
    lam = blocks[3]//marked[3]
    words = [1, blocks[1], blocks[2], blocks[3]*13*17, blocks[4]*53,
             blocks[5]*13*41*29, blocks[6], blocks[7]*13*61, blocks[8]]
    d = xor(words[3], words[5])
    assert gcd(d, q) == 1 and marked[3] > q and d % lam == 0
    old = xor(xor(words[7], 13*5), d)
    assert gcd(old, qlast) == d and old % lam == 0

    # Make the nearest representative have an extra factor from block 8.
    top = bigger_than(max(blocks[8], 10_000*qlast**8*cap**3*cprod[9]))
    for trial in range(1, 101):
        aux = top*old
        c = nearest(aux, lam, 2*cap)
        if gcd(c, old) == 5*lam:
            break
        top *= next(stream)
    else:
        raise AssertionError("No sample with the extra common factor")
    blocks.append(top)
    words.append(top*13*5)
    pre.append(pre[-1]*top)
    assert aux == xor(xor(words[7], words[9]), d)
    for i in range(1, 10):
        assert words[i] % 4 == 1
        assert words[i]//gcd(words[i], pre[i-1]) == blocks[i]
        assert gcd(blocks[i], prod(words[i+1:])) == marked[i]
        assert blocks[i]*cprod[i-1] > blocks[i-1]*cprod[i]

    def gap(start, end, mask, weighted):
        assert weighted < blocks[start]
        for k in range(start+1, end):
            used = gcd(mask, pre[k]//pre[start])
            assert weighted*used < blocks[k]
        return end-start-1

    count = gap(1, 5, lam, 4*n0) + gap(1, 5, xor(lam, d), 4*n0)
    # Without the split, this sufficient inequality already fails at s.
    assert 4*n0*gcd(d, pre[3]//q) >= blocks[3]
    p, bigq = blocks[5], pre[4]
    a, second = gcd(lam, bigq), gcd(xor(d, lam), bigq)
    assert a == lam and second == 17*53*29 and bigq >= q**1000
    a_bound, t_bound = q*q*pre[3]*cprod[4], q*pre[3]
    assert a*second <= a_bound and a <= t_bound
    assert 16*q**15*(ceil_sqrt(p*a_bound)+t_bound) < p
    assert 4*q**9*(ceil_sqrt(p*a*second)+q**6*a) < p
    geo = 4*q**15*(a+ceil_sqrt(p*a*second))
    assert geo < p and 2*q**3*(q**12+p*bigq) <= qlast**3
    assert old <= cap*cprod[8] and top > 10_000*qlast**8*cap**3*cprod[9]
    assert c > 0 and gcd(c, cap) == lam and (c-lam) % (2*cap) == 0
    assert (c-cap)**2 <= aux <= (c+cap)**2 and c > cap
    err = abs(c*c-aux)
    assert err**2 <= 9*cap**2*aux
    assert qlast**4*err < lam*top and qlast**3*err < top
    new_mask = gcd(c, old)
    assert gcd(new_mask, cap) == lam and new_mask//lam == 5
    count += gap(5, 9, new_mask, geo)
    assert gcd(new_mask, blocks[7]) == 1
    assert 4*lam*qlast**3 > p  # A maximal-height substitute can be too large.
    digest = sha256()
    for word in words[1:]:
        raw = word.to_bytes((word.bit_length()+7)//8, 'big')
        digest.update(len(raw).to_bytes(4, 'big')+raw)
    return dict(blocks=9, degree=degree, word_sha256=digest.hexdigest(),
                block_bits=[p.bit_length() for p in blocks[1:]],
                reused_products=marked[1:], start_q=q, start_norm_bound=n0,
                partner_private_product=lam, gap_checks=count,
                unsplit_partner_bound_fails=True, auxiliary_trials=trial,
                extra_factor_after_auxiliary=5, excluded_at_partner_t=True,
                row=check_row(d, lam, q, c, aux))


if __name__ == '__main__':
    path = Path(__file__)
    out = dict(status='PASS', script_sha256=sha256(path.read_bytes()).hexdigest(),
               scope='Finite tower, inequalities and exact row identities only.',
               sample=run())
    data = json.dumps(out, indent=2)+'\n'
    path.with_suffix('.json').write_bytes(data.encode('utf-8'))
    print(data, end='')
