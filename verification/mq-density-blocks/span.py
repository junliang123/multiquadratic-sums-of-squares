"""Small exact spans for the dimension argument. No estimate of the asymptotic range."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path


def echelon(rows):
    """Canonical basis over Q and its pivot positions."""
    z = [list(map(Fraction, r)) for r in rows]
    idx = []
    for i in range(len(z[0])):
        k = len(idx)
        p = next((j for j in range(k, len(z)) if z[j][i]), None)
        if p is None:
            continue
        z[p], z[k] = z[k], z[p]
        z[k] = [a / z[k][i] for a in z[k]]
        for j in range(len(z)):
            if j != k and z[j][i]:
                v = z[j][i]
                z[j] = [x-v*y for x, y in zip(z[j], z[k])]
        idx.append(i)
    return z[:len(idx)], idx


def rank(rows):
    return len(echelon(rows)[0])


def sample(primes):
    assert all(p % 4 == 1 and all(p % k for k in range(2, isqrt(p)+1)) for p in primes)
    w = prod(primes)
    m = isqrt(w)
    m -= 1-m % 2
    C = w-m*m
    assert C > 0 and C % 4 == 0 and m*m < w < (m+2)**2
    pairs = []
    for k in range(1, len(primes)):
        for vals in combinations(primes, k):
            a = prod(vals)
            b = w//a
            if a < b:
                pairs.append((a, b))
    pairs.sort()
    h = len(pairs)
    assert h == 2**(len(primes)-1)-1
    M = 3+3*h
    # Independently chosen unimodular matrices. Reduction is tested separately.
    bases = []
    for i in range(h):
        x, y = i % 5-2, i % 7-3
        bases.append((1+x*y, x, y, 1))

    def check(row):
        A, B, E = row[:3]
        inner = energy = 0
        for i, ((a, b), (x, y, z, v)) in enumerate(zip(pairs, bases)):
            f, g, k = row[3+3*i:6+3*i]
            inner += f*x*z+g*(x*v+y*z)+k*y*v
            energy += a*(f*x*x+2*g*x*y+k*y*y)+b*(f*z*z+2*g*z*v+k*v*v)
        assert 4*inner == m*A+2*B
        assert 4*energy == 4*E+4*m*B+(w+m*m)*A

    def witness(j, c, d, A, B, E):
        # The mixed term is c sqrt(a) + d sqrt(b).
        x, y, z, v = bases[j]
        assert x*v-y*z == 1
        r, s = v*c-y*d, -z*c+x*d
        assert (x*r+y*s, z*r+v*s) == (c, d)
        row = [A, B, E]+[0]*(3*h)
        row[3+3*j:6+3*j] = [r*r, r*s, s*s]
        check(row)
        return row

    def mixed(j, u):
        a, b = pairs[j]
        ones = (a-1)*(u*u-b)
        assert ones >= 0
        E = (u-m)**2 + ones
        for K in (0, 5, 13):
            # S=(u-m,1,...,1), Z=(2,0,...,0), X=S+KZ.
            assert (u-m)**2 + ones + C + 2*m*u == a*u*u+b
            assert 4*K*K+4*K*(u-m)+E == (u-m+2*K)**2+ones
        return witness(j, u, 1, 4, 2*(u-m), E)

    span = []
    for j, (a, b) in enumerate(pairs):
        # Two Galois conjugates contribute the same span as their two
        # rational coefficient vectors: (3 +/- 2 sqrt(2))*left+right.
        left = witness(j, 1, 0, 0, 0, a)
        right = witness(j, 0, 1, 0, 0, b)
        rational = [3*x+y for x, y in zip(left, right)]
        radical = [2*x for x in left]
        assert all(2*i-3*k == 2*r for i, k, r in zip(rational, radical, right))
        check(rational)
        check(radical)
        span.extend([rational, radical, mixed(j, m)])
    reduced, pivots = echelon(span)
    assert len(pivots) == M-3 and rank([r[3:] for r in reduced]) == M-3
    assert all(row[1] == 0 for row in reduced)
    for row in reduced:
        check(row)
    # A new failure may break injectivity when the data are large relative to m.
    extra = [mixed(j, m+1) for j in range(h)]
    full, _ = echelon(span+extra)
    pure = [4, -2*m, -C]+[0]*(3*h)
    assert len(full) == M-2 and rank([r[3:] for r in full]) == M-3
    assert rank(full+[pure]) == M-2
    check(pure)
    for row in full:
        check(row)
    # Duplicating witnesses or changing the order preserves the rational space.
    rev, _ = echelon(list(reversed(span))+[span[-1]])
    assert reduced == rev
    height = max(max(abs(x.numerator), x.denominator) for row in reduced for x in row)
    return dict(w=w, m=m, C=C, pairs=h, dimension=M, graph_rank=M-3,
                extended_rank=M-2, pure=pure[:3], graph_height=height,
                sha256_basis=sha256(repr(reduced).encode()).hexdigest())


def check_exponents():
    # Symbolic exponents after taking logs to base T; T>=max(4,2^t).
    examples = []
    for t in range(1, 257):
        M = 3*2**(t-1)
        d = (100*M)**6
        b = 20*d
        assert 2*M+12*M == 14*M
        assert M+M*M*(28*M+1) <= d
        assert 14*M*(M+1) < 100*M*M
        assert 3*100*M*M + 12 < d
        assert 2*d-b//2 == -8*d and 2+7-7*d <= -2
        # b<=2^(60+6t). Hence 10*d*b^(M+1) <= b^(M+2).
        assert b <= 2**(60+6*t)
        assert (60+6*t)*(M+2) <= 200*t*2**t
        if t in [1, 2, 3, 5, 10, 16, 64, 256]:
            examples.append([t, str(M), str(d), str(b)])
    return examples


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    f = Path(__file__)
    primes = (5, 13, 17, 29, 37, 41)
    samples = [sample(primes[:t]) for t in range(2, 7)]
    data = dict(status="PASS", script_sha256=sha256(f.read_bytes()).hexdigest(),
                scope="Exact equation tests in chosen bases and selected exponent comparisons.",
                samples=samples, exponents_t_max=256, exponents=check_exponents())
    output = f.with_suffix(".json")
    raw = (json.dumps(data, ensure_ascii=False, indent=2)+"\n").encode()
    if args.check:
        if output.read_bytes() != raw:
            raise SystemExit("record mismatch")
    else:
        output.write_bytes(raw)
    print("PASS", [(s["graph_rank"], s["extended_rank"]) for s in samples])


if __name__ == "__main__":
    main()
