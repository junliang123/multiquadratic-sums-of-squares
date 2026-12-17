"""Exact small finite examples. These do not test asymptotic growth or rigidity."""
from fractions import Fraction as F
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json


def check(condition):
    if not condition:
        raise ArithmeticError("finite check failed")


def add(x, y):
    z = x.copy()
    for k, v in y.items():
        z[k] = z.get(k, 0) + v
    return {k: v for k, v in z.items() if v}


def mul(x, y):
    z = {}
    for a, u in x.items():
        for b, v in y.items():
            g = gcd(a, b)
            k = (a // g) * (b // g)
            z[k] = z.get(k, 0) + u * v * g
    return {k: v for k, v in z.items() if v}


def xor(a, b):
    return a * b // gcd(a, b)**2


def span(words):
    z = {1}
    for d in words:
        z |= {xor(u, d) for u in z}
    return z


def integral_at_two(z):
    # Every prime in this calculation is 1 mod 4. The tensor basis consists
    # of products of (1+sqrt(p))/2. Expand exactly in that basis.
    c = {}
    for d, a in z.items():
        primes = [p for p in SMALL if d % p == 0]
        check(prod(primes) == d)
        for s in span(primes):
            width = sum(s % p == 0 for p in primes)
            c[s] = c.get(s, 0) + a * (-1)**(len(primes) - width) * 2**width
    return all(v.denominator % 2 for v in c.values())


def member(z, mask):
    # z belongs to the module iff mask*z^2 is integral. For these odd
    # squarefree monomials the odd denominators can be checked separately.
    check(integral_at_two(z))
    for d, a in z.items():
        b = a.denominator
        while b % 2 == 0:
            b //= 2
        check(gcd(d, mask) % b == 0)


SMALL = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101, 109, 113)
check(all(p % 4 == 1 and all(p % n for n in range(2, isqrt(p)+1)) for p in SMALL))


def tree(b):
    # First level 5, auxiliary R=5*13*17. Each subsequent word uses
    # 5 and both old and new primes. No large height hypothesis is tested.
    R = 5 * 13 * 17
    words = [5 * SMALL[2*i] * SMALL[2*i+1] * SMALL[2*i+2] for i in range(1, b+1)]
    basis = span([xor(R, d) for d in words])
    check(len(basis) == 2**b)
    nonintegral = nodes = gaps = 0
    paths = []
    for leaf in range(2**b):
        if leaf.bit_count() % 2:
            continue
        z = {1: F(1)}
        previous = 5
        for k, d in enumerate(words):
            Q = prod(SMALL[:2*k+3])
            P, W = d // gcd(d, Q), gcd(d, Q)
            S = 1
            for j in range(k+1, b):
                if leaf & (1 << j):
                    S = xor(S, words[j])
            A, h = gcd(S, Q), gcd(S, P)
            D = gcd(W, A)
            C = xor(W, A)
            a = previous * (2 * (leaf >> (k+1)) + 1)
            s = {R: F(a, 2)}
            t = {d: F(1, h * D)}
            check(mul(t, t) == {1: F(P*C, A*h*h)})
            U, V = ({}, z) if leaf & (1 << k) else (z, {})
            member(U, A)
            member(V, C)
            y = add(U, mul(add(s, {d: t[d]/2}), V))
            member(y, A*h)
            if any(gcd(v.denominator, A*h) > 1 for v in y.values()):
                nonintegral += 1
            moved = {f: 2*v for f, v in y.items() if f % P == 0}
            recovered = mul(moved, {d: F(h*D, d)})
            check(recovered == V)
            check(add(y, mul(add(s, {d: t[d]/2}), {u: -v for u, v in recovered.items()})) == U)
            if k and A > 1:
                gaps += 1
            z = y
            previous = Q * P
            nodes += 1
        member(z, 1)
        check(set(z) <= basis)
        paths.append(z)
    full = {}
    for path in paths:
        full = add(full, path)
    sq = mul(full, full)
    member(sq, 1)
    check(set(sq) == basis and min(sq.values()) > 0)
    return dict(b=b, degree=len(basis), paths=len(paths), path_steps=nodes,
                odd_denominator_steps=nonintegral, later_nontrivial_masks=gaps,
                square_support=len(sq), square_constant=str(sq[1]))


def example():
    # Small blocks with the incidence pattern of Section 6. We do not
    # generate the enormous primes required by that section.
    primes = [p for p in range(3, 200) if all(p % n for n in range(2, isqrt(p)+1))]
    groups = [primes[3*j:3*j+3] for j in range(12)]
    words, queue, anchors, full = [], [], [], []
    count = 0
    all_words = {1}
    for i, block in enumerate(groups):
        P = prod(block)
        d = P * prod(anchors) * (queue.pop(0) if queue else 1)
        higher = {xor(u, d) for u in all_words}
        check(len(higher) == 2**i and all(f % P == 0 for f in higher))
        if i:
            for f in higher:
                g = gcd(f, prod(groups[i-1]))
                check(1 < g < prod(groups[i-1]))
                check(1 < gcd(f, words[-1]) < f)
                count += 1
        all_words |= higher
        words.append(d)
        anchors.append(block[0])
        queue.extend(block[1:])
    for j, group in enumerate(groups):
        if len({gcd(prod(group), f) for f in all_words}) == 8:
            full.append(j+1)
    check(full == [1, 2, 3, 4, 5, 6])
    return dict(total_words=len(all_words), tested_split_words=count,
                blocks_with_full_projection=full)


def trace_boundary():
    # w1=pq, w2=ps, with marks q and s. The restriction of w2 supplies
    # the admissible mask p on block 1. The first norm is not integral.
    p, q, s = 5, 13, 17
    V = span([p*q, p*s])
    L = min(gcd(f, p*q) for f in V if f % q == 0)
    g = F(q, p)
    check(L == q and g.denominator == p and 4*g < L and p*g == q)
    return dict(p=p, q=q, s=s, masked_norm=str(g), upper_without_integrality=str(4*g), L=L)


if __name__ == "__main__":
    file = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(file.read_bytes()).hexdigest(),
                  scope="Small exact forward and inverse paths, support, and a trace boundary. No infinite inference.",
                  trees=[tree(b) for b in range(2, 6)], blocks=example(), trace=trace_boundary())
    file.with_suffix(".json").write_bytes((json.dumps(result, indent=2) + "\n").encode())
    print(json.dumps(result, indent=2))
