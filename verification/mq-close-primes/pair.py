"""Finite exact checks for the close-prime merge. Python 3.10+, stdlib."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def mul(x, y, p, q):
    # Basis 1, sqrt(p), sqrt(q), sqrt(pq), indexed by two bits.
    z = [0] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i ^ j] += a*b * (p if i & j & 1 else 1) * (q if i & j & 2 else 1)
    return tuple(z)


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def integral(v, p, q):
    # Test y = (a+c*sqrt(p)+d*sqrt(q)+b*sqrt(pq))/4 by its characteristic
    # polynomial. The norm polynomial of 4*y comes from two quadratic norms.
    a, c, d, b = v
    r = a*a + q*d*d - p*c*c - p*q*b*b
    s = 2*a*d - 2*p*c*b
    coeff = (-4*a, 4*a*a+2*r-4*q*d*d, -4*a*r+4*q*d*s, r*r-q*s*s)
    return all(u % (4**i) == 0 for i, u in enumerate(coeff, 1))


def small_ring(p, q):
    h, gap = (p+q)//2, (q-p)//4
    check(p < q and p % 4 == q % 4 and h*h-p*q == 4*gap*gap, "center")
    check(integral((2*h, 0, 0, 2), p, q), "theta")
    check(integral((0, 2, 2, 0), p, q), "half sum")
    count = aligned = half_norms = recovered = identities = 0
    for v in product(range(-3, 5), repeat=4):
        if not integral(v, p, q):
            continue
        count += 1
        a, c, d, b = v
        check((c-d) % 2 == 0, "twice the coefficient difference")
        check(integral((2*c, 0, 2*b, 0), p, q), "2c+sqrt(q)V")
        check(integral((2*d, 2*b, 0, 0), p, q), "2d+sqrt(p)V")
        if c != d:
            continue
        aligned += 1
        # The two rows y and its simultaneous sign change have invariant
        # squared sum. No identity with an input pair is assumed here.
        v2 = (a, -c, -c, b)
        direct = tuple(F(x+y, 16) for x, y in zip(mul(v, v, p, q),
                                                  mul(v2, v2, p, q)))
        u, z, e = F(a-h*b, 4), F(b, 2), F(c, 4)
        uu, vv, cc, uv = 2*u*u, 2*z*z, 2*e*e, 2*u*z
        check((4*vv).denominator == (2*vv).denominator == 1, "V norm")
        if vv.denominator == 2:
            half_norms += 1
        else:
            check((4*cc).denominator == 1, "C norm after V norm integrality")
            recovered += 1
        const, linear = uu-gap**2*vv, 2*uv+h*vv+4*cc
        check(direct == (const+F(h, 2)*linear, 0, 0, linear/2), "pair expansion")
        for k in (-13, -1, 0, 2):
            # X=(2,-1), Z=(1,2). Keep both residual coefficients.
            residual0 = const - (5+5*k*k-5*gap**2)
            residual1 = linear - (10*k+5*h)
            back = uu-2*k*uv+k*k*vv
            check(back-5-4*k*cc == (gap**2+k*h+k*k)*(vv-5)
                  + residual0-k*residual1, "inverse shift identity")
            identities += 1
    check(aligned and recovered, "integral V norm present")
    if p % 4 == 1:
        check(half_norms, "half-integral V norm present in split example")
    return dict(p=p, q=q, grid=8**4, integral=count, aligned=aligned,
                half_integral_norms=half_norms, integral_norms=recovered,
                inverse_shift_identities=identities)


def sign_identities(p, q, bound, K, gap):
    # The symbols u,v below are the positive roots of p,q. Check both identities
    # involving square roots in the exact radical basis.
    unit = (1, 0, 0, 0)
    u, v = (0, 1, 0, 0), (0, 0, 1, 0)
    plus, minus = (0, 1, 1, 0), sub(v, u)
    th = tuple(F(z, 4) for z in mul(plus, plus, p, q))
    low = tuple(F(z, 4) for z in mul(minus, minus, p, q))
    high_bound = tuple(z+(1-K)*a for z, a in zip(th, unit))
    low_bound = tuple((1+K)*a-z for z, a in zip(low, unit))
    value = tuple(x+y for x, y in zip(mul(minus, high_bound, p, q),
                                      mul(plus, low_bound, p, q)))
    check(value == (0, 2*(K+gap), 2, 0), "sharp difference bound")
    check(sub(th, low) == (0, 0, 0, 1), "root difference")
    check(mul(th, low, p, q) == (gap**2, 0, 0, 0), "root product")
    check(p > 4*bound*(1+K+gap)**2 and gap**2 > 2*bound*(K+2)**2,
          "integer sufficient inequalities")
    check(F(gap**2, p) < 1 <= K < p and F(2*gap**2, p*p) < 1,
          "low root and U norm slack")


def trial_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def parameters(bound, residue):
    shifts = [bound+1+i*(2*bound+1) for i in range(3)]
    gap = isqrt(2*bound*(max(shifts)+2)**2)+1
    threshold = 4*bound*(1+max(shifts)+gap)**2
    p = threshold+residue
    while not (trial_prime(p) and trial_prime(p+4*gap)):
        p += 4
    q, h = p+4*gap, p+2*gap
    for K in shifts:
        check(K > bound, "negative shift")
        sign_identities(p, q, bound, K, gap)
    # Solve the two equations for alpha and gamma. Exhaust beta and delta.
    tested = 0
    for K, M in combinations(shifts, 2):
        check(h-K-M > 4*bound and M-K > 2*bound, "mixed separation")
        for beta, delta in product(range(-2*bound, 2*bound+1), repeat=2):
            gamma = -beta-(h-K-M)*delta
            alpha = K*beta+M*gamma-(K*M-gap**2)*delta
            if max(abs(alpha), abs(gamma)) <= 2*bound:
                check(not any((alpha, beta, gamma, delta)), "unique mixed zero")
            tested += 1
    # At exactly 2N the scalar inequalities alone need not force zero.
    K = shifts[0]
    M = K+2*bound
    alpha, beta, gamma, delta = -2*bound, 1, -1, 0
    check(alpha-K*beta-M*gamma+(K*M-gap**2)*delta == 0 and
          beta+gamma+(h-K-M)*delta == 0, "formal mixed boundary")
    return dict(N=bound, K=shifts, gap_over_four=gap, p=p, q=q,
                mixed_inputs=tested, formal_boundary=[alpha, beta, gamma, delta])


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(path.read_bytes()).hexdigest(),
                  scope="Finite coefficient grids, identities and parameter checks. "
                        "No exhaustive search over competitors or coefficient fields.",
                  grids=[small_ring(p, q) for p, q in [(5, 13), (3, 7), (7, 19), (13, 17)]],
                  parameters=[parameters(n, r) for n in (1, 2, 6) for r in (1, 3)])
    raw = (json.dumps(result, indent=2) + "\n").encode("utf-8")
    out = path.with_suffix(".json")
    if args.check:
        check(out.read_bytes() == raw, "byte comparison")
    else:
        out.write_bytes(raw)
    print("PASS", len(result["grids"]), len(result["parameters"]))


if __name__ == "__main__":
    main()
