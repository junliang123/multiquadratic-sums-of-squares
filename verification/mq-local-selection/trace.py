"""Exact finite tests accompanying research/open-directions/mq-local-trace.md.

Python 3.10+, standard library only. Run with --check to compare the saved JSON.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok: bool, what: str) -> None:
    if not ok:
        raise AssertionError(what)


# A pair (a, b) represents a+b*sqrt(5). Denominators are kept separate.
def mul(x, y):
    return x[0]*y[0]+5*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def old_integral(pair, den):
    a, b = pair
    return (2*a) % den == 0 and (a*a-5*b*b) % (den*den) == 0


def new_integral(pair, other, den, p):
    """Test the characteristic polynomial in Q(sqrt(5),sqrt(p))."""
    u, v = pair
    s, t = other
    # Multiply over both signs of sqrt(p), then take the norm over Q(sqrt(5)).
    a1, a0 = -2*u, u*u+5*v*v-p*(s*s+5*t*t)
    b1, b0 = -2*v, 2*u*v-2*p*s*t
    coeffs = (2*a1, a1*a1+2*a0-5*b1*b1, 2*a1*a0-10*b1*b0, a0*a0-5*b0*b0)
    return all(c % den**j == 0 for j, c in enumerate(coeffs, 1))


def local():
    # x=(A+B*sqrt(P))/(2*M'*h), A=a*M'*h+b*h*sqrt(5), B=c*M'+d*sqrt(5).
    # X consists of n copies of the pair (x, tau(x)). Only B != 0 is tested.
    # This finite grid tests both the hypothesis on M'g and the divisibility step.
    blocks = (3, 7, 21, 33, 39)
    tested = admitted = accepted = rejected = nonrational = mixed = 0
    exceptions = strict = 0
    for p in blocks:
        for h in (d for d in range(1, p+1) if p % d == 0):
            for old in (1, 5):
                m = old*h
                for a, b, c, d in product(range(-2, 3), repeat=4):
                    if not (c or d):
                        continue
                    tested += 1
                    left, right = (a*m, b*h), (c*old, d)
                    aa, bb, ab = mul(left, left), mul(right, right), mul(left, right)
                    body = tuple(u+p*v for u, v in zip(aa, bb))
                    if not new_integral(body, tuple(2*v for v in ab), 4*m, p):
                        continue
                    admitted += 1
                    for n in sorted({1, h}):
                        # M'g = n*(A^2+P*B^2)/(2*M'*h^2).
                        den = 2*old*h*h
                        g = tuple(n*v for v in body)
                        if not old_integral(g, den):
                            rejected += 1
                            check(n != h, "h repetitions clear the new denominator")
                            exceptions += int((p//h)*den > 4*g[0])
                            continue
                        accepted += 1
                        nonrational += int(g[1] != 0)
                        mixed += int(bool(a or b))
                        # Use den for both old elements:
                        # M'*(X+tau(X))^2 and M'*(X-tau(X))^2/(P/h).
                        plus = tuple(4*n*v for v in aa)
                        quotient = tuple(4*n*h*v for v in bb)
                        check(old_integral(plus, den), "integral invariant term")
                        check(old_integral(quotient, den), "integral anti-invariant quotient")
                        check(all(u+(p//h)*v == 4*t for u, v, t in zip(plus, quotient, g)),
                              "two-conjugate identity")
                        check(den <= quotient[0] and (p//h)*quotient[0] <= 4*g[0],
                              "local trace bound")
                        strict += int(den < quotient[0] and (p//h)*quotient[0] < 4*g[0])
    check(min(admitted, accepted, rejected, mixed, nonrational, strict, exceptions) > 0,
          "nonvacuous grid")
    # Separate one-entry example: X=1/sqrt(7), h=P=7, M'=W=1.
    bad = Fraction(1, 7)
    check(7*bad == 1 and bad.denominator > 1 and 4*bad < 1,
          "failure without old integrality")
    return {"old_field": "Q(sqrt(5))", "P": blocks, "M_prime": [1, 5],
            "h": "every positive divisor of P", "coefficient_range": [-2, 2],
            "noninvariant_x_tested": tested, "x_with_Mx2_integral": admitted,
            "vectors": "n copies of (x,tau(x)), n in {1,h}",
            "vectors_with_old_integrality": accepted,
            "among_accepted_nonrational_g": nonrational, "among_accepted_mixed_x": mixed,
            "among_accepted_both_trace_inequalities_strict": strict,
            "vectors_without_old_integrality": rejected,
            "among_rejected_failing_trace_bound": exceptions,
            "one_entry_counterexample": {"P": 7, "h": 7, "M_prime": 1,
                                         "X": "1/sqrt(7)", "four_M_prime_Tg": str(4*bad)}}


def xor(a, b):
    return a*b//gcd(a, b)**2


def span(words):
    out = {1}
    for w in words:
        out |= {xor(w, x) for x in out}
    return out


def certified_prime(h, c):
    p = (c << h)+1
    check(c % 2 == 1 and (1 << h)**2 > p, "certificate size")
    # For every prime divisor l of p, the order of 3 mod l divides c*2^h
    # but not c*2^(h-1). Thus l > 2^h > sqrt(p).
    check(pow(3, (p-1)//2, p) == p-1, "order certificate")
    return p


def packed():
    # Finite miniature of (14). The number of directions is chosen separately
    # from the asymptotic sequence m_i. No floating point or probable-prime test.
    prev = (3, 5, 7, 11, 13, 17)
    small = (19, 23, 29)
    check(all(all(p % d for d in range(2, isqrt(p)+1)) for p in prev+small),
          "small primes")
    certs = ((208, 65911), (1104, 65845), (1105, 65795), (1106, 66403))
    big = tuple(certified_prime(h, c) for h, c in certs)
    X = 1 << 224
    check(X < big[0] < 2*X and all((1 << (i-1))*X**5 < p < (1 << i)*X**5
                                   for i, p in enumerate(big[1:], 1)), "dyadic intervals")
    q = R = prod(prev)
    primes = small+big
    P = prod(primes)
    D = big[0]*prod(small)
    words = (D*3*5, big[1]*3*7, big[2]*3*11, big[3]*3*13)
    primary, W = words[0], gcd(words[0], q)
    check(primary % 4 == R % 4 and primary == D*W, "congruence and factorization")
    projections = tuple(gcd(w, P) for w in words)
    space = span(projections)
    check(len(space) == 16 and len(span((R,)+words)) == 32, "ranks four and five")
    union = 1
    for w in words:
        union = xor(union, w)
    replacement = (union,)+words[1:]
    check(span(words) == span(replacement), "change of basis")
    support = q
    fresh = []
    for w in replacement:
        fresh.append(w//gcd(w, support))
        support *= fresh[-1]
    check(fresh == [P, 1, 1, 1] and support == q*P, "three zero-fresh steps")
    masks = span((19, 19*23))
    check(masks == {1, 19, 23, 19*23}, "later primary masks")
    L = min(D//gcd(D, h) for h in masks)

    def weight(d):
        return prod((Fraction(p, 4) for p in primes if d % p == 0), start=Fraction(1))

    values = [weight(xor(c, h))/h for c in space-{1, D} for h in masks]
    Z = min(values)
    check(Z >= Fraction(X**5, 4*prod(small)) and L > X, "block estimates")
    # Upper rational choices for M0 and the diagonal error (13), s=2 and C_in=1.
    N = q
    upper = 2+(2*(8*N+4)+1)*q*(isqrt(R)+1)
    Cnew = 4*N*upper**2
    error = 4*N*upper*(Fraction(q, isqrt(primary))+Fraction(upper*q, L))
    check(error < 1 and L > 4*q and Z > Cnew*D*q, "selected and skipped thresholds")
    check(Z < Cnew*P*q, "the coarser threshold would fail")
    count = 0
    for A, h in product(span(prev), masks):
        h0, d0 = gcd(h, D), gcd(A, W)
        C1 = xor(A, W)
        u2 = Fraction(primary, (h0*d0)**2)
        check(u2 == Fraction(D*C1, h0*h0*A), "slope")
        check(A*C1*primary <= q*q*D and A*h0*L <= q*D, "diagonal factors")
        norm = 2*N*(upper**2+u2)
        check(A*norm <= Cnew*D*q, "selected bound")
        check(A*h*norm <= Cnew*P*q, "propagated bound")
        count += 1
    return {"X": "2^224", "R_and_Q_previous": q, "new_small_primes": small,
            "big_prime_rule": "1+c*2^h with 3^((p-1)/2) = -1 modulo p",
            "certificates_h_c": certs, "block_rank": 4, "including_previous_rank": 5,
            "new_prime_counts_after_replacing_first_word": [len(primes), 0, 0, 0],
            "h_values": sorted(masks), "nonprimary_projection_mask_pairs": len(values),
            "all_A_h_pairs": count, "N": N, "M0_upper": upper, "L": L,
            "Z_floor_bit_length": (Z.numerator//Z.denominator).bit_length(),
            "selected_threshold_bit_length": (Cnew*D*q).bit_length(),
            "coarser_threshold_bit_length": (Cnew*P*q).bit_length(),
            "diagonal_error_upper": str(error)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Exact finite checks of the two-conjugate bound, its old-integrality "
                      "hypothesis, and a rank-four block with two distinct size estimates. "
                      "No verification of asymptotics or representation uniqueness."),
            "local": local(), "packed": packed()}
    path = source.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == encoded, "saved JSON or script hash differs")
    else:
        path.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
