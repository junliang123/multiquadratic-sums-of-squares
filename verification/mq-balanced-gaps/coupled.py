"""Finite exact checks for mq-coupled-descent.md. Python 3.10+.

All field computations use rational radical coefficients over Q. These
examples check identities and implications, not unrestricted descent.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def norm(a):
    return dot(a, a)


def one_layer():
    # X = (Z + sqrt(P) V / h)/2 with integral Z,V of equal parity.
    # Thus X is integral at 2 and has the permitted odd denominators.
    count = schur = poles = 0
    vectors = list(product(range(-3, 4), repeat=2))
    for P, h in [(5, 1), (13, 1), (17, 1), (65, 5), (65, 13)]:
        for z, v in product(vectors, repeat=2):
            if not norm(v) or dot(z, v) or any((x-y) % 2 for x, y in zip(z, v)):
                continue
            a = F(P*norm(v), h*h)
            g = (norm(z)+a)/4
            if g.denominator != 1:
                continue
            check(a == 4*g-norm(z) and a % (2*P//h) == 0, "twice unmasked product")
            check(P//h <= 2*g, "single-column inequality")
            count += 1
            poles += int(any(x % h for x in v))
            if norm(z):
                # The additional column Z is old and perpendicular to V.
                residual = g-F(norm(z)**2, 4*norm(z))
                check(a == 4*residual and P//h <= 2*residual, "Schur bound")
                schur += 1
    check(count and poles and schur, "one-layer coverage")
    for P in (5, 13, 17, 29, 37, 41, 73, 257):
        z, v = (1, 1), (1, -1)
        g = F(norm(z)+P*norm(v), 4)
        check(2*g == P+1 and P*norm(v) == 2*P, "sharp factor of two")
    return {"scalar_cases": count, "columns_with_nonintegral_entry": poles,
            "Schur_checks": schur, "sharp_examples": 8}


def paired_columns():
    P, h, k = 5*13*17, 5, 13
    x, y = (12, 1), (13, 1)
    a, b, c = norm(x), dot(x, y), norm(y)
    det = a*c-b*b
    check(det == 1 and P//h <= 2*a and P//k <= 2*c, "individual tests inconclusive")
    check((P//lcm(h, k))**2 > 16*det, "exclude independent differences")
    check((P//gcd(h, k))**2 > 4*a*c, "exclude dependent pair")
    check(P//h > 2*F(det, c) and P//k > 2*F(det, a), "exclude singleton")
    positive = {"P": P, "Gram": [[a, b], [b, c]], "determinant": det}

    # Two nonzero differences can coincide even when rank two is
    # impossible. X_j = (Z_j + sqrt(17) V_j)/2.
    z = [(1, 1, 0), (1, 1, 2)]
    v = [(1, -1, 0)]*2
    old = [(3, 0), (3, 1)]
    for i, j in product(range(2), repeat=2):
        check(dot(z[i], v[j]) == 0, "rank one forces orthogonality")
        check(dot(z[i], z[j])+17*dot(v[i], v[j]) == 4*dot(old[i], old[j]),
              "rank-one counterexample Gram")
    det = norm(old[0])*norm(old[1])-dot(*old)**2
    check(17**2 > 16*det and 17**2 <= 4*norm(old[0])*norm(old[1]), "only full rank excluded")

    # A genuine rank-one pair with different masks 5 and 13.
    P = 65
    z, v = (11, -3), (3, 11)
    check(dot(z, v) == 0 and all((a-b) % 2 == 0 for a, b in zip(z, v)), "local type")
    A = [[F(P*norm(v), i*j) for i in (5, 13)] for j in (5, 13)]
    check(A[0][1]**2 == A[0][0]*A[1][1] and A[0][1] == 2*P, "mixed valuation gain")
    check(all((norm(z)+a) % 4 == 0 for row in A for a in row), "integral Gram")
    return {"joint_exclusion": positive, "rank_one_possible_P": 17,
            "mixed_masks_P": P, "mixed_cross_term": int(A[0][1])}


def projections(rows, P, Q, h, k, overlap):
    # Each row gives 4x in the basis 1, R, T, RT, where
    # R=sqrt(P)/h and T=sqrt(overlap*Q)/k. The optional overlap
    # divides P, which tests reuse of a prime of the first layer.
    r, t = F(P, h*h), F(overlap*Q, k*k)
    cols = list(zip(*rows))
    for a, b, c, d in rows:
        check((b-d) % 2 == (c-d) % 2 == 0 and (a-b-c+d) % 4 == 0,
              "2-integral tensor basis")
    a, b, c, d = cols
    check(dot(a, b)+t*dot(c, d) == dot(a, c)+r*dot(b, d) == dot(a, d)+dot(b, c) == 0,
          "the square norm lies in Q")
    norms = [n*norm(col) for n, col in zip((F(1), r, t, r*t), cols)]
    g = sum(norms)/16
    if g.denominator != 1 or not norms[2]+norms[3]:
        return None
    check(all(x.numerator % 2 == 0 and x.denominator % 2 for x in norms),
          "two divides all projected norms locally")
    p, q = P//h, Q//k
    B = (16*g-norms[0])/2
    U = h*norms[1]/(2*p)
    V = h*(norms[2]+norms[3])/(2*q)
    check(all(x.denominator == 1 for x in (B, U, V)), "integral triple")
    check(h*B == p*U+q*V and 0 < B <= 8*g and U >= 0 and V > 0, "coupled identity")
    return [int(g), int(B), int(U), int(V)]


def two_layers():
    # This example is not a full Galois orbit. Its four projected
    # squared norms are divisible by 2 but not by 4.
    rows = [(-4, -2, 2, 0), (-3, -1, 1, -1), (-5, -3, 1, -1), (2, 0, -2, 0)]
    example = projections(rows, 5, 13, 1, 1, 1)
    check(example and example[1] % 2 == 1, "two-adic sharpness for the projection")
    check(all(norm(col) % 4 == 2 for col in zip(*rows)), "all four 2-adic valuations")
    tested = reuse = masked = 0
    for P, Q, h, k, overlap in [(5, 13, 1, 1, 1), (5, 29, 5, 1, 1),
                               (29, 5, 1, 5, 1), (5, 13, 1, 1, 5)]:
        for a, b, c, d in product(range(-1, 2), repeat=4):
            rows = [(4*a+2*b+2*c+d, s*(2*b+d), u*(2*c+d), s*u*d)
                    for s, u in product((-1, 1), repeat=2)]
            if projections(rows, P, Q, h, k, overlap):
                tested += 1
                reuse += int(overlap > 1)
                masked += int(h*k > 1)
    check(reuse and masked, "two-layer coverage")
    return {"orbit_examples": tested, "reused_prime": reuse,
            "masked_examples": masked, "nonorbit_g_B_U_V": example}


def complementary():
    def triples(h, p, q):
        return [(b, u, (h*b-p*u)//q) for b in range(1, 9) for u in range(h*b//p+1)
                if h*b > p*u and (h*b-p*u) % q == 0]

    # Enumerate the arithmetic necessary conditions only. A solution
    # of the linear equation alone need not come from a column.
    tested = 0
    for h, k, R, q in product((1, 3, 5, 7, 11, 13), (1, 3, 5, 7, 11, 13),
                              (1, 17), (3, 5, 7, 11, 13, 19)):
        if gcd(h, k) > 1 or gcd(h*k*R, q) > 1:
            continue
        left, right = triples(h, R*k, q), triples(k, R*h, q)
        for (b, u, _), (d, v, _) in product(left, right):
            delta = b*d-R*R*u*v
            check(delta % q == 0 and q <= delta <= b*d <= 64, "positive multiple")
            tested += 1
    check(tested, "nonvacuous complementary tests")
    h, k, q = 37, 61, 73
    check(2*h >= q and 2*k >= q and q > 64, "single versus coupled threshold")
    left, right = triples(h, k, q), triples(k, h, q)
    check(not left and right, "one excluded mask")
    return {"pairs_of_necessary_triples": tested, "example_P": h*k, "example_Q": q,
            "necessary_triples_h37": left, "necessary_triples_h61": right}


def main():
    path = Path(__file__)
    result = {
        "status": "PASS",
        "script_sha256": sha256(path.read_bytes()).hexdigest(),
        "scope": "Finite radical identities and necessary congruences over Q only.",
        "one_layer": one_layer(),
        "paired_columns": paired_columns(),
        "two_layers": two_layers(),
        "complementary": complementary(),
    }
    path.with_suffix(".json").write_bytes((json.dumps(result, indent=2)+"\n").encode("utf-8"))
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
