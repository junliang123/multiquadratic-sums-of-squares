"""Relative sign projections and Gram equations. Python 3.10+."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path


def check(flag, message):
    if not flag:
        raise ValueError(message)


# Pairs stand for x+y sqrt(A). All denominators are kept separately.
ZERO = (0, 0)


def add(*terms):
    return sum(x for x, y in terms), sum(y for x, y in terms)


def scale(c, p):
    return c*p[0], c*p[1]


def mul(A, p, q):
    x, y = p
    u, v = q
    return x*u+A*y*v, x*v+y*u


def root(A, p):
    return A*p[1], p[0]


def sigma(sign, p):
    return p[0], sign*p[1]


def chi(g, i):
    return 1-2*((g & i).bit_count() % 2)


def odd_floor(w):
    m = isqrt(w)
    return m if m % 2 else m-1


def bilinear(G, r, s):
    return add(scale(r[0]*s[0], G[0]), scale(r[0]*s[1]+r[1]*s[0], G[1]),
               scale(r[1]*s[1], G[2]))


def row_square(A, divs, raw):
    # Numerator in the basis sqrt(divs[i]). The summation is over ordered pairs.
    coeff = [ZERO]*len(divs)
    for i, d in enumerate(divs):
        for j, e in enumerate(divs):
            term = scale(gcd(d, e), mul(A, raw[i], raw[j]))
            coeff[i ^ j] = add(coeff[i ^ j], term)
    return coeff


def orbit(A, primes, eta):
    t = len(primes)
    D = 1 << t
    full = D-1
    B = prod(primes)
    check(gcd(A, B) == 1 and A % 4 == 1 and isqrt(A)**2 != A, "relative prefactor")
    w = A*B
    m = odd_floor(w)
    denom = A*D
    square_denom = denom**2
    divs = [prod(p for j, p in enumerate(primes) if i >> j & 1) for i in range(D)]
    complements = [(i, full ^ i) for i in range(1, full)
                   if divs[i] < divs[full ^ i]]
    check(len(complements) == D//2-1, "relative dimension")
    N = prod((p+1)//2 for p in primes)
    extra = w+1-(1+A)*N if eta else 0
    check(extra >= 0, "extra unit rows")
    # U + theta W, and c sqrt(d) + f sqrt(Ae), with denominator A*D.
    uu = uv = vv = ZERO
    mixed = [[ZERO, ZERO, ZERO] for _ in complements]
    bases = []
    for pos in range(len(complements)):
        i, j = pos+1, pos-2
        r, s = (1+i*j, i), (j, 1)
        check(r[0]*s[1]-r[1]*s[0] == 1, "unimodular")
        bases.append((r, s))
    total = [ZERO]*D
    checks = 0
    cosets = {e: [h for h in range(D) if chi(h, full) == e] for e in (-1, 1)}
    for g in range(D):
        # The g-th row is (1+eta chi_B(g) sqrt(A)) g(y).
        raw = [scale(chi(g, i), (1, eta*chi(g, full))) for i in range(D)]
        coeff = row_square(A, divs, raw)
        total = [add(x, y) for x, y in zip(total, coeff)]
        u = add(scale(A, raw[0]), scale(-m, root(A, raw[full])))
        v = scale(2, root(A, raw[full]))
        uu, uv, vv = add(uu, mul(A, u, u)), add(uv, mul(A, u, v)), add(vv, mul(A, v, v))
        main = add(scale(2, u), scale(m, v))
        constant = add(mul(A, main, main), scale(w, mul(A, v, v)))
        radical = scale(2, mul(A, main, v))
        for k, (i, j) in enumerate(complements):
            a, b = divs[i], A*divs[j]
            check(a < b and a*b == w, "relative complementary factors")
            c, f = scale(A, raw[i]), root(A, raw[j])
            constant = add(constant, scale(4*a, mul(A, c, c)), scale(4*b, mul(A, f, f)))
            radical = add(radical, scale(8, mul(A, c, f)))
            if eta == 0:
                check(mul(A, f, f) == (A, 0), "single square denominator 4^t A")
            r, s = bases[k]
            x = add(scale(s[1], c), scale(-r[1], f))
            y = add(scale(-s[0], c), scale(r[0], f))
            for entry, (l, h) in enumerate(((x, x), (x, y), (y, y))):
                z = mul(A, l, h)
                check(z[0] % A == z[1] % A == 0, "relative Gram denominator")
                mixed[k][entry] = add(mixed[k][entry], z)
        # A conjugate may change sqrt(A). To give sqrt(w) the desired sign,
        # choose the coset with chi_B = sign(A) * sign(w).
        for old in (-1, 1):
            for sign in (-1, 1):
                group = cosets[old*sign]
                av = [scale(sum(chi(h, i) for h in group), sigma(old, z))
                      for i, z in enumerate(coeff)]
                check(all(z == ZERO for z in av[1:full]), "vanishing characters")
                check(scale(4*A*A, av[0]) == scale(len(group), sigma(old, constant)),
                      "projected constant")
                check(scale(4*A*A, av[full]) ==
                      scale(len(group)*sign, root(A, sigma(old, radical))),
                      "projected sqrt(B) and sign(A)")
                checks += 1
    total[0] = add(total[0], (extra*D*D, 0))
    target = w+1 if eta else N
    check(total[0] == (D*D*target, 0) and total[full] == (0, 2*eta*D*D)
          and all(y == ZERO for y in total[1:full]), "full orbit identity")
    uu = add(uu, (extra*square_denom, 0))
    # X_0=2K+eta-m, Z=2 if eta=+1 or -1. Otherwise N unit rows and Z=0.
    s2, sz, z2 = ((eta-m)**2, 2*(eta-m), 4) if eta else (N, 0, 0)
    alpha = add((square_denom*z2, 0), scale(-1, vv))
    beta = add((square_denom*sz, 0), scale(-1, uv))
    gamma = add((square_denom*s2, 0), scale(-1, uu))
    cross = diagonal = ZERO
    for (i, j), (r, s), G in zip(complements, bases, mixed):
        a, b = divs[i], A*divs[j]
        rr, rs, ss = bilinear(G, r, r), bilinear(G, r, s), bilinear(G, s, s)
        check(rs == (2*eta*D*A*A, 0), "mixed sign")
        check(rr == (D*A*A*(1+A*eta*eta), 0) and ss == (D*A*(1+A*eta*eta), 0),
              "diagonal rescaling")
        cross = add(cross, rs)
        diagonal = add(diagonal, scale(a, rr), scale(b, ss))
    for z in (alpha, beta, gamma, uu, uv, vv):
        check(z[0] % A == z[1] % A == 0, "common denominator")
    check(add(scale(m, alpha), scale(2, beta)) == scale(4, cross), "first equation")
    check(add(scale(4, gamma), scale(4*m, beta), scale(w+m*m, alpha))
          == scale(4, diagonal), "second equation")
    for K in (0, 1, 8, 31):
        x2 = (2*K+eta-m)**2 if eta else N
        lhs = add(gamma, scale(2*K, beta), scale(K*K, alpha))
        rhs = add((square_denom*x2, 0), scale(-1, uu), scale(-2*K, uv), scale(-K*K, vv))
        check(lhs == rhs, "translation equation")
    return dict(A=A, t=t, eta=eta, B=B, complementary_pairs=len(complements),
                added_ones=extra, relative_denominator=A*D**2, coset_checks=checks)


def denominator_example(A, B):
    # A copies of (sqrt(A)+sqrt(B))/2 with n=A.
    m = odd_floor(A*B)
    K = (m-A)//2
    check(A > 1 and A % 4 == B % 4 == 1 and gcd(A, B) == 1, "integral example")
    check(K >= 0 and m-2*K == A, "chosen translate")
    # Expanded in basis 1,sqrt(AB), coefficients of 4 times the sum.
    left = (A*(A+B), 2*A)
    right = ((m-2*K)**2+A*B, 2*(m-2*K))
    check(left == right, "matching coefficients")
    scaled = (A-(m-2*K), 1)  # sqrt(A) times one row of (V,W).
    gram = [[u*v for v in scaled] for u in scaled]
    W2 = Fraction(scaled[1]**2, A)
    check(gram == [[0, 0], [0, 1]] and W2.denominator > 1, "partial recovery only")
    return dict(A=A, B=B, K=K, copied_rows=A, four_times_square_sum=left,
                W_entry_square=str(W2), gram=gram)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    primes = [5, 13, 17, 29, 37]
    cases = [orbit(A, primes[:t], eta) for A in (21, 33, 41, 77)
             for t in range(1, 6) for eta in (-1, 0, 1)]
    examples = [denominator_example(21, B) for B in (29, 65, 1105)]
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Relative projections, signs, equations and denominator examples. "
                        "No finite sample tests the asymptotic probability.",
                  orbit_primes=primes, orbit_count=len(cases),
                  coset_checks=sum(row["coset_checks"] for row in cases),
                  mixed_pairs=sum(row["complementary_pairs"] for row in cases),
                  nonintegral_W=examples, orbits=cases)
    out = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    path = script.with_suffix(".json")
    if args.check:
        check(path.read_bytes() == out, "JSON bytes differ")
    else:
        path.write_bytes(out)
    print("PASS", len(cases), result["coset_checks"], result["mixed_pairs"])


if __name__ == "__main__":
    main()
