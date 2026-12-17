"""Finite exact tests for Sections 2 and 3 of mq-universal-log.md.

Python 3.10+, standard library. We test a finite pool of triples satisfying
the mod-2 premise, not the existence or uniqueness of representations in K.
Vertices are applied linearly only after reduction in the integer basis.
"""

from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


PRIMES = (3, 5, 7, 13)
STAR = tuple(p if p % 4 == 1 else -p for p in PRIMES)
CORRECTION = tuple((a - 1) // 4 for a in STAR)
M = 1 << len(PRIMES)
N = 4 * M
# Coordinate 4*s+j is zeta^j times the product of w_q for the bits of s.
# The same layout also represents coefficients in the xi_q basis.


def monomial(mask, exponent=0):
    return tuple(int(i == 4 * mask + exponent) for i in range(N))


ONE = monomial(0)


def add(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b, strict=True))


def shift_zeta(coefficients, power):
    # zeta^4 = -1, including negative exponents.
    out = [0] * 4
    for j, c in enumerate(coefficients):
        q, r = divmod(j + power, 4)
        out[r] += c if q % 2 == 0 else -c
    return tuple(out)


def flip(a, j):
    # w_j -> 1 - w_j
    out = list(a)
    for s in range(M):
        if not s >> j & 1:
            for i in range(4 * s, 4 * s + 4):
                k = i + (4 << j)
                out[i] += a[k]
                out[k] = -a[k]
    return tuple(out)


def conjugate(a):
    out = []
    for i in range(0, N, 4):
        c0, c1, c2, c3 = a[i:i+4]
        out.extend((c0, -c3, -c2, -c1))
    for j, star in enumerate(STAR):
        if star < 0:
            out = flip(out, j)
    return tuple(out)


def multiply(a, b):
    # Independent integral reduction, using w_q^2=w_q+(q*-1)/4.
    out = [0] * N
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if not y:
                continue
            power = i % 4 + j % 4
            terms = {i // 4 ^ j // 4: x * y * (-1 if power >= 4 else 1)}
            shared = i // 4 & j // 4
            for k, c in enumerate(CORRECTION):
                if shared >> k & 1:
                    terms = {s | bit: v * factor for s, v in terms.items()
                             for bit, factor in ((0, c), (1 << k, 1))}
            for s, value in terms.items():
                out[4 * s + power % 4] += value
    return tuple(out)


def radical_coefficients(a):
    # Return M times the coefficients of sqrt(f), sqrt(2f) for all odd f.
    # Each pass replaces A+B*w by (2A+B+B*xi)/2.
    out = list(a)
    for j in range(len(PRIMES)):
        for s in range(M):
            if not s >> j & 1:
                for i in range(4 * s, 4 * s + 4):
                    out[i] = 2 * out[i] + out[i + (4 << j)]
    pairs = []
    for s in range(M):
        nu = sum(1 for j, x in enumerate(STAR) if x < 0 and s >> j & 1)
        c0, c1, c2, c3 = shift_zeta(out[4*s:4*s+4], 2 * nu)
        check(c2 == 0 and c3 == -c1, "real, sqrt(2)=zeta-zeta^3")
        pairs.append((c0, c1))
    k = max((s.bit_count() for s, pair in enumerate(pairs) if any(pair)), default=0)
    check(all((v << k) % M == 0 for pair in pairs for v in pair), "dyadic denominator")
    return pairs


def vertex(a, negative):
    # A w monomial survives precisely when all its bits have eta=+1.
    return tuple(sum(a[4*s+j] for s in range(M) if not s & negative) for j in range(4))


def mod_two(a):
    return sum((x % 2) << j for j, x in enumerate(a))


def mod_one_plus_i(a):
    # Two Gaussian summands per monomial, even and odd powers of zeta.
    return sum(((a[4*s+j] + a[4*s+j+2]) % 2) << (2*s+j)
               for s in range(M) for j in range(2))


def test_basis():
    # Trace of multiplication on the power basis, with the four embeddings
    # sending zeta to powers 1,3,5,7.
    gram = [[sum(shift_zeta((1, 0, 0, 0), e * (i+j))[0] for e in (1, 3, 5, 7))
             for j in range(4)] for i in range(4)]
    det = sum((-1)**sum(a > b for j, a in enumerate(p) for b in p[j+1:]) *
              prod(gram[j][p[j]] for j in range(4)) for p in permutations(range(4)))
    check(det == 256, "power basis discriminant")
    sqrt_two = add(monomial(0, 1), monomial(0, 3), -1)
    check(multiply(sqrt_two, sqrt_two) == add(ONE, ONE), "sqrt(2) square")
    check(multiply(add(ONE, monomial(0, 2), -1), monomial(0, 1)) == sqrt_two,
          "(1-i) zeta")
    for j, star in enumerate(STAR):
        w = monomial(1 << j)
        xi = add(add(w, w), ONE, -1)
        check(multiply(xi, xi) == tuple(star * x for x in ONE), "signed radicals")
        check(flip(xi, j) == tuple(-x for x in xi), "flip xi")
    w5 = monomial(1 << PRIMES.index(5))
    x = vertex(w5, M-1)
    y = vertex(multiply(w5, w5), M-1)
    check(x == (0, 0, 0, 0) and y == (1, 0, 0, 0), "nonmultiplicative vertex")
    return {"zeta_trace_gram": gram, "zeta_discriminant": det,
            "xi_squares": STAR, "basis_size": N,
            "all_negative_vertex": {"w5": x[0], "w5_squared_after_reduction": y[0]}}


def row_data(z, flip_index):
    check(conjugate(z) == z, "real Z")
    coeff = radical_coefficients(z)
    check(all(not any(pair) or s >> flip_index & 1 for s, pair in enumerate(coeff)),
          "only p-supported terms survive")
    odd = sum(x * x for x, _ in coeff)
    even = sum(y * y for _, y in coeff)
    values, odd_total, even_total = [], 0, 0
    for negative in range(M):
        # Evaluate the already reduced w basis; independently reconstruct
        # the Gaussian components from the two lists of radical coefficients.
        a, b, c, e = vertex(z, negative)
        predicted = [0, 0, 0, 0]
        for s, (x, y) in enumerate(coeff):
            nu = sum(1 for j, star in enumerate(STAR) if star < 0 and s >> j & 1)
            signed = shift_zeta((x, y, 0, -y), -2 * nu)
            phase = (-1)**((negative & s).bit_count())
            for j, r in enumerate(signed):
                predicted[j] += phase * r
        check(predicted == [M * r for r in (a, b, c, e)], "vertex coordinates")
        values.append((a, c, b, e))  # A=a+ic, second Gaussian component b+ie
        odd_total += a*a + c*c
        even_total += b*b + e*e
    check(odd_total * M == odd and even_total * M == 2 * even, "two Parseval identities")
    return {"z": z, "square": mod_two(multiply(z, z)), "residue": mod_one_plus_i(z),
            "odd": odd, "even": even, "fractional_odd": any(x % M for x, _ in coeff),
            "values": values}


def test_rows(p):
    j = PRIMES.index(p)
    pool = {tuple(0 for _ in range(N))}
    for s, k in product(range(M), range(4)):
        u = monomial(s, k)
        y = add(u, conjugate(u))
        check(conjugate(y) == y, "real trace")
        pool.add(add(y, flip(y, j), -1))
    # A mixed trace with both even and fractional odd radical coefficients.
    u = add(monomial(M-1), monomial(M-1, 1))
    y = add(u, conjugate(u))
    pool.add(add(y, flip(y, j), -1))
    # An explicit unit-cost odd spectrum. For p=3 use (sqrt(3)+sqrt(7))/2,
    # equal to -i*(w3+w7-1), and for p=5 use w5.
    if p == 3:
        a = add(add(monomial(1), monomial(4)), ONE, -1)
        y = multiply(tuple(-x for x in monomial(0, 2)), a)
    else:
        y = monomial(1 << j)
    unit = add(y, flip(y, j), -1)
    check(multiply(unit, unit) == tuple(p * x for x in ONE), "unit-cost odd example")
    pool.add(unit)
    rows = [row_data(z, j) for z in sorted(pool)]
    check(any(row["even"] and row["fractional_odd"] for row in rows), "mixed row")
    one_plus_i = add(ONE, monomial(0, 2))
    one_minus_i = add(ONE, monomial(0, 2), -1)
    one_mod_2 = mod_two(ONE)
    one_mod_pi = mod_one_plus_i(ONE)
    total = valid = equality = mixed = fractional = mixed_fractional = 0
    for a, b, c in combinations_with_replacement(rows, 3):
        total += 1
        # In characteristic 2, the square of the sum is the sum of squares.
        premise = a["square"] ^ b["square"] ^ c["square"] == one_mod_2
        conclusion = a["residue"] ^ b["residue"] ^ c["residue"] == one_mod_pi
        check(premise == conclusion, "square mod 2 and divisibility by 1+i")
        if not premise:
            continue
        valid += 1
        triple = (a, b, c)
        delta = add(add(add(a["z"], b["z"]), c["z"]), ONE, -1)
        twice_quotient = multiply(delta, one_minus_i)
        check(all(x % 2 == 0 for x in twice_quotient), "integral quotient")
        check(multiply(tuple(x // 2 for x in twice_quotient), one_plus_i) == delta,
              "quotient reconstruction")
        for point in range(M):
            first = second = mass = 0
            for row in triple:
                u, v, s, t = row["values"][point]
                first += u + v
                second += s + t
                mass += u*u + v*v
            check(first % 2 == 1 and second % 2 == 0, "vertex mod 1+i")
            check(mass >= 1, "odd vertex mass")
        energy = sum(row["odd"] for row in triple)
        check(energy >= M*M, "odd spectrum lower bound")
        equality += int(energy == M*M)
        has_even = any(row["even"] for row in triple)
        has_fraction = any(row["fractional_odd"] for row in triple)
        mixed += int(has_even)
        fractional += int(has_fraction)
        mixed_fractional += int(has_even and has_fraction)
    check(0 < valid < total and equality > 0 and mixed_fractional > 0, "coverage")
    return {"p": p, "distinct_differences": len(rows), "triples_tested": total,
            "triples_satisfying_premise": valid, "vertex_tests_on_valid_triples": M * valid,
            "odd_energy_one": equality, "nonzero_even_spectrum": mixed,
            "fractional_odd_spectrum": fractional, "both_features": mixed_fractional}


def test_signs(p):
    # H=Q(sqrt(15),sqrt(21)), with overlapping old supports, and d=3*p.
    check(all(p % a for a in range(2, isqrt(p)+1)), "new prime")
    basis = (1, 15, 21, 35)
    d = 3 * p
    check(min(a*d // gcd(a, d)**2 for a in basis) == d, "lightest in the coset")
    rho = (1, 1, 1, -1)
    chars = [[(-1)**((s & g).bit_count()) for s in range(4)] for g in range(4)]
    check(all(sum(rho[g] != rho[g ^ bit] for g in range(4)) == 2 for bit in (1, 2)),
          "two changed signs")
    coeff = []
    for s, a in enumerate(basis):
        transform = sum(rho[g] * chars[g][s] for g in range(4))
        check(abs(transform) == 2, "all four coordinates")
        parity = int(s == (0 if d % 4 == 1 else 1))
        # Round sqrt(d)/(2 sqrt(a)) to a nonzero integer of the required parity.
        n = isqrt(d // (4*a))
        k = n + int(n % 2 != parity)
        k = k or 2
        check(4*a*max(k-2, 0)**2 <= d <= 4*a*(k+2)**2, "rounding error")
        coeff.append(k if transform > 0 else -k)
    scale = 10**8
    # Each scaled square root is bracketed by floor and floor+1.
    roots = [isqrt(a * scale**2) for a in basis]
    target = isqrt(d * scale**2)
    errors = []
    for g, row in enumerate(chars):
        approx = sum(x*y*z for x, y, z in zip(coeff, roots, row, strict=True))
        err = abs(approx - rho[g]*target) + sum(map(abs, coeff)) + 1
        check(err <= 2 * sum(roots) and err < target, "four branch errors")
        errors.append(err)
    return {"d": d, "H_square_classes": basis, "h_coefficients": coeff,
            "small_branch_signs": [-v for v in rho],
            "error_scale": scale, "upper_bounds_on_scaled_abs_h_minus_rho_sqrt_d": errors}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite exact checks on integral traces, a unit-cost example, and "
                      "unordered triples with repetition. No enumeration in an infinite field."),
            "primes": PRIMES, "basis": test_basis(), "vertices_per_row": M,
            "tests": [test_rows(p) for p in (3, 5)],
            "four_embeddings": [test_signs(p) for p in (10007, 10009)]}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
