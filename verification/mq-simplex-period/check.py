"""Exact finite checks for the near-equal simplex period theorem."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % p for p in range(3, isqrt(n) + 1, 2))


def prime_labels(start, residues):
    """Use the first suitable prime past the last label, in column order."""
    primes = []
    lower = start
    for residue in residues:
        p = lower + (residue - lower) % 4
        while not is_prime(p):
            p += 4
        primes.append(p)
        lower = p + 1
    return primes


def simplex_data(h, primes):
    m = 1 << h
    require(len(set(primes)) == len(primes) == m - 1, "distinct labels")
    supports = [sum(1 << (v-1) for v in range(1, m) if (v & a).bit_count() % 2)
                for a in range(m)]
    require(len(set(supports)) == m and all(x.bit_count() == m//2 for x in supports[1:]),
            "dimension and constant weight of simplex code")
    radicands = [prod(p for j, p in enumerate(primes) if word & (1 << j)) for word in supports]
    return supports, radicands


def walsh(values):
    data = list(values)
    stride = 1
    while stride < len(data):
        for start in range(0, len(data), 2*stride):
            for k in range(start, start+stride):
                x, y = data[k], data[k+stride]
                data[k], data[k+stride] = x+y, x-y
        stride *= 2
    return data


def gram_determinant(matrix):
    """Bareiss elimination; positive definiteness guarantees nonzero pivots."""
    rows = [row[:] for row in matrix]
    previous = 1
    for k in range(len(rows)-1):
        pivot = rows[k][k]
        require(pivot > 0, "positive principal minor")
        for i in range(k+1, len(rows)):
            for j in range(k+1, len(rows)):
                t = rows[i][j] * pivot - rows[i][k] * rows[k][j]
                require(t % previous == 0, "exact elimination")
                rows[i][j] = t // previous
        previous = pivot
    return rows[-1][-1]


def dyadic_fixture(h, residues):
    m = 1 << h
    primes = prime_labels(3, residues)
    supports, d = simplex_data(h, primes)
    bad = sum(1 << j for j, p in enumerate(primes) if p % 4 == 3)
    phase_counts = Counter((word & bad).bit_count() for word in supports)
    require(all(count % 4 == 0 for count in phase_counts), "real positive trace phases")
    # Ambient trace kills precisely the monomials outside the simplex code.
    basis = [supports[1 << i] for i in range(h)]
    indicator = [int(all((x & row).bit_count() % 2 == 0 for row in basis))
                 for x in range(1 << (m-1))]
    relative_degree = sum(indicator)
    require(relative_degree * m == len(indicator), "relative degree")
    subset_trace = walsh(indicator)
    word_set = set(supports)
    require(all(y == (relative_degree if x in word_set else 0)
                for x, y in enumerate(subset_trace)), "all monomial traces")
    trace_weights = walsh(d)
    require(all(value % m == 0 for value in trace_weights), "integral Gram entries")
    gram = [[trace_weights[i ^ j] // m for j in range(m)] for i in range(m)]
    det = gram_determinant(gram)
    require(det == prod(d) and det % 2 == 1, "relative trace Gram determinant")
    for inertia in range(1, m):
        active = [a for a in range(m) if (a & inertia).bit_count() % 2]
        cosets = Counter(tuple(sign * (-1)**((a & g).bit_count() % 2) for a in active)
                         for sign in (-1, 1) for g in range(m))
        require(len(cosets) == m and set(cosets.values()) == {2},
                "signed periods modulo every fixed hyperplane")
    congruence = all(x % (2*m) == 1 for x in d) and all(gcd(x,y) % m == 1 for x in d for y in d)
    require(not congruence, "signed trace condition works beyond the congruence condition")
    return {"h": h, "primes": primes, "three_mod_four_label_count": bad.bit_count(),
            "phase_exponent_counts": dict(sorted(phase_counts.items())),
            "ambient_monomials": len(indicator), "relative_degree": relative_degree,
            "surviving_monomials": len(word_set), "gram_first_row": gram[0],
            "gram_determinant": str(det), "dyadic_congruences_1": congruence,
            "fixed_field_cosets_of_signed_periods_in_each_nonzero_direction": m}


def sqrt_upper(value, scale=10**6):
    numerator = value.numerator * scale**2
    denominator = value.denominator
    r = isqrt(numerator // denominator)
    return Fraction(r + int(r*r*denominator != numerator), scale)


def recursive_fixture(h, start, L, previous_trace):
    m = 1 << h
    primes = prime_labels(start, [1]*(m-1))
    _, d = simplex_data(h, primes)
    D, maximum = min(d[1:]), max(d)
    current_trace = previous_trace + Fraction(sum(d), m*m)
    require(min(primes) > 4*L**2, "inertia fixes all slope coordinates")
    require(m > 16*L**2 and m > 8*L**2+1, "majority and spare embedding")
    require(current_trace <= Fraction(4*D, m), "total trace gives the mismatch bound")
    eta_upper = sqrt_upper(Fraction(maximum, D)) - 1
    old_upper = sqrt_upper(previous_trace / D)
    error = 2*L*(old_upper + Fraction(1, m) + eta_upper) + 16*L**2*eta_upper
    require(error < 1, "all exceptional coefficients away from zero vanish")
    ratio_lower = Fraction(D*m*m, 4*sum(d))
    require(ratio_lower > 31, "quadratic trace / minimum moved trace exceeds 31")
    record = {"h": h, "L": L, "prime_column_order": "ascending nonzero binary masks",
              "primes": primes, "minimum_radicand": str(D), "maximum_radicand": str(maximum),
              "previous_trace": str(previous_trace), "current_trace": str(current_trace),
              "eta_upper": str(eta_upper), "sqrt_previous_trace_over_D_upper": str(old_upper),
              "off_target_coefficient_norm_upper": str(error),
              "quadratic_to_minimal_trace_ratio_proven_greater_than": 31}
    return record, current_trace


def main():
    script = Path(__file__).resolve()
    dyadic = [dyadic_fixture(3, [3]*7),
              dyadic_fixture(4, [3 if v % 2 else 1 for v in range(1, 16)])]
    blocks = []
    used = set()
    previous = Fraction(0)
    for start in (10**8, 10**9, 10**10):
        block, previous = recursive_fixture(7, start, 2, previous)
        require(used.isdisjoint(block["primes"]), "successive block supports are disjoint")
        used.update(block["primes"])
        blocks.append(block)
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "signed_period_checks": dyadic, "recursive_blocks": blocks,
              "finite_field": "compositum of the three simplex fields and Q(sqrt(2),sqrt(3),sqrt(7))",
              "exact_square_lengths_by_the_proved_peeling_lemma": list(range(1, len(blocks)+1))}
    script.with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS: two auxiliary traces and Gram determinants, three rank-seven blocks with L=2")


if __name__ == "__main__":
    main()
