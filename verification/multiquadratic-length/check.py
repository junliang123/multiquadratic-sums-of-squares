"""Exact radical arithmetic for the illustrative witnesses and relative basis."""

import hashlib
import json
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path


def combine(left, right, sign=1):
    result = left.copy()
    for d, coefficient in right.items():
        result[d] = result.get(d, 0) + sign * coefficient
    return {d: c for d, c in result.items() if c}


def product(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            common = gcd(a, b)
            radicand = (a // common) * (b // common)
            result[radicand] = result.get(radicand, 0) + common * x * y
    return {d: c for d, c in result.items() if c}


def half_sum(a, b, sign=1):
    return {a: Fraction(1, 2), b: Fraction(sign, 2)}


def is_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def main():
    unit = half_sum(17, 13)
    assert product(unit, half_sum(17, 13, -1)) == {1: 1}
    primes = [29, 89, 269, 821, 2473, 7433, 22349, 67021]
    weight = 0
    small_sum, lifted_sum, traces = {}, {}, []
    for p in primes:
        assert is_prime(p) and p % 4 == 1 and p > 2 * (5 + weight)
        term = half_sum(5, p)
        lifted = product(unit, term)
        assert set(lifted) == {r * s for r in (13, 17) for s in (5, p)}
        small_sum = combine(small_sum, product(term, term))
        lifted_sum = combine(lifted_sum, product(lifted, lifted))
        assert lifted_sum == product(product(unit, unit), small_sum)
        weight += 5 + p
        assert 4 * small_sum[1] == weight and 2 * weight < 3 * p
        traces.append(weight)

    counts = {}
    for anchor in (3, 5):
        tested = 0
        for p in range(anchor + 4, 1000, 4):
            if not is_prime(p):
                continue
            theta = half_sum(anchor, p)
            conjugate = half_sum(anchor, p, -1)
            square = product(theta, theta)
            cross = product({anchor: 1}, theta)
            assert combine(combine(square, cross, -1), {1: (anchor - p) // 4}) == {}
            gap = combine(theta, conjugate, -1)
            assert product(gap, gap) == {1: p}
            tested += 1
        counts[str(anchor)] = tested

    script = Path(__file__)
    report = {
        "status": "PASS",
        "script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
        "explicit_primes": primes,
        "four_times_normalized_traces": traces,
        "relative_equation_and_discriminant_cases_by_anchor": counts,
        "scope": "Exact witness identities, integral-basis polynomial and discriminant identities on finite examples. Length minimality in the full infinite ring uses the proofs.",
    }
    script.with_name("results.json").write_bytes((json.dumps(report, indent=2) + "\n").encode())
    print(f"{len(primes)} witness prefixes and {sum(counts.values())} relative equations verified")


if __name__ == "__main__":
    main()
