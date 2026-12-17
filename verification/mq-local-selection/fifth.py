"""Finite unit tests for the fifth-power argument. Standard library only."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json


def require(test):
    if not test:
        raise ArithmeticError("Failed a finite inequality")


def partitions(n, limit, places):
    if not n:
        yield ()
    elif places:
        for w in range(min(n, limit), 0, -1):
            if places*w >= n:
                for tail in partitions(n-w, w, places-1):
                    yield (w,) + tail


def half(mask, mass):
    """Take the nearest prefix by exact weight, with no logarithm rounding."""
    bits = mask
    prefix = best = 0
    while bits:
        prefix |= bits & -bits
        bits &= bits-1
        if abs(2*mass[prefix]-mass[mask]) < abs(2*mass[best]-mass[mask]):
            best = prefix
    return best


def masks():
    counts = {"partitions": 0, "single_projection_cases": 0,
              "two_projection_cases": 0, "heavy_empty_masks": 0}
    extrema = [Fraction(), Fraction()]
    for n in range(1, 19):
        for weights in partitions(n, n, 9):
            counts["partitions"] += 1
            size = 1 << len(weights)
            mass = [0]*size
            for k in range(1, size):
                mass[k] = mass[k & (k-1)] + weights[(k & -k).bit_length()-1]
            marked = 6*weights[0] >= n
            allowed = [k for k in range(size)
                       if (not (k & 1) if marked else 2*mass[k] <= n)]
            # A marked ordinary block has no contribution to a_*.
            # Here we check the entire possible union, outside the marked bit.
            if marked:
                require(6*mass[size-2] <= 5*n)
                counts["heavy_empty_masks"] += 1
                extrema[1] = max(extrema[1], Fraction(mass[size-2], n))
            for b in allowed:
                c = half(b, mass)
                worst = max(mass[c], mass[c ^ b])
                require((c & b) == c and 3*worst <= 2*n)
                counts["single_projection_cases"] += 1
                extrema[0] = max(extrema[0], Fraction(worst, n))
                if marked:
                    continue
                for a in allowed:
                    mask = (a & b) ^ c
                    worst = max(mass[mask], mass[mask ^ a],
                                mass[mask ^ b], mass[mask ^ a ^ b])
                    require((mask & b) == mask and 6*worst <= 5*n)
                    counts["two_projection_cases"] += 1
                    if worst*extrema[1].denominator > n*extrema[1].numerator:
                        extrema[1] = Fraction(worst, n)
    counts["largest_permitted_fractions"] = list(map(str, extrema))
    return counts


def powers():
    # Work in 1/30 units in the exponents of 2. Thus all expressions
    # here are integer powers of 2 or rational numbers, even at equality.
    trials = 0
    for initial in (1, 2, 4):
        mass_norm = 2**(33*initial)
        for pattern in ((5,)*6, (6, 5, 5, 7, 6, 5), (5, 8, 5, 5, 5, 5)):
            prev, bound = initial, mass_norm
            for j, power in enumerate(pattern):
                block = prev*power
                saving = 10 if j == 0 else 5
                require(4*bound < (1 << (block*saving)))
                bound <<= (30-saving)*block
                prev += block
                trials += 1
    for initial in (1, 2, 4):
        q = 2**(30*initial)
        for gap in (100, 101, 216):
            Q = q**gap
            P = Q**5
            require(4*q**9*(Fraction(1, 1 << (45*initial*gap)) +
                               Fraction(q**6, 1 << (20*initial*gap))) < 1)
            require((4*q**15)**10 <= P*Q)
            require(8*q**5*Q*(Fraction(1, 1 << (45*initial*gap)) +
                                Fraction(2, Q**3)) < 1)
            require(2*q**5*(4*Q*Q+P*Q) <= (P*Q)**3)
    # Check why a uniform 1/6 saving alone would not close the first jump
    # with only the stated product bound at the previous selected level.
    require(4*(1 << 33) >= (1 << 25))
    return {"skipped_levels": trials, "merge_and_final_bounds": 9,
            "weaker_first_jump_bound_insufficient": True}


if __name__ == "__main__":
    path = Path(__file__)
    results = {"status": "PASS", "script_sha256": sha256(path.read_bytes()).hexdigest(),
               "scope": "Integer weight partitions up to total 18 and nine parts. "
                        "Power inequalities on synthetic scales. No enumeration of "
                        "algebraic integers, prime towers or infinite families.",
               "masks": masks(), "powers": powers()}
    path.with_suffix(".json").write_bytes((json.dumps(results, indent=2)+"\n").encode())
    print(json.dumps(results, indent=2))
