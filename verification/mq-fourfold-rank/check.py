"""Exact checks for fourfold targets, mixed differences, and orthogonal directions."""

import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


# Coefficients of 1, sqrt(3), sqrt(7), sqrt(21) in binary mask order.
def element(*coordinates):
    return tuple(Fraction(x) for x in coordinates + (0,) * (4 - len(coordinates)))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def mul(x, y):
    radicands = (1, 3, 7, 21)
    answer = list(element())
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            answer[i ^ j] += a * b * radicands[i & j]
    return tuple(answer)


def inner(x, y):
    answer = element()
    for a, b in zip(x, y, strict=True):
        answer = add(answer, mul(a, b))
    return answer


def flip_seven(x):
    return x[0], x[1], -x[2], -x[3]


def encode(x):
    return [str(c) for c in x]


def balanced_checks():
    d, k = 21, 5
    radical = element(0, 0, 0, 1)
    t = scale(Fraction(1, 2), add(element(k), radical))
    check(mul(t, t) == add(scale(k, t), element(Fraction(d - k*k, 4))), "t relation")
    # The rows are integral: t is the root of T^2-5T+1, and the two
    # radicals sqrt(3), sqrt(7) are algebraic integers.
    fixtures = [
        ("odd_denominator", 2, [element(0, 1, 1), element(0, 1, 1), element(0, 3, 1)], 4),
        ("nonflat_small_input", 5, [add(t, element(1)), add(t, element(4)), element(1)], 2),
    ]
    results = []
    for name, S, rows, expected_slope_norm in fixtures:
        check(inner(rows, rows) == scale(4, add(element(S), mul(t, t))), "target")
        slopes, intercepts = [], []
        for x in rows:
            slope = scale(Fraction(1, d), mul(add(x, scale(-1, flip_seven(x))), radical))
            intercept = add(x, scale(-1, mul(slope, t)))
            check(flip_seven(slope) == slope and flip_seven(intercept) == intercept, "fixed field")
            check(add(intercept, mul(slope, t)) == x, "affine decomposition")
            slopes.append(slope)
            intercepts.append(intercept)
        norm = inner(slopes, slopes)
        defect = add(element(4), scale(-1, norm))
        check(norm == element(expected_slope_norm), "slope norm")
        check(scale(2, inner(slopes, intercepts)) == scale(k, defect), "cross term")
        check(inner(intercepts, intercepts) ==
              add(element(4*S), scale(Fraction(d-k*k, 4), defect)), "intercept norm")
        scaled_coordinate_squares = [scale(3, mul(x, x)) for x in slopes + intercepts]
        check(all(all(c.denominator == 1 for c in x) for x in scaled_coordinate_squares),
              "R=3 clears the squared coordinates")
        if name == "odd_denominator":
            check(all(mul(x, x)[0].denominator == 3 for x in slopes + intercepts),
                  "unscaled coordinates have nonintegral rational squares")
        results.append({
            "name": name, "S": S, "roots": [encode(x) for x in rows],
            "slopes": [encode(x) for x in slopes], "intercepts": [encode(x) for x in intercepts],
            "sum_B_squared": str(norm[0]), "sum_A_times_B": str(inner(slopes, intercepts)[0]),
            "sum_A_squared": str(inner(intercepts, intercepts)[0]),
            "R_times_coordinate_squares": [str(x[0]) for x in scaled_coordinate_squares],
        })
    return {"d": d, "k": k, "pivot": 7, "R": 3, "basis": [1, 3, 7, 21], "examples": results}


def shared_prime_identities():
    # In Q(sqrt(3),sqrt(7)), the unit w descends to 1 by its defining
    # polynomial. The slope for sqrt(7) itself has a genuine denominator.
    three = element(0, 1)
    seven = element(0, 0, 1)
    radical = mul(three, seven)
    w = scale(Fraction(1, 2), add(seven, scale(-1, three)))
    check(add(mul(w, w), mul(three, w)) == element(1), "relative unit polynomial")
    relative_discriminant = add(mul(three, three), element(4))
    check(relative_discriminant == element(7), "relative basis discriminant")
    t = scale(Fraction(1, 2), add(element(3), radical))
    check(mul(t, t) == add(scale(3, t), element(3)), "balanced shift polynomial")
    slope = scale(Fraction(1, 21), mul(add(seven, scale(-1, flip_seven(seven))), radical))
    intercept = add(seven, scale(-1, mul(t, slope)))
    check(intercept == scale(-1, three), "integral intercept with 3 dividing k")
    check(mul(slope, slope) == element(Fraction(4, 3)), "actual slope denominator")
    return {"d": 21, "h": 7, "R": 3, "k": 3, "root": encode(seven),
            "slope": encode(slope), "slope_square": "4/3", "intercept": encode(intercept),
            "sqrt7_over_sqrt3_shift_relative_basis_discriminant": 7}


def primes_one_mod_four(start, stop):
    """Segmented sieve on the inclusive interval; strike each prime from p^2 onward."""
    small = bytearray(b"\x01") * (isqrt(stop) + 1)
    interval = bytearray(b"\x01") * (stop - start + 1)
    for p in range(2, len(small)):
        if not small[p]:
            continue
        if p*p < len(small):
            small[p*p::p] = bytes((len(small)-1-p*p)//p + 1)
        first = max(p*p, ((start + p - 1)//p)*p)
        if first <= stop:
            interval[first-start::p] = bytes((stop - first)//p + 1)
    return [n for n in range(start, stop+1) if n > 1 and n % 4 == 1 and interval[n-start]]


def char_sign(mask, axis):
    return -1 if mask & (1 << axis) else 1


def multi_difference(mask, axes):
    # Inclusion-exclusion action of the actual alternating sum on a character.
    total = 0
    for weight in range(len(axes) + 1):
        for subset in combinations(axes, weight):
            total += (-1)**weight * prod(char_sign(mask, j) for j in subset)
    return total


def character_checks(rank):
    checks = 0
    for mask in range(1 << rank):
        pairs_found = []
        for size in (2, 3):
            for axes in combinations(range(rank), size):
                present = all(mask & (1 << j) for j in axes)
                check(multi_difference(mask, axes) == (2**size if present else 0),
                      "mixed difference on a character")
                if size == 2 and present:
                    pairs_found.append(axes)
                checks += 1
        if mask.bit_count() <= 2:
            check(len(pairs_found) == (mask.bit_count() == 2), "disjoint Fourier pair support")
    return {"rank": rank, "characters": 1 << rank, "pair_and_triple_actions": checks}


def small_triangle_batches():
    # Two independent classes sqrt(p*q), sqrt(q*r) for each disjoint triangle.
    # Its tame prime columns are (1,0), (1,1), (0,1).
    small = primes_one_mod_four(5, 500)[:16]
    pivots = primes_one_mod_four(1_000_000, 1_002_000)[:8]
    check(len(set(small+pivots)) == 24, "distinct triangle labels")
    triangles = [[pivots[i], small[2*i], small[2*i+1]] for i in range(8)]
    batches = []
    for n in range(2, 9):
        chosen = triangles[:n]
        ds = [p*q for p, q, _ in chosen]
        check(all(int(d % p == 0) == int(i == j) for i, d in enumerate(ds)
                  for j, (p, _, _) in enumerate(chosen)), "pivot evaluation matrix is identity")
        minimum_pair = min(a[0] * b[0] for a, b in combinations(chosen, 2))
        bound = 16 * sum(1 + d for d in ds)
        check(bound < minimum_pair, "strict mixed-character threshold")
        batches.append({"n": n, "radicands": ds, "sixteen_times_T_of_4S": bound,
                        "minimum_pair_product": minimum_pair, "certified_rank_lower_bound": n})
    return {"triangle_labels_p_q_r": triangles, "batches": batches}


def comparable_triangles():
    n, start = 4096, 100_000_000
    stop = start + start // 100
    labels = primes_one_mod_four(start, stop)[:2*n]
    check(len(labels) == 2*n and labels[-1]*100 < 101*labels[0], "comparable distinct primes")
    # Consecutive pairs designate pivot p_i and companion q_i; all share label 5.
    pairs = list(zip(labels[::2], labels[1::2], strict=True))
    pivots = labels[::2]
    ds = [5*p*q for p, q in pairs]
    T_four_S = sum(1+d for d in ds)
    minimum_triple = prod(pivots[:3])
    check(64*T_four_S < minimum_triple, "rank-three character exclusion")
    edge_bound = 16*T_four_S//(pivots[0]**2)
    denominator = n + 2*edge_bound
    independent = (n*n + denominator-1)//denominator
    check(independent >= 20, "requested independent subset size")
    digest = sha256("".join(f"{p}\n" for p in labels).encode("ascii")).hexdigest()
    return {"n": n, "shared_label": 5, "selection": "first 2n primes congruent to 1 mod 4 in the inclusive interval; successive pairs (pivot, companion)",
            "sieve_interval": [start, stop], "first_pair": pairs[0], "last_pair": pairs[-1],
            "ordered_primes_sha256_decimal_LF": digest, "T_of_4S": T_four_S,
            "sixty_four_times_T_of_4S": 64*T_four_S, "minimum_pivot_triple_product": minimum_triple,
            "minimum_pivot_squared": pivots[0]**2, "bad_pair_upper_bound": edge_bound,
            "independent_set_lower_bound": independent, "certified_rank_lower_bound": independent}


def ceil_sqrt(number):
    root = isqrt(number)
    return root + int(root*root < number)


def sparse_rectangles():
    # Mersenne pivots make the growing, 3 mod 4 prime labels reproducible.
    # For prime exponent a the Lucas-Lehmer test is equivalent to primality.
    exponents = [61, 127, 521, 607]
    pivots = []
    for a in exponents:
        check(all(a % t for t in range(2, isqrt(a)+1)), "prime Mersenne exponent")
        p = 2**a - 1
        residue = 4
        for _ in range(a - 2):
            residue = (residue*residue - 2) % p
        check(residue == 0, "Lucas-Lehmer residue")
        pivots.append(p)
    anchor_labels = primes_one_mod_four(5, 100)[:8]
    companions = [3, 7, 11, 19]
    all_labels = anchor_labels + companions + pivots
    check(len(set(all_labels)) == len(all_labels), "distinct four-cycle labels")
    rows = []
    previous_house_upper = 0
    L = 2
    for j, (a, p, q) in enumerate(zip(exponents, pivots, companions, strict=True)):
        e, f = anchor_labels[2*j:2*j+2]
        R = e*f*q
        d = R*p
        check(d % 4 == 1 and p*e % 4 == q*f % 4, "four-cycle residue color")
        k = (2*(isqrt(d)//(2*R))+1)*R
        check((k-R)**2 <= d < (k+R)**2 and (k//R) % 2 == 1, "nearest odd multiple")
        delta = Fraction(2*ceil_sqrt(previous_house_upper) + R, isqrt(d))
        norm_error = R*L*L*delta*(2+delta)
        check(norm_error < 1, "integral slope norm forced by rational error bound")
        check(all(p_old > 4*L*L*R for p_old in pivots[:j]), "previous inertia fixes slope")
        rows.append({"anchor_labels": [e, f], "companion": q, "pivot_exponent": a,
                     "R": R, "d": str(d), "k": str(k), "previous_house_upper": str(previous_house_upper),
                     "floor_log2_inverse_error_lower_bound": (norm_error.denominator//norm_error.numerator).bit_length()-1})
        previous_house_upper += (ceil_sqrt(d) + (R+1)//2)**2
    return {"L": L, "pivot_rule": "2^a-1; each listed prime exponent passes Lucas-Lehmer",
            "four_cycle_rows": rows, "certified_rank_lower_bound": len(rows)}


def main():
    script = Path(__file__).resolve()
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "balanced_slopes": balanced_checks(), "shared_prime": shared_prime_identities(),
              "character_actions": character_checks(8),
              "disjoint_triangles": small_triangle_batches(), "comparable_triangles": comparable_triangles(),
              "sparse_four_cycles": sparse_rectangles()}
    script.with_name("results.json").write_bytes((json.dumps(result, indent=2) + "\n").encode("utf-8"))
    print("PASS: shared-prime identities, 2 slope fixtures, 7 disjoint batches, 4 sparse four-cycles, and a 4096-triangle rank bound of",
          result["comparable_triangles"]["certified_rank_lower_bound"])


if __name__ == "__main__":
    main()
