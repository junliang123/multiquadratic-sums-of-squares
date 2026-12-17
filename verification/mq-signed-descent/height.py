"""Exact finite checks for the two-step lemma in mq-paired-height.md.

Only Python 3.10+ standard library modules are used. Run without arguments
to write height.json, or use --check to compare with the stored raw bytes.
The input tests have two rows and eight columns, giving two final columns
and therefore a genuine off-diagonal equation in the second step. Neither
these examples nor the smaller color tests prove the asymptotic claims.
"""
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


# p=1+c*3**h. The two columns of this table refer to different stages.
CERTIFICATES = {3: ((13, 190), (68, 1042)), 5: ((13, 272), (68, 1000))}


def prime(r, step, lower):
    h, c = CERTIFICATES[r][step]
    p = 1+c*3**h
    # For every prime divisor l of p, ord_l(2) divides p-1 but not
    # (p-1)/3. Hence 3**h divides l-1, and l is larger than sqrt(p).
    check(pow(2, p-1, p) == 1 and gcd(pow(2, (p-1)//3, p)-1, p) == 1,
          "order certificate")
    check(3**(2*h) > p and p % 4 == r % 4, "primality and residue")
    check(lower**2 < p < 2*lower**2, "Bertrand interval")
    L = 1+2*isqrt(p//(4*r))
    check(r*(L-1)**2 < p < r*(L+1)**2 and (p-L*L*r) % 4 == 0, "relative basis")
    return p, L


def stage(p, r, H, M, shifts, bound):
    upper = isqrt(p)+1
    check(M > 1 and (M-1)**2 >= (1+max(shifts))**2*r, "small branch")
    check(p > (8*H*M)**2 and 4*H*M*(upper+M) < p, "gap and mixed terms")
    check(H*M*(upper+M) <= bound, "geometric mean")
    return upper+M


def nonnegative(u, v, r):
    """Sign of u+v*sqrt(r) without floating point."""
    if u >= 0:
        return v >= 0 or u*u >= v*v*r
    return v > 0 and v*v*r >= u*u


def quadratic_box(r, hp, hm):
    # Full quadratic ring, coordinates (u+v*sqrt(r))/2. Adding and
    # subtracting the two embeddings gives the finite search bounds.
    w = 2*(hp+hm)
    for u in range(-w, w+1):
        for v in range(-isqrt(w*w//r), isqrt(w*w//r)+1):
            if (u-v) % 2 or (r == 3 and u % 2):
                continue
            if all(nonnegative(4*h+t*u, t*sign*v, r)
                   for h, sign in ((hp, 1), (hm, -1)) for t in (-1, 1)):
                yield u, v


def modular_recovery(p, L, r, j, k, hp, hm):
    """Test both coefficients of A mod L over the quadratic ring."""
    check(hp*hm == 4 and r in (3, 5) and L % 2 == 1, "quadratic box parameters")
    box = list(quadratic_box(r, hp, hm))
    K = (p-L*L*r)//4
    first = last = 0
    # Divisibility by the odd L of both doubled coordinates is equivalent
    # to ring divisibility: dividing preserves the parity conditions.
    # The x coefficient is independent of A00. A failed triple rules out
    # every A00 in the box, so it is enough to enumerate A00 for the rest.
    for (a, b), (c, d), (e, f) in product(box, repeat=3):
        linear = a+c+(L+j+k)*r*f, b+d+(L+j+k)*e
        if any(z % L for z in linear):
            continue
        first += 1
        check(linear == (0, 0) and (e, f) == (0, 0) and (a, b) == (-c, -d),
              "eliminate A11 and recover the skew relation")
        for u, v in box:
            constant = u+r*(j*b+k*d)+(K+j*k*r)*e, v+j*a+k*c+(K+j*k*r)*f
            if not any(z % L for z in constant):
                last += 1
                check(constant == (0, 0) and not any((u, v, a, b, c, d, e, f)),
                      "recover A00, A10, A01")
    check(first == len(box) and last == 1, "number of surviving tuples")
    return {"embedding_bounds_H": [hp, hm], "box_size": len(box),
            "quadruples_covered": len(box)**4, "after_linear": first*len(box),
            "after_both": last}


# Squarefree monomials use four mask bits for sqrt(r1), sqrt(r2),
# sqrt(p1), sqrt(p2), respectively. Here r1 and r2 are distinct.
def add(*items):
    result = {}
    for item in items:
        for i, c in item.items():
            result[i] = result.get(i, 0)+c
    return {i: c for i, c in result.items() if c}


def multiply(x, y, rad):
    return add(*({i ^ j: a*b*rad[i & j]} for i, a in x.items() for j, b in y.items()))


def combine(u, v, weight, rad):
    # Given two scaled inputs with a common denominator, this returns
    # the numerator with twice that denominator, then checks the inverse.
    result = add({i: 2*a for i, a in u.items()}, multiply(weight, v, rad))
    bit = max(weight)  # the new prime term, with coefficient one
    recovered = {i ^ bit: c for i, c in result.items() if i & bit}
    residual = add(result, {i: -c for i, c in multiply(weight, recovered, rad).items()})
    check(recovered == v and residual == {i: 2*c for i, c in u.items()}, "column inverse")
    return result


def packed(cols, j, L, L2, shifts, rad):
    a, b, c, d = cols
    t = {4: 1, 1: L+2*shifts[2*j]}
    u = {4: 1, 1: L+2*shifts[2*j+1]}
    v = {8: 1, 2: L2+2*(j+1)*L}
    result = []
    for row in zip(a, b, c, d, strict=True):
        A, B, C, D = ({0: x} if x else {} for x in row)
        left, right = combine(A, B, t, rad), combine(C, D, u, rad)
        result.append(combine(left, right, v, rad))
    return result  # common denominator 4


def alternatives(r1, r2, p1, p2, L, L2, shifts):
    # All 2-row integer competitors with the indicated column norms.
    # In particular, the input Gram determines the eight column norms
    # but many competitors have other inner products.
    original = ((1, 1), (1, 0), (-1, 1), (0, 1), (1, -1), (1, 1), (0, 1), (-1, 1))
    rad = [prod(x for i, x in enumerate((r1, r2, p1, p2)) if m >> i & 1)
           for m in range(16)]

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b, strict=True))

    def inner(a, b):
        return add(*(multiply(x, y, rad) for x, y in zip(a, b, strict=True)))

    def gram(cols):
        return tuple(dot(x, y) for x in cols for y in cols)

    unit = list(product((-1, 0, 1), repeat=2))
    kinds = [[u for u in unit if dot(u, u) == dot(v, v)] for v in original]
    check(all(dot(v, v) in (1, 2) for v in original), "complete norm ranges")
    target, candidates = [], []
    for j in range(2):
        block = original[4*j:4*j+4]
        goal = packed(block, j, L, L2, shifts, rad)
        target.append(goal)
        diag = inner(goal, goal)
        keep = []
        for cols in product(*kinds[4*j:4*j+4]):
            col = packed(cols, j, L, L2, shifts, rad)
            if inner(col, col) == diag:
                check(gram(cols) == gram(block), "diagonal output recovers block Gram")
                keep.append((cols, col))
        candidates.append(keep)
    cross = inner(*target)
    survivors = 0
    for (left, y), (right, z) in product(*candidates):
        if inner(y, z) == cross:
            check(gram(left+right) == gram(original), "entire input Gram")
            survivors += 1
    check(survivors == 8, "two permutations and four row sign patterns")
    return {"input_rows": [list(row) for row in zip(*original, strict=True)],
            "norm_matched_matrices": prod(map(len, kinds)),
            "after_output_diagonals": prod(map(len, candidates)),
            "after_cross_entry": survivors}


def example(r1, r2):
    H, D = 2, 8
    T = 100*max(4, r1, r2)*D
    p1, L = prime(r1, 0, T*H**2)
    p2, L2 = prime(r2, 1, 32*T**4*H**6)
    M1, M2 = T*H//10, T*T*H*H
    H1, end = 3*T*T*H**4, 200*T**8*H**12
    shifts = [5*H*j for j in range(1, 5)]
    check(all((i-j)**2*r1 > (2*H)**2 and (i+j)**2*r1 > (4*H)**2
              for i, j in combinations(shifts, 2)), "first shifts")
    check(L > 4*H and (L-4*H)**2 > (4*H*max(shifts))**2*r1, "modulus lower bound")
    check(p1 < (8*H*T*H)**2, "old M1=TH would fail the gap")
    b1 = stage(p1, r1, H, M1, shifts, H1)
    b2 = stage(p2, r2, H1, M2, [L, 2*L], end)
    check(b1*b2 <= end and L*L*r2 < (2*H1)**2, "house and genuinely small second shift")
    check(stage(p2, r2, H, M1, shifts, end) <= end, "second prime alone")
    return {"auxiliary_primes": [r1, r2], "new_primes": [p1, p2], "basis_L": [L, L2],
            "first_offsets": shifts, "second_offsets": [L, 2*L], "branch_M": [M1, M2],
            "geometric_H": [H, H1, end], "old_M1_TH_fails_gap": True,
            "second_spacing_below_2H1": True,
            "modular": [modular_recovery(p1, L, r1, shifts[0], shifts[2], hp, hm)
                        for hp, hm in ((2, 2), (1, 4), (4, 1))],
            "integer_competitors": alternatives(r1, r2, p1, p2, L, L2, shifts)}


def size_tests():
    # Simultaneously test the extreme endpoints in (11), the maximum
    # permitted offset counts and the single-prime fallback in each slot.
    count = 0
    for D, r, H in product((4, 8, 1024), (3, 5, 13, 37), (1, 2, 2**80)):
        T = 100*max(4, r)*D
        X, Y = T*H**2, 32*T**4*H**6
        M, N = T*H//10, T*T*H*H
        J, end = 3*T*T*H**4, 200*T**8*H**12
        check((M-1)**2 >= r*(1+6*D*H)**2 and 8*H*M < X, "first and single gaps")
        check((N-1)**2 >= r*(1+3*D*X)**2 and 8*J*N < Y, "second gap")
        check(X > (1+4*H)*isqrt(r)+24*D*r*H*H and
              (X-24*D*r*H*H)**2 > (1+4*H)**2*r, "modulus at lower endpoint")
        check(H*M*(2*X+M) <= J and J*N*(2*Y+N) <= end, "paired geometric bounds")
        check(H*M*(2*Y+M) <= end and (2*X+M)*(2*Y+N) <= end, "single and house")
        check(T*end*end > 2*Y, "next interval disjoint")
        count += 1
    return count


def screening(R, b):
    check(b > 2*R, "number of slots")
    pairs = (b+R+1)//2
    # First and second slots of a pair may be retained independently.
    counters = [0]*4
    for colors in product(range(R), repeat=2*pairs):
        counts = [colors.count(c) for c in range(R)]
        keep = [counts[c] >= 2 for c in colors]
        check(sum(keep) >= b, "remove singletons")
        for i, c in enumerate(colors):
            if sum(keep) == b:
                break
            if keep[i] and counts[c] >= 3:
                keep[i] = False
                counts[c] -= 1
        final = [c for c, ok in zip(colors, keep, strict=True) if ok]
        check(len(final) == b and all(final.count(c) >= 2 for c in set(final)), "trim")
        for j in range(0, 2*pairs, 2):
            counters[keep[j]+2*keep[j+1]] += 1
    check(sum(counters) == pairs*R**(2*pairs), "screened all words")
    return {"colors": R, "b": b, "candidate_pairs": pairs, "words": R**(2*pairs),
            "slot_counts_skip_first_second_both": counters}


def main():
    path = Path(__file__)
    source = path.read_bytes()
    check(b"\r" not in source and source.endswith(b"\n"), "raw LF script")
    screens = [screening(R, b) for R, b in ((1, 3), (1, 4), (2, 5), (2, 6), (3, 7))]
    check(all(sum(t["slot_counts_skip_first_second_both"][i] for t in screens) > 0
              for i in range(4)), "all skip patterns covered")
    report = {
        "script_sha256": sha256(source).hexdigest(),
        "status": "PASS",
        "scope": ("Two explicit paired substitutions, quadratic coefficient boxes and "
                  "two-row norm-matched integer competitors. Finite endpoint and color tests. "
                  "No exhaustive search over the infinite ring or arbitrary row counts."),
        "examples": [example(3, 5), example(5, 3)],
        "size_endpoint_cases": size_tests(),
        "screening": screens,
    }
    output = (json.dumps(report, indent=2, sort_keys=True)+"\n").encode("utf-8")
    target = path.with_suffix(".json")
    if sys.argv[1:] == ["--check"]:
        check(target.read_bytes() == output, "stored report differs")
    elif not sys.argv[1:]:
        target.write_bytes(output)
    else:
        raise SystemExit("Usage: height.py [--check]")
    print("PASS", report["script_sha256"])


if __name__ == "__main__":
    main()
