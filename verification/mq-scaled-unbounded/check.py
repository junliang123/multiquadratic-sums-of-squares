"""Finite exact checks for the scaled-length argument. No external packages."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
import json


def check(ok, description):
    if not ok:
        raise ValueError(description)


def parameters():
    # Compare n/(4r) to (4Mn)^(2/3) by cubing, including the exact boundary.
    samples = []
    for r, M in product((1, 2, 4, 7, 11), (1, 2, 3, 4, 9, 15)):
        threshold = 1024*M*M*r**3
        for n in (threshold-1, threshold, threshold+1, 2*threshold):
            diff = F(n, 4*r)**3-(4*M*n)**2
            check((diff > 0) == (n > threshold), "strict growth test")
            check((diff == 0) == (n == threshold), "equality in growth test")
        n = 2*threshold
        a = 1-F(1, 2*n)
        check(0 < a < 1 and F(n, 4*r) > 2, "iteration factor")
        # With c=log(4Mn), the iteration needs a(t+c)<=t for large t.
        check(a*(2*n+1) <= 2*n, "t >= 2nc suffices")
        samples.append({"r": r, "M": M, "n": n, "growth_factor": n//(4*r)})
    # Coefficient of s^(-2) in the Euler product estimate.
    cost = 8*158*F(4, 3)
    check(4+cost < 1690, "temperature bound")
    check(prod(F(16, p) for p in (3, 5, 7, 11, 13)) < 79, "radical weight bound")
    return {"parameter_sets": len(samples), "cubic_comparisons": 4*len(samples),
            "equality_at": "n=1024*M^2*r^3", "example": samples[-3],
            "euler_constant_upper": str(cost), "trace_ball_constant_upper": 1690}


# The full ring of integers of Q(sqrt(5)) has basis 1,w, w^2=w+1.
def norm2(x):
    a, b = x
    return 2*a*a+2*a*b+3*b*b  # twice the normalized trace of x^2


def ball(limit):
    # 2*norm2(a+bw)=(2a+b)^2+5b^2.
    m = isqrt(4*limit//5)
    for b in range(-m, m+1):
        z = isqrt(4*limit-5*b*b)
        for a in range(-((z+b)//2), (z-b)//2+1):
            check(norm2((a, b)) <= 2*limit, "quadratic trace ball")
            yield (a, b)


def polarization():
    n, X, Y, M = 3, 2**12, 2**10, 4
    base = 8
    tags = [base**j for j in range(n)]
    check(Y**(2*n) == X**(2*n-1) and base**2*Y == 16*X, "exact exponents")
    check(max(tags)**2 <= X and (base-1)**2*Y > 4*X, "leading digit dominates")
    large, small = list(ball(X)), set(ball(Y))
    chosen = []
    for a, b in large:
        if all((a-c, b-d) not in small for c, d in chosen):
            chosen.append((a, b))
    check(len(chosen)*len(small) >= len(large), "maximal packing")
    check(any(b % 2 for a, b in chosen), "non-rational half-integral coefficients")

    def target(values, sign):
        A = B = 0
        for h, (a, b) in zip(tags, values):
            x, y = h+sign*a, sign*b
            A += x*x+y*y
            B += 2*x*y+y*y
        check(2*A+B <= 8*n*X, "trace of polarized target")
        return M*A, M*B

    codes, plus, minus = set(), set(), set()
    for values in product(chosen, repeat=n):
        label = tuple(sum(h*x for h, x in zip(tags, coord)) for coord in zip(*values))
        p, q = target(values, 1), target(values, -1)
        check(tuple(x-y for x, y in zip(p, q)) == tuple(4*M*x for x in label),
              "polarization identity")
        check(label not in codes, "separated digits")
        codes.add(label)
        plus.add(p)
        minus.add(q)
    check(len(codes) <= len(plus)*len(minus), "two images bound")
    # The same separation by itself does not allow a base of two.
    bad = ((33, 0), (-33, 33))
    check(33**2 > Y and 33**2 <= X and bad[0] != bad[1] and
          all(x+2*y == 33 for x, y in bad),
          "small-base collision")
    return {"field": "Q(sqrt(5))", "basis": ["1", "(1+sqrt(5))/2"],
            "n": n, "M": M, "X": X, "Y": Y, "tags": tags,
            "large_ball_size": len(large), "small_ball_size": len(small),
            "packing": chosen, "distinct_labels": len(codes),
            "positive_images": len(plus), "negative_images": len(minus),
            "collision_at_base_2_for_two_digits": bad}


def xor_rad(a, b):
    return (a*b)//gcd(a, b)**2


def span(generators):
    words = {1}
    for g in generators:
        if g not in words:
            words |= {xor_rad(x, g) for x in words}
    return words


def code_case(generators):
    all_words = sorted(span(generators))
    check(len(all_words) == 2**len(generators), "independent input")
    # masks[x] gives the coordinates of x in the increasing greedy basis.
    basis, masks = [], {1: 0}
    for x in all_words:
        if x not in masks:
            bit = 1 << len(basis)
            masks.update({xor_rad(y, x): mask | bit for y, mask in masks.items()})
            basis.append(x)
    check(len(masks) == len(all_words), "basis coverage")
    for i, d in enumerate(basis):
        moved = [x for x in all_words if masks[x] & (1 << i)]
        check(min(moved) == d, "least word moved by the dual sign")
    summary = []
    for t in range(1, all_words[-1].bit_length()+1):
        X = 1 << t
        old = [x for x in all_words if x <= X]
        N3 = sum(x <= X**3 for x in all_words)
        first = [d for d in basis if d <= X]
        jump = [d for d in basis if X < d <= X**2]
        check(span(old) == span(first), "truncated span")
        check(span(x for x in all_words if x <= X**2) == span(first+jump), "larger span")
        # One common translate per new basis direction; not all combinations.
        translates = [xor_rad(x, d) for d in [1]+jump for x in old]
        check(max(translates) <= X**3 and len(set(translates)) == len(translates) <= N3,
              "disjoint translates in the triple log radius")
        # On dyadic log scales a bounded rank jump controls the total basis cost.
        bound = max(sum((1 << u) < d <= (1 << (2*u)) for d in basis)
                    for u in range(1, t+1))
        initial = sum(d <= 2 for d in basis)
        check(prod(first) <= X**(initial+4*bound), "dyadic basis cost")
        check(max(span(first)) <= prod(first), "support of the generated field")
        summary.append((t, len(old), len(first), len(jump), N3))
    return {"generators": generators, "words": len(all_words), "greedy_basis": basis,
            "radii_tested": len(summary), "jump_sizes": sorted({row[3] for row in summary}),
            "max_jump_example": max(summary, key=lambda row: row[3])}


def rank_checks():
    p = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    check(all(all(x % d for d in range(2, isqrt(x)+1)) for x in p), "prime labels")
    examples = {
        "full": p[:9],
        "even_weight": [p[0]*x for x in p[1:10]],
        "simplex": [prod(x for i, x in enumerate(p, 1) if i & bit)
                    for bit in (1, 2, 4, 8)],
        "layered": [2, 3, 5*7, 11*13*17, 17*19*23, 23*29*31*37*41*43*47]
    }
    return {"logarithm_base": 2, "sample_columns": ["t", "N(t)", "rank(t)",
            "rank(2t)-rank(t)", "N(3t)"], "cases": {
                name: code_case(data) for name, data in examples.items()}}


# Exact radical arithmetic in Q(sqrt(5),sqrt(13),sqrt(17)).
# Coordinates are indexed by subsets, encoded as three-bit masks.
PRIMES = (5, 13, 17)
RAD = tuple(prod(p for j, p in enumerate(PRIMES) if mask >> j & 1) for mask in range(8))


def term(value, mask=0):
    return tuple(value if i == mask else 0 for i in range(8))


def add(*values):
    return tuple(map(sum, zip(*values)))


def scale(x, c):
    return tuple(c*v for v in x)


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y))


def mul(x, y):
    z = [0]*8
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                if b:
                    z[i ^ j] += a*b*RAD[i & j]
    return tuple(z)


def tau(x, bit):
    return tuple(-a if i & bit else a for i, a in enumerate(x))


def dot(x, y):
    return add(*(mul(a, b) for a, b in zip(x, y)))


def difference(x, y):
    return tuple(subtract(a, b) for a, b in zip(x, y))


def square_length(values):
    return add(term(0), *(mul(v, v) for v in values))


def chords():
    M = 4
    # Orthogonal columns of a Hadamard matrix. A common nonintegral
    # fourth term makes the initial offset non-invariant under tau.
    H = [tuple(term((-1)**(i & j).bit_count()) for i in range(4)) for j in range(4)]
    check(all(dot(u, v) == term(4*int(i == j)) for i, u in enumerate(H)
              for j, v in enumerate(H)), "orthogonal frame")
    beta = scale(add(term(1), term(1, 1), term(1, 2), term(1, 4)), F(1, 3))
    shifts = (-1, 0, 1)

    def roots(index):
        return [add(term(isqrt(p)+k), term(1, 1 << j))
                for j, (p, k) in enumerate(zip(PRIMES, index))]

    def combine(coordinates):
        return tuple(add(term(0), *(mul(x, H[j][i]) for j, x in enumerate(coordinates)))
                     for i in range(4))

    Y = {idx: combine(roots(idx)+[beta]) for idx in product(shifts, repeat=3)}
    E = scale(mul(beta, beta), M)
    check(tau(E, 4) != E, "the common offset need not be fixed")
    summary = []
    for h in (3, 2, 1):
        bit, d = 1 << (h-1), PRIMES[h-1]
        old = {idx: square_length(roots(idx[:-1])) for idx in Y}
        slopes, projected = {}, {}
        for idx, y in Y.items():
            check(dot(y, y) == add(scale(square_length(roots(idx)), M), E),
                  "one offset for the entire family")
            slopes[idx] = tuple(scale(mul(subtract(v, tau(v, bit)), term(1, bit)),
                                     F(1, 2*d)) for v in y)
            projected[idx] = combine([scale(dot(y, H[j]), F(1, 4)) for j in range(h-1)])
        check(len(set(slopes.values())) == 1, "fixed anti-projection")
        V = next(iter(slopes.values()))
        cross = same = 0
        # The translated points may span a larger linear space than their
        # chords. Test both dimensions, including the last varying digit.
        base = Y[(0,)*h]
        for j in range(h):
            idx = tuple(int(i == j) for i in range(h))
            check(difference(Y[idx], base) == H[j], "all input chord directions")
        for idx, y in Y.items():
            check(difference(y, base) == combine([term(v) for v in idx]),
                  "no other input chord directions")
        tail = [scale(dot(base, H[j]), F(1, 4)) for j in range(h, 4)]
        check(tail == ([beta] if h == 3 else [term(0)]*(4-h)), "affine translate")
        point_rank = h+int(any(c != term(0) for c in tail))
        # The same-k chords lie in the span of the first h-1 columns.
        # Unit shift changes witness that every such column occurs.
        for k in shifts:
            origin = (0,)*(h-1)+(k,)
            for j in range(h-1):
                idx = tuple(int(i == j) for i in range(h-1))+(k,)
                check(difference(Y[idx], Y[origin]) == H[j], "basis chord")
        for i, j in product(Y, repeat=2):
            if i == j:
                continue
            b = difference(Y[i], Y[j])
            check(all(x == term(x[0]) and x[0].denominator == 1 for x in b),
                  "integral row differences")
            check(dot(V, b) == term(M*(i[-1]-j[-1])), "slope on an arbitrary chord")
            if i[-1] != j[-1]:
                cross += 1
                continue
            same += 1
            z = projected[i]
            check(b == difference(z, projected[j]), "all same-shift chords in the span")
            check(all(tau(x, bit) == x for x in z), "projected vector is fixed")
            check(scale(dot(z, b), 2) == add(scale(subtract(old[i], old[j]), M), dot(b, b)),
                  "projection recovered by chord pairings")
        check(all(dot(projected[i], projected[i]) == scale(old[i], M) for i in Y),
              "zero common offset after projection in this example")
        summary.append({"d": d, "family_size": len(Y), "cross_shift_ordered_pairs": cross,
                        "same_shift_ordered_pairs": same, "input_point_span_dimension": point_rank,
                        "input_chord_dimension": h,
                        "same_shift_chord_dimension": h-1})
        Y = {i[:-1]: z for i, z in projected.items() if i[-1] == 0}
        E = term(0)

    # Boundary test: dropping the common-offset condition. In dimension
    # two take Y_s=(2*(m+sqrt(5)),2*(s+1)) and S_s=s^2. The offsets
    # 4*(2s+1) are fixed by tau but vary with s even after projection.
    varying = []
    for s in (0, 1, 2):
        y = (scale(add(term(2), term(1, 1)), 2), term(2*(s+1)))
        residue = subtract(dot(y, y), scale(add(term(s*s), mul(roots((0,))[0],
                                                              roots((0,))[0])), M))
        check(residue == term(4*(2*s+1)) and tau(residue, 1) == residue,
              "varying invariant offsets")
        check(residue == subtract(mul(y[1], y[1]), term(M*s*s)), "varying after projection")
        varying.append(residue[0])
    check(len(set(varying)) == 3, "no common offset")
    return {"prime_labels": PRIMES, "M": M, "shifts": shifts,
            "initial_offset": "4*((1+sqrt(5)+sqrt(13)+sqrt(17))/3)^2",
            "initial_offset_fixed": False, "steps": summary,
            "varying_invariant_offsets_after_projection": varying}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Finite arithmetic checks only, not a proof of the asymptotic statements.",
            "parameters": parameters(), "polarization": polarization(),
            "square_class_spaces": rank_checks(), "chord_descent": chords()}


if __name__ == "__main__":
    out = main()
    Path(__file__).with_name("results.json").write_bytes((json.dumps(out, indent=2)+"\n").encode())
    print(out["status"], out["script_sha256"])
