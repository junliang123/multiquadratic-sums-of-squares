"""Finite checks of balanced column changes. Python 3.10+ standard library.

The six toy blocks have small primes, not the asymptotic growth in the
theorem. Growth inequalities are checked separately with integer powers.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(A):
    return list(map(list, zip(*A, strict=True)))


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in transpose(B)] for row in A]


def inverse_unitriangular(A, upper):
    n = len(A)
    B = identity(n)
    for i in (reversed(range(n)) if upper else range(n)):
        for j in range(i+1, n) if upper else range(i):
            if A[i][j]:
                B[i] = [u-A[i][j]*v for u, v in zip(B[i], B[j], strict=True)]
    check(mul(A, B) == identity(n), "triangular inverse")
    return B


def transform(raw, balanced, old):
    """A nonnegative unimodular lift from balanced to raw positions."""
    n, Q = len(raw), prod(old)
    U, L = identity(n), identity(n)
    expected, swaps = {}, 0
    for p in sorted(old):
        src = [i for i in range(n) if p in balanced[i] - raw[i]]
        dst = [i for i in range(n) if p in raw[i] - balanced[i]]
        coeff = (Q//p)*pow(Q//p, -1, p)
        H = identity(n)
        for a, b in zip(src, dst, strict=True):
            i, j = sorted((a, b))
            H[i][i] = H[j][j] = 0
            H[i][j], H[j][i] = 1, -1
            U[i][j] = (U[i][j]+coeff) % Q
            L[j][i] = (L[j][i]-coeff) % Q
            swaps += 1
        expected[p] = H
    T = mul(mul(U, L), U)
    Ui, Li = inverse_unitriangular(U, True), inverse_unitriangular(L, False)
    Ti = mul(mul(Ui, Li), Ui)
    check(mul(T, Ti) == mul(Ti, T) == identity(n), "two-sided integer inverse")
    check(all(T[i][i] >= 1 for i in range(n)), "positive diagonal")
    check(all(0 <= x <= n*n*Q**3 for row in T for x in row), "entry bounds")
    for p, H in expected.items():
        for A, perm, source, target in ((T, H, balanced, raw),
                                        (Ti, transpose(H), raw, balanced)):
            for j in range(n):
                mapped = [i for i in range(n) if A[i][j] % p]
                check(len(mapped) == 1, "one source per column")
                i = mapped[0]
                check((A[i][j]-perm[i][j]) % p == 0, "correct signed permutation")
                check((p in source[i]) == (p in target[j]), "both type maps")
    return T, Ti, swaps


def toy_words():
    primes = [p for p in range(101, 401, 4) if all(p % k for k in range(2, isqrt(p)+1))]
    blocks = [{2, 5, 13, 17, 29, 37, 41}]
    for length in (4, 1, 5, 4, 4, 4):
        blocks.append(set(primes[:length]))
        primes = primes[length:]
    check(all(blocks) and sum(map(len, blocks)) == len(set.union(*blocks)),
          "disjoint fresh blocks")
    heavy = {i: max(P) for i, P in enumerate(blocks) if i and max(P)**3 >= prod(P)}
    check(set(heavy) == {2}, "one heavy block")
    words, toggles = [set()], 0
    for i in range(1, len(blocks)):
        w = blocks[i] | {5, 13 if i % 2 else 17}
        for j in range(1, i):
            # The last raw word covers two whole light blocks.
            if i == 6 and j in (4, 5):
                w.update(blocks[j])
            else:
                w.update(sorted(blocks[j])[:1+(i+j) % len(blocks[j])])
        for j in range(i-1, 0, -1):
            if heavy.get(j) in w:
                w ^= words[j]
                toggles += 1
        check(prod(w) % 4 == 1, "neutral mod four")
        check(all(p not in w for j, p in heavy.items() if j < i), "heavy prime omitted")
        words.append(w)
    check(toggles > 0, "triangular normalization used")
    return blocks, words, heavy, toggles


def distribute(raw, blocks, heavy, i, active):
    n = len(raw)
    balanced = [set() for _ in raw]
    for j, block in enumerate(blocks[:i]):
        packs = [set(), set()]
        for p in sorted(block):
            hits = sum(p in mask for mask in raw)
            check(hits == (n//2 if p in active else 0), "half or none")
            if not hits:
                continue
            if j == 0:
                packs[1].add(p)
            elif j in heavy:
                check(p != heavy[j], "unused heavy prime")
                for k, mask in enumerate(raw):
                    if p in mask:
                        balanced[k].add(p)
            else:
                # Compare logarithmic weights by comparing integer products.
                packs[int(prod(packs[0]) > prod(packs[1]))].add(p)
        for k, mask in enumerate(balanced):
            mask.update(packs[2*k//n])
            if j:
                check(prod(block-mask)**3 >= prod(block), "balanced complement")
    check(all(not (mask & blocks[0]) for mask in balanced[:n//2]), "integral first half")
    return balanced


def shifts(Q, P, w, pairs):
    """Choose z with certified intervals for e = z - t/2."""
    odd, N = Q//gcd(Q, 2), Q**10
    order = sorted(range(len(pairs)), key=lambda i: pairs[i][1]*pairs[i][2])
    coeffs, intervals = {}, {}
    for rank, i in enumerate(order, 1):
        a, h, d, C = pairs[i]
        den = h*d
        check(w*a == P*C*d*d, "slope square")
        floor_t = isqrt(w)//den
        near = 2*(floor_t//(2*odd))+1
        c = near*odd + 32*rank*N*Q
        check(c % odd == 0 and c % 2, "odd shift multiple")
        check((c*c*den*den-w) % 4 == 0 and den % 2, "dyadic integrality and unit")
        lo, hi = F(c-floor_t-1, 2), F(c-floor_t, 2)
        check(8*N*Q < lo <= hi <= Q**13-1, "small branch interval")
        coeffs[i] = F(c, 2), F(1, 2*den)
        intervals[i] = lo, hi
    for i, j in combinations(order, 2):
        z, s = coeffs[i]
        Z, S = coeffs[j]
        ratio = S/s
        check(0 < ratio <= 1 and intervals[j][0]-intervals[i][1] > 8*N*Q,
              "ordered shift separation")
        check(min(Z-ratio*z, Z+ratio*z) > 8*N*Q, "both mixed coefficients")
    return [coeffs[i] for i in range(len(pairs))]


def local_checks():
    count = 0
    # Twice the valuation. All four old-prime overlap cases and both
    # new-prime cases, including negative valuations at the boundary.
    for a, W, v in product(range(2), range(2), range(-6, 7)):
        d, C = a & W, a ^ W
        check((v+W-2*d >= -a) == (v >= -C), "old odd valuation")
        count += 1
    for h, v in product(range(2), range(-6, 7, 2)):
        check((v+1-2*h >= -h) == (v >= 0), "new odd slope valuation")
        check((v >= -h) == (v >= 0), "new odd constant valuation")
        count += 1
    # Check t*sqrt(f)/gcd(C,f) on individual monomials, including h.
    old, fresh = (5, 13, 17), (29, 37)
    def divisors(primes):
        return [prod(p for p, take in zip(primes, bits, strict=True) if take)
                for bits in product((0, 1), repeat=len(primes))]
    P, number = prod(fresh), 0
    for a, W, f, h in product(*([divisors(old)]*3), divisors(fresh)):
        d = gcd(a, W)
        C, w = a*W//d**2, P*W
        g = gcd(f, w)
        check(g*gcd(a*h, f*w//g**2) == h*d*gcd(C, f), "normalized slope monomial")
        number += 1
    return {"valuation_cases": count, "normalized_monomials": number}


def plan(blocks, words, heavy, levels):
    parents, active, stages = [set()], set(), []
    D = 2**len(levels)
    check(prod(blocks[0]) >= max(100*D, D**6), "large prefix")
    for j in range(len(levels)-1, -1, -1):
        i = levels[j]
        prev = levels[j-1] if j else 0
        old = set.union(*blocks[:i])
        P, Q, W = prod(blocks[i]), prod(old), words[i] & old
        active |= words[i]
        raw, pairs = [], []
        for M in parents:
            a, h = M & old, M & blocks[i]
            check(M == a | h and (P//prod(h))**3 >= P, "parent complement")
            C = a ^ W
            raw.extend([a, C])
            pairs.append(tuple(map(prod, (a, h, a & W, C))))
        balanced = distribute(raw, blocks, heavy, i, active)
        T, Ti, swaps = transform(raw, balanced, old)
        coeffs = shifts(Q, P, prod(words[i]), pairs)
        parents = [mask & set.union(*blocks[:prev+1]) for mask in balanced]
        failures = sum(prod(block-mask)**3 < prod(block)
                       for block in blocks[1:i] for mask in raw)
        stages.append((T, Ti, coeffs, prod(words[i]),
                       {"layer": i, "children": len(raw), "prime_swaps": swaps,
                        "raw_complement_failures": failures,
                        "nontrivial_h": sum(h > 1 for a, h, d, C in pairs),
                        "nontrivial_d": sum(d > 1 for a, h, d, C in pairs)}))
    check(all(not M for M in parents[:D//2]), "leaf types")
    check(any(x[-1]["raw_complement_failures"] for x in stages), "raw obstruction present")
    check(all(any(x[-1][key] for x in stages) for key in
              ("prime_swaps", "nontrivial_h", "nontrivial_d")), "nontrivial cases")
    return stages[::-1]


def merge(A, stage):
    # Each row is one input leaf, and each entry is a vector in the
    # monomial basis. The new radical doubles the number of coordinates.
    T, Ti, coeffs, _, _ = stage
    result = []
    for row in A:
        Z = transpose(mul(transpose(row), T))
        out, inverse = [], []
        for i, (z, s) in enumerate(coeffs):
            u, v = Z[2*i:2*i+2]
            low = [x+z*y for x, y in zip(u, v, strict=True)]
            high = [s*y for y in v]
            out.append(low+high)
            y = [q/s for q in high]
            x = [p-z*q for p, q in zip(low, y, strict=True)]
            inverse.extend([x, y])
        check(transpose(mul(transpose(inverse), Ti)) == row, "entire inverse round")
        result.append(out)
    return result


def gram_checks(stage):
    """Check the two mixed identities and diagonal extraction on actual
    quadratic numbers with deliberately unequal inputs on the two sides.
    """
    T, _, co, w, _ = stage
    n = len(T)
    X = [[2*j+i+3 for j in range(n)] for i in range(3)]
    Xp = [[(j+2)*(i+3) for j in range(n)] for i in range(3)]
    def data(A):
        Z = mul(A, T)
        G = mul(transpose(Z), Z)
        L = [[row[2*i]+z*row[2*i+1] for i, (z, s) in enumerate(co)] for row in Z]
        H = [[s*row[2*i+1] for i, (z, s) in enumerate(co)] for row in Z]
        return G, mul(transpose(L), L), mul(transpose(H), H), mul(transpose(L), H)
    delta = []
    for A, B in zip(data(X), data(Xp), strict=True):
        delta.append([[y-x for x, y in zip(a, b, strict=True)]
                      for a, b in zip(A, B, strict=True)])
    G, L, H, LH = delta
    for i, (z, s) in enumerate(co):
        check(H[i][i] == s*s*G[2*i+1][2*i+1], "diagonal branch difference")
        check(LH[i][i] == s*(G[2*i][2*i+1]+z*G[2*i+1][2*i+1]), "diagonal mixed")
    for i, j in combinations(range(len(co)), 2):
        z, s = co[i]
        Z, S = co[j]
        ratio = S/s
        a, b = G[2*i][2*j], G[2*i+1][2*j]
        c, d = G[2*i][2*j+1], G[2*i+1][2*j+1]
        radical = (LH[i][j]+LH[j][i])/s
        constant = L[i][j]+w*H[i][j]
        check(radical == b+ratio*c+(Z+ratio*z)*d, "radical coefficient")
        check(constant-z*radical == a+(Z-ratio*z)*c+(w*s*S-z*z*ratio)*d,
              "constant coefficient after elimination")
    return len(co)*(len(co)-1)//2


def square(row, factors):
    out = [0]*len(row)
    for i, x in enumerate(row):
        for j, y in enumerate(row):
            out[i ^ j] += x*y*factors[i & j]
    return out


def signs(stages):
    D = 2**len(stages)
    A = [[[x] for x in row] for row in identity(D)]
    factors = [1]
    for stage in stages:
        A = merge(A, stage)
        factors += [v*stage[3] for v in factors]
    multipliers = [row[0] for row in A]
    for i, row in enumerate(multipliers):
        check(min(row) >= 0 and all(x > 0 for j, x in enumerate(row) if not j & ~i),
              "subsets retained by diagonal path")
    check(min(square(multipliers[-1], factors)) > 0, "full leaf square")
    # This four-row toy sign input is not a uniqueness certificate.
    X = [[k+int(j == i) for j in range(D//2)] for i, k in enumerate((1, 3, 8, 20))]
    roots = mul([row+row for row in X], multipliers)
    sq = [square(row, factors) for row in roots]
    subsets = [[sum(row[j] for i, row in enumerate(sq) if mask >> i & 1)
                for j in range(D)] for mask in range(1 << len(X))]
    total = 0
    for a, b in combinations(subsets, 2):
        check(all(u < v for u, v in zip(a, b, strict=True)), "all coordinates strict")
        total += 1
    # All subgroups of the elementary abelian sign group for b=4.
    spaces = {frozenset({0})}
    for g in range(1, D):
        spaces |= {V | frozenset(h ^ g for h in V) for V in spaces}
    for V in spaces:
        restrictions = {tuple((g & k).bit_count() % 2 for g in sorted(V)) for k in range(D)}
        check(len(restrictions) == len(V), "all characters occur")
    check(len(spaces) == 67, "subgroup count")
    return {"coordinatewise_strict_differences": total, "subgroups": len(spaces),
            "nonzero_character_classes": sum(map(len, spaces))}


def powers():
    # These P are comparison scales only, not squarefree layer examples.
    cases = []
    for Q, exponent in product((100, 1009, 10**8), (128, 400)):
        P, N, M = Q**exponent, Q**10, Q**13
        check(P >= Q**(42*3) and Q**42 > 4*Q**4, "descent powers")
        check(Q**2*Q**126 <= P, "first cross term")
        check(4*N*M*(F(1, Q**63)+F(M, Q**41)) < 1, "cross term bound")
        check(2*N*(M*M+P*Q) <= (P*Q)**3, "column norm")
        cases.append([Q, exponent])
    return cases


def main():
    blocks, words, heavy, toggles = toy_words()
    levels = [1, 3, 4, 6]
    stages = plan(blocks, words, heavy, levels)
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Exact finite identities on small overlapping blocks, not a tower "
                      "satisfying the growth hypothesis. No uniqueness claim from the toy data."),
            "blocks": [sorted(P) for P in blocks], "words": [prod(w) for w in words[1:]],
            "heavy_toggles": toggles, "D": 2**len(levels), "levels": levels,
            "rounds": [stage[-1] for stage in stages], "local": local_checks(),
            "mixed_pairs": sum(gram_checks(stage) for stage in stages),
            "signs": signs(stages), "comparison_scales_Q_exponent": powers()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode())
    print(data["status"], data["script_sha256"])
