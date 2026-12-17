"""Finite exact examples of specialization using products of an even number of factors.

The script checks small original Grams, the column transformations, primality
certificates, numerical size conditions and all radical coefficients. It does
not search for representations in the full infinite multiquadratic field.
Python 3.10 or newer; no third-party packages.
"""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def transpose(a):
    return [list(col) for col in zip(*a, strict=True)]


def matmul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in a]


def gram(a, subset):
    return [[sum(u*v for i, (u, v) in enumerate(zip(c, d, strict=True)) if subset >> i & 1)
             for d in transpose(a)] for c in transpose(a)]


def check_small_gram(rows):
    # Diagonal entries are 1 or 2. Enumerate all nonzero integral row types
    # modulo signs and test nondecreasing multisets. For I_4+11^t this
    # covers all totally real integral representations as well: the trace
    # bound allows at most two entries per column, and a single +/-sqrt(2)
    # would force a non-integral +/-1/sqrt(2) in a neighboring column.
    m = len(rows[0])
    target = gram(rows, (1 << len(rows))-1)
    pair = list(combinations(range(m), 2))
    candidates = [u for u in product((-1, 0, 1), repeat=m) if any(u) and next(a for a in u if a) > 0]

    @lru_cache(None)
    def count(start, diag, off):
        if not any(diag):
            return int(not any(off))
        total = 0
        for j in range(start, len(candidates)):
            u = candidates[j]
            d = tuple(x-y*y for x, y in zip(diag, u, strict=True))
            if min(d) < 0:
                continue
            w = tuple(x-u[i]*u[h] for x, (i, h) in zip(off, pair, strict=True))
            if all(x*x <= d[i]*d[h] for x, (i, h) in zip(w, pair, strict=True)):
                total += count(j, d, w)
        return total

    check(count(0, tuple(target[i][i] for i in range(m)), tuple(target[i][j] for i, j in pair)) == 1,
          "unique integral row multiset")


def transformed(b):
    m = 1 << (b-1)
    eye = [[int(i == j) for j in range(m)] for i in range(m)]
    rows = eye+([[1]*m] if m == 4 else [])
    check_small_gram(rows)
    M = 2
    v = [1 << i for i in range(m)]
    P = transpose([v]+[[M*x+y for x, y in zip(v, col, strict=True)] for col in eye[1:]])
    # P=[v,e2,...,em] times a shear of the first row.
    inverse = matmul([[1]+[-M]*(m-1)]+eye[1:],
                     transpose([[1]+[-x for x in v[1:]]]+eye[1:]))
    check(matmul(P, inverse) == matmul(inverse, P) == eye, "integral inverse")
    transformed_rows = matmul(rows, P)
    scores, grams = [], []
    for mask in range(1 << len(rows)):
        original = gram(rows, mask)
        score = matmul(matmul([v], original), transpose([v]))[0][0]
        current = gram(transformed_rows, mask)
        check(current == matmul(matmul(transpose(P), original), P), "congruence")
        check(original == matmul(matmul(transpose(inverse), current), inverse), "recovery")
        check(score == current[0][0], "leading score")
        scores.append(score)
        grams.append(current)
    check(len(set(scores)) == len(scores), "separating scores")
    for i, j in combinations(range(len(scores)), 2):
        delta = scores[i]-scores[j]
        check(all(delta*(x-y) > 0 for a, c in zip(grams[i], grams[j], strict=True)
                  for x, y in zip(a, c, strict=True)), "strict common sign in every Gram entry")
    return transformed_rows, scores, grams


# Each (h,c) stands for the prime 1+c*3^h. Parameters are fixed, not sampled.
CERTIFICATES = {
    (2, 3): [(19, 38), (58, 118)],
    (2, 5): [(20, 72), (61, 124)],
    (3, 3): [(35, 26), (185, 282), (476, 902)],
    (3, 5): [(36, 136), (196, 116), (502, 2208)]
}


def stages(b, p0, rows):
    H = max(sum(x*x for x in col) for col in transpose(rows))
    primes = []
    data = []
    for level, (h, c) in enumerate(CERTIFICATES[b, p0]):
        power = 3**h
        p = 1+c*power
        # Every prime divisor l of p has ord_l(2) divisible by 3^h,
        # so l >= 3^h+1 > sqrt(p).
        check(pow(2, p-1, p) == 1 and gcd(pow(2, (p-1)//3, p)-1, p) == 1,
              "multiplicative order")
        check(power**2 > p and p % 4 == p0 % 4, "prime and residue")
        primes.append(p)
        arity = 1 << (b-1-level)
        offsets = [j*(2*H+1) for j in range(arity)]
        a = isqrt(p//(4*p0))
        check(4*p0*a*a < p < 4*p0*(a+1)**2, "floor of half radical quotient")
        check(all(y-x > 2*H for x, y in combinations(offsets, 2)), "shift spacing")
        # On either image of sqrt(p0), use the opposite sign of sqrt(p).
        # The small branch is bounded by (offset+1/2)*sqrt(p0).
        D = 2+(isqrt(p0)+1)*(max(offsets)+1)
        check(all(4*(D-1)**2 >= p0*(2*z+1)**2 for z in offsets), "both small branches")
        upper = isqrt(p)+1
        check(p > (8*H*D)**2 and 4*H*D*(upper+D) < p, "gap and mixed products")
        next_H = H*(upper+D)**2
        data.append((H, D, [2*(a+z)+1 for z in offsets], next_H))
        H = next_H
    check(len(set(primes+[p0])) == b+1, "distinct primes")
    return primes, data


# Radicals are indexed by masks in [p1,...,pb,p0]. Products are reduced
# in the squarefree radical basis; each stage doubles the common denominator.
def add(*args):
    ans = {}
    for x in args:
        for i, a in x.items():
            ans[i] = ans.get(i, 0)+a
    return {i: a for i, a in ans.items() if a}


def scale(x, c):
    return {i: c*a for i, a in x.items() if c*a}


def multiply(x, y, rad):
    return add(*({i ^ j: a*b*rad[i & j]} for i, a in x.items() for j, b in y.items()))


def digest(vectors):
    return sha256("".join(",".join(map(str, row))+"\n" for row in vectors).encode()).hexdigest()


def example(b, p0):
    D, m = 1 << b, 1 << (b-1)
    rows, scores, grams = transformed(b)
    n = len(rows)
    primes, steps = stages(b, p0, rows)
    rad = [prod(p for j, p in enumerate(primes+[p0]) if i >> j & 1) for i in range(2*D)]
    leaves = [i for i in range(D) if i.bit_count() % 2 == 0]
    check(len(leaves) == m, "even leaves")
    embedded = [[{0: row[leaves.index(i)]} if i in leaves else {} for i in range(D)]
                for row in rows]
    check(all(all(bool(x) == (i in leaves) for i, x in enumerate(row)) for row in embedded),
          "zero odd and occupied even leaves")
    # Independent upper bounds at all embeddings by directed integer rounding.
    precision = 1 << max(primes).bit_length()
    upper = [isqrt(w*precision**2)+1 for w in rad]

    def check_norms(columns, denominator, H):
        for col in columns:
            bounds = [sum(abs(c)*upper[i] for i, c in x.items()) for x in col]
            # At the initial rational stage the exact full norm may equal H.
            check(sum(a*a for a in bounds) <= H*(denominator*precision)**2, "column norms")

    upper[0] = precision
    current = embedded
    factors = []
    for level, (H, bound, coeff, next_H) in enumerate(steps):
        arity = len(coeff)
        check(all(len(row) == 2*arity for row in current), "halving columns")
        check_norms(transpose(current), 1 << level, H)
        # Twice t_j. Its square has even support and integral trace and norm
        # after dividing by 4, since the two primes are congruent mod 4.
        f = [{1 << level: 1, D: a} for a in coeff]
        for a in coeff:
            check((primes[level]+a*a*p0) % 2 == 0 and
                  (primes[level]-a*a*p0) % 4 == 0, "integrality of t")
        factors.append(f)
        current = [[add(scale(row[j], 2), multiply(row[j+arity], f[j], rad))
                    for j in range(arity)] for row in current]
        check_norms(transpose(current), 2 << level, next_H)
    roots = [row[0] for row in current]
    # Cross-check by going from each original leaf directly to the output.
    multipliers = []
    for leaf in leaves:
        w = {0: 1}
        for level, f in enumerate(factors):
            bit = 1 << (b-1-level)
            w = multiply(w, f[leaf % bit], rad) if leaf & bit else scale(w, 2)
        check(all(i.bit_count() % 2 == 0 and a > 0 for i, a in w.items()), "even products")
        multipliers.append(w)
    for row, x in zip(rows, roots, strict=True):
        check(x == add(*(scale(w, a) for w, a in zip(multipliers, row, strict=True))),
              "direct leaf expansion")
    # The field basis is indexed by the first b bits, with the p0 bit
    # uniquely prescribed by parity. All its characters occur independently.
    masks = [i | ((i.bit_count() % 2) << b) for i in range(D)]
    check(all(rad[1 << i]*p0 == rad[masks[1 << i]] for i in range(b)), "field generators")
    check(all(masks[i] ^ masks[j] == masks[i ^ j] for i, j in product(range(D), repeat=2)),
          "closure under multiplication")
    check(all(sum((-1)**((i & h).bit_count()+(j & h).bit_count()) for h in range(D))
              == D*int(i == j) for i, j in product(range(D), repeat=2)), "character basis")
    expected_root = set(masks[:-1] if b % 2 else masks)
    check(all(set(x) == expected_root for x in roots), "root support by parity of b")
    pairs = [[multiply(u, v, rad) for v in multipliers] for u in multipliers]
    check(set().union(*(set(p) for row in pairs for p in row)) == set(masks),
          "products of even leaves cover every character")
    squares = [multiply(x, x, rad) for x in roots]
    sums = []
    for mask in range(1 << n):
        y = add(*(sq for i, sq in enumerate(squares) if mask >> i & 1))
        check(y == add(*(scale(pairs[i][j], grams[mask][i][j])
                         for i, j in product(range(m), repeat=2))), "Gram evaluation")
        check(set(y) == (set(masks) if mask else set()), "full support for nonempty subsets")
        sums.append(y)
    for i, j in combinations(range(1 << n), 2):
        delta = scores[i]-scores[j]
        check(all(delta*(sums[i].get(h, 0)-sums[j].get(h, 0)) > 0 for h in masks),
              "all difference coefficients strictly of the score sign")
    # Vertex tests in the period basis. For p=3 mod 4 the imaginary
    # prime radicals contribute i^(number of factors), always a real sign.
    def coordinates(vectors, denominator):
        out = []
        for x in vectors:
            nums = [x.get(h, 0) for h in masks]
            check(D*nums[0] % denominator == 0, "integral absolute trace")
            for g in range(D):
                total = sum(a*(-1)**((i & g).bit_count()+
                                      int(p0 % 4 == 3)*(h.bit_count()//2))
                            for i, (a, h) in enumerate(zip(nums, masks, strict=True)))
                check(total % denominator == 0, "integral period coordinates")
            out.append(nums)
        return out

    root_nums = coordinates(roots, D)
    sum_nums = coordinates(sums, D**2)
    comb_count = len(sums)*(len(sums)-1)//2
    return {"b": b, "anchor": p0, "field_degree": D, "columns": m, "rows": n,
            "even_leaves": leaves, "prime_certificates": CERTIFICATES[b, p0],
            "stage_bit_lengths_H_D_prime": [[H.bit_length(), bound.bit_length(), p.bit_length()]
                                             for p, (H, bound, _, _) in zip(primes, steps, strict=True)],
            "subset_sums": len(sums), "pairs": comb_count,
            "difference_coordinates": comb_count*D,
            "root_numerators_sha256": digest(root_nums), "sum_numerators_sha256": digest(sum_nums)}


def main():
    cases = [example(b, anchor) for b, anchor in sorted(CERTIFICATES)]
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Finite examples only; no enumeration over the infinite compositum.",
            "input": "I_m, with one additional all-ones row when m=4; v_i=2^i (zero-based), M=2.",
            "prime": "[h,c] gives p=1+c*3^h with order witness 2. Stages use descending leaf bits.",
            "hashes": "UTF-8 decimal CSV lines ending LF. Denominators D for roots and D^2 for sums. "
                      "Input row or subset-mask order. Coordinates in increasing mask order on p1,...,pb, "
                      "including p0 exactly for odd masks.",
            "cases": cases}


if __name__ == "__main__":
    result = main()
    Path(__file__).with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(result["status"], result["script_sha256"])
