"""Exact toy checks of the leaf coding lemma, Python 3.10+ standard library.

All eight linear forms on the even leaves for b=4 are represented. This
tests the finite encoding and recovery, not the infinite descent theorem.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def transpose(A):
    return list(map(list, zip(*A, strict=True)))


def mul(A, B):
    columns = transpose(B)
    return [[sum(a*b for a, b in zip(row, col, strict=True))
             for col in columns] for row in A]


def gram(A):
    return mul(transpose(A), A)


def select(A, positions):
    return [[row[j] for j in positions] for row in A]


def identity(m):
    return [[int(i == j) for j in range(m)] for i in range(m)]


def local_inverse(A, q):
    """Produce the inverse over Q using pivots that are q-adic units."""
    m = len(A)
    table = [[Fraction(x) for x in a + b] for a, b in zip(A, identity(m), strict=True)]
    for j in range(m):
        pivot = next((i for i in range(j, m) if table[i][j].numerator % q), None)
        check(pivot is not None, "modular rank")
        table[j], table[pivot] = table[pivot], table[j]
        d = table[j][j]
        table[j] = [z/d for z in table[j]]
        for i in range(m):
            if i != j:
                u = table[i][j]
                table[i] = [a-u*b for a, b in zip(table[i], table[j], strict=True)]
    inv = [row[m:] for row in table]
    check(mul(A, inv) == identity(m), "exact inverse")
    check(all(z.denominator % q for row in inv for z in row), "local denominators")
    return inv


def code(good, m):
    """The first m columns stay fixed. The rest have positive CRT lifts."""
    N = prod(good)
    lifts = [[0]*m for _ in range(m)]
    positions = {}
    for q, slots in good.items():
        inside = [j for j in slots if j < m]
        missing = [i for i in range(m) if i not in inside]
        free = [j for j in slots if j >= m][:len(missing)]
        check(len(missing) == len(free), "completion capacity")
        positions[q] = inside + free
        weight = (N//q)*pow(N//q, -1, q)
        for row, j in zip(missing, free, strict=True):
            lifts[row][j-m] += weight
    A = [left + [z % N or N for z in right]
         for left, right in zip(identity(m), lifts, strict=True)]
    check(select(A, range(m)) == identity(m), "systematic part")
    check(all(0 <= x <= N for row in A for x in row), "positive lift upper bound")
    check(all(sum(col) > 0 for col in transpose(A)), "no zero column")
    return A, positions


def boundaries(good, m):
    # Exhaust all completions by unit vectors with the first m slots fixed.
    total = successes = 0
    for tail in product(range(m), repeat=m):
        labels = list(range(m)) + list(tail)
        total += 1
        successes += int(all(len({labels[j] for j in slots}) == m
                             for slots in good.values()))
    check(successes == 0, "unit-only completions should all fail in this example")
    # A repeated-unit matrix permits a genuine fractional competitor. The
    # old field contains sqrt(q). Only the bad slot i carries the i-th unit.
    q, i = 3, 1
    labels = list(range(m)) + [0]*m
    row = [int(j == i) for j in labels]
    check(i not in good[q] and all(row[j] == 0 for j in good[q]), "fractional slots")
    # Each of the q rows is row/sqrt(q). Compute its Gram by cancellation.
    alternative = [[Fraction(z, q) for z in rr] for rr in gram([row]*q)]
    check(alternative == gram([row]), "identical Gram despite row-count change")
    check(Fraction(1, q).denominator != 1, "nonintegral square")
    worst = min(map(len, good.values()))
    check(worst == m and worst < m+1, "one extra independent column is impossible")
    return {"unit_only_completions": total, "passing_unit_only_completions": successes,
            "fractional_counterexample": {"labels": labels, "bad_slot": i, "q": q,
                                         "competing_rows": q, "nonzero_entry": "1/sqrt(3)"},
            "fewest_integral_slots": worst,
            "rank_impossible_by_slot_count": m+1}


def main():
    b, m = 4, 4
    # The first three bits identify a leaf, the fourth fixes even parity.
    leaves = [j | ((j.bit_count() & 1) << (b-1)) for j in range(2*m)]
    check(sorted(leaves) == [j for j in range(2**b) if j.bit_count() % 2 == 0],
          "all even leaves")
    primes = [2, 3, 5, 7, 11, 13, 17, 19]
    check(len(set(primes)) == len(primes) and all(prime(q) for q in primes), "prime list")
    # The prime 2 has zero form. Multiples of the even prefix prime never
    # occur in high words. The old field may contain all these prime roots.
    forms = {q: i for i, q in enumerate(primes)}
    word_prefix = [prod(q for q, a in forms.items() if (a >> j) & 1) for j in range(b)]
    masks = []
    for leaf in leaves:
        mask = 1
        for j, f in enumerate(word_prefix):
            if (leaf >> j) & 1:
                mask = mask*f // gcd(mask, f)**2
        masks.append(mask)
    good = {q: [j for j, mask in enumerate(masks) if mask % q] for q in primes}
    check(len({tuple(slots) for slots in good.values()}) == 2*m, "all linear forms distinct")
    for q, a in forms.items():
        check(good[q] == [j for j, leaf in enumerate(leaves) if (leaf & a).bit_count() % 2 == 0],
              "kernel of the low form")
        check(len(good[q]) == (2*m if a == 0 else m), "kernel cardinality")
    A, slots = code(good, m)
    inv = {q: local_inverse(select(A, ix), q) for q, ix in slots.items()}
    check(all(set(slots[q]).issubset(good[q]) for q in primes), "valid places")
    # A toy integer matrix with pairwise strictly signed subset differences.
    X = [[1, 1, 1, 1], [2, 3, 2, 2], [5, 5, 6, 5], [11, 11, 11, 12]]
    Y = mul(X, A)
    g, h = gram(X), gram(Y)
    N0 = max(g[i][i] for i in range(m))
    N1 = max(h[i][i] for i in range(2*m))
    heights = []
    for Q in (prod(primes[1:]), prod(primes)):
        check(Q >= max(4*m*m*N0, 100*2**b), "prefix height assumption")
        check(max(map(max, A)) <= 2*Q and N1 <= 4*m*m*Q*Q*N0 <= Q**3,
              "coded height bound")
        odd = Q // gcd(Q, 2)
        check(odd % 2 and all(odd % q == 0 for q in primes[1:]), "odd shift divisor")
        heights.append({"Q": Q, "odd_part": odd, "Q_cubed": Q**3})
    # Include all row subsets, also the zero Gram and singular examples.
    subset_grams = []
    tests = 0
    for mask in range(1 << len(X)):
        rows = [row for i, row in enumerate(X) if (mask >> i) & 1] or [[0]*m]
        target = mul(rows, A)
        candidate = [[(-1)**i * v for v in row] for i, row in enumerate(reversed(target))]
        candidate.append([0]*(2*m))
        original, lifted = gram(rows), gram(candidate)
        check(lifted == mul(transpose(A), mul(original, A)), "encoded Gram")
        recovered = select(candidate, range(m))
        check(mul(recovered, A) == candidate and gram(recovered) == original,
              "Gram recovery including zero rows")
        for q in primes:
            actual = mul(select(candidate, slots[q]), inv[q])
            check(actual == recovered, "prime-specific recovery")
            tests += 1
        subset_grams.append((original, lifted))
    # Test the algebraic null relation without assuming a particular row count.
    T = identity(m) + [[0]*m for _ in range(m)]
    TA = mul(T, A)
    K = [[int(i == j)-TA[i][j] for j in range(2*m)] for i in range(2*m)]
    check(mul(A, K) == [[0]*(2*m) for _ in range(m)], "A(I-TA) = 0")
    for _, lifted in subset_grams:
        check(mul(transpose(K), mul(lifted, K)) == [[0]*(2*m) for _ in range(2*m)],
              "null relation from the Gram alone")
    signed = 0
    for (G, H), (G1, H1) in combinations(subset_grams, 2):
        for a, b1 in ((G, G1), (H, H1)):
            check(all(x < y for row, row1 in zip(a, b1, strict=True)
                      for x, y in zip(row, row1, strict=True)), "strict sign of every entry")
        signed += 1
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite toy model for local rank and Gram recovery. "
                      "No infinite descent, height asymptotics, or uniqueness certified."),
            "D": 2**b, "m": m, "even_leaves": leaves, "linear_forms": forms,
            "low_word_parts": word_prefix, "low_leaf_masks": masks,
            "invertible_slots_by_prime": slots, "coding_matrix": A,
            "input_norm_bound": N0, "coded_max_squared_norm": N1,
            "height_checks": heights, "subset_grams": len(subset_grams),
            "local_recoveries": tests, "strict_sign_pairs": signed,
            "boundaries": boundaries(good, m)}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
