"""Exact finite tests for mq-signed-descent.md, Python 3.10+ standard library.

The code enumerates small square-class spaces, Boolean signs and one finite
coset expansion. It does not check the infinite-field or asymptotic theorems.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, gcd, isqrt, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def xor(a, b):
    return a * b // gcd(a, b) ** 2


def classes(basis):
    words = [1]
    for a in basis:
        words.extend([xor(d, a) for d in words])
    check(len(set(words)) == len(words), "independent square classes")
    return words


def mask_sign(mask, point):
    return (-1) ** ((mask & point).bit_count())


def cut_table(name, supports):
    primes = sorted(set().union(*map(set, supports)))
    check(all(p > 2 and all(p % a for a in range(2, isqrt(p) + 1))
              for p in primes), "odd primes")
    check(all(len(row) == len(set(row)) for row in supports), "squarefree")
    basis = [prod(s) for s in supports]
    words = sorted(classes(basis))
    # Use exp(lambda) and powers instead of floating-point logarithms.
    costs = {p: min(e for e in words if e % p == 0) for p in primes}
    pairs = {d: [] for d in words[1:]}
    for e, f in combinations(words, 2):
        t = gcd(e, f)
        if t < min(e, f):
            pairs[xor(e, f)].append(t)
    table = []
    for d in words[1:]:
        endpoints = [costs[p] for p in primes if d % p == 0]
        lo, hi = min(endpoints), max(endpoints)
        factors = []
        for e in words:
            u = gcd(d, e)
            if 1 < u < d:
                v, t = d // u, e // u
                check(gcd(t, d) == 1 and t * v in words, "paired endpoint")
                check(d * t**2 >= lo * hi, "lambda product bound")
                factors.append(t)
        check(sorted(factors) == sorted(2 * pairs[d]), "cut enumeration")
        minimum = min(factors, default=None)
        cut = minimum is None or minimum**16 >= d
        sufficient = (lo * hi)**8 >= d**9
        check(not sufficient or cut, "lambda implies the cut bound")
        table.append([d, minimum, lo, hi, cut, sufficient])
    return {"name": name, "basis": basis, "rank": len(basis),
            "lambda_exponentials": {str(p): costs[p] for p in primes},
            "rows": table}


def majority(h):
    size = 1 << h
    rho = [1 if 2 * g.bit_count() < h else -1 for g in range(size)]
    check(sum(rho) == 0, "balanced majority")
    flip = [sum(rho[g] != rho[g ^ (1 << j)] for g in range(size)) for j in range(h)]
    check(all(count == 2 * comb(h - 1, h // 2) for count in flip),
          "majority influence")
    return {"h": h, "embeddings": size, "positive": size // 2,
            "changed_per_generator": flip[0], "theta": str(Fraction(flip[0], size))}


def multiply(a, b):
    """Multiply formal rational linear combinations of positive square roots."""
    out = {}
    for k, x in a.items():
        for l, y in b.items():
            e = xor(k, l)
            out[e] = out.get(e, 0) + gcd(k, l) * x * y
    return {k: v for k, v in out.items() if v}


def add(a, b, sign=1):
    out = a.copy()
    for k, y in b.items():
        out[k] = out.get(k, 0) + sign * y
    return {k: v for k, v in out.items() if v}


def coset_certificate():
    # H uses composite radicands. Neither old support a0=3*7 nor 3*13
    # belongs to V_H, and the two share the old prime 3.
    roots = [3 * 5, 7 * 11, 13 * 17]
    d = 19 * 23
    extra = [3 * 7 * 19 * 29, 3 * 13 * 31]
    small = classes(roots)
    basis = roots + [d] + extra
    all_words = classes(basis)
    big = {a: i for i, a in enumerate(all_words)}
    old = {a: i for i, a in enumerate(small)}
    index = len(small)
    old_product = prod(roots)
    # All coefficients are nonzero integers. The signs are not random.
    coeff = {e: (-1)**i * (i + 1) for i, e in enumerate(all_words)}

    def conjugate(a, sigma):
        return {k: v * mask_sign(old[k], sigma) for k, v in a.items()}

    def norm(a):
        out = {1: 1}
        for g in range(index):
            out = multiply(out, conjugate(a, g))
        check(not out or list(out) == [1], "rational norm")
        return out.get(1, 0)

    recovered = {}
    certs = []
    overlap = 0
    for anchor in classes(extra):
        a0 = gcd(anchor, old_product)
        u = gcd(anchor, d)
        t, v = anchor // (a0 * u), d // u
        check(gcd(t, old_product * d) == 1, "outside part")
        A, B = {}, {}
        for h in small:
            a = xor(a0, h)
            quotient = Fraction(gcd(a, a0), a0)
            check(quotient**2 * h * a0 == a, "old ratio")
            A[h] = quotient * coeff[a * t * u]
            B[h] = quotient * coeff[a * t * v]
            overlap += int(quotient != 1)
        check(all((a0 * c).denominator == 1 for c in [*A.values(), *B.values()]),
              "denominators cleared by a0")
        inside = add(A, multiply({d: Fraction(1, u)}, B))
        group = multiply({anchor: 1}, inside)
        expected = {e: coeff[e] for e in all_words if big[e] // (2 * index)
                    == big[anchor] // (2 * index)}
        check(group == expected, "reconstruction with old overlap")
        check(set(group).isdisjoint(recovered), "disjoint cosets")
        recovered.update(group)
        # In H check A*tau(B)-tau(A)*B, including exact norms after clearing.
        norms = []
        for j in range(len(roots)):
            tau = 1 << j
            w = add(multiply(A, conjugate(B, tau)),
                    multiply(conjugate(A, tau), B), -1)
            check(conjugate(w, tau) == {k: -x for k, x in w.items()},
                  "alternating difference")
            cleared = multiply({1: a0**2}, w)
            check(all(x.denominator == 1 for x in cleared.values()), "cleared W")
            value = norm(cleared)
            check(bool(value) == bool(w), "norm detects zero")
            norms.append(str(value))
        check(any(x != "0" for x in norms), "non-rational ratio case")
        certs.append({"anchor": anchor, "a0": a0, "t": t, "u": u, "v": v,
                      "norms_of_a0_squared_W": norms})
    check(recovered == coeff and overlap > 0, "complete expansion")

    # Condition on the H signs and on the sign of sqrt(d). Averaging over
    # the two remaining signs kills precisely the cross-coset products.
    fixed = 2 * index
    for a, b in product(range(len(all_words)), repeat=2):
        avg = sum(mask_sign(a ^ b, x * fixed) for x in range(len(certs)))
        check(avg == len(certs) * int(a // fixed == b // fixed),
              "conditional character orthogonality")
    return {"basis": basis, "H_basis": roots, "d": d, "classes": len(all_words),
            "old_ratios_not_one": overlap, "cosets": certs,
            "ordered_character_pairs": len(all_words)**2}


def main():
    blocks = [
        cut_table("one composite generator", [(5, 13)]),
        cut_table("simplex of rank three",
                  [tuple(p for i, p in enumerate((5, 13, 17, 29, 37, 41, 53), 1) if i & bit)
                   for bit in (1, 2, 4)]),
        cut_table("three small external factors",
                  [(1009, 1013, 1019), (1009, 3), (1013, 5), (1019, 7)]),
        cut_table("chain prefix", [(3, 5, 13), (5, 7, 17), (7, 11, 19)]),
    ]
    check(any(cut and not sufficient for item in blocks for *_, cut, sufficient in item["rows"]),
          "strict example for sufficient condition")
    check(any(not row[-2] for item in blocks for row in item["rows"]), "a failed cut test")
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Finite exact checks only. No asymptotic or infinite-field certification.",
            "row_keys": ["d", "M(d) or null for infinity", "exp(min lambda)",
                         "exp(max lambda)", "M(d)^16 >= d", "exp(8*(min+max)) >= d^9"],
            "nontrivial_words": sum(len(item["rows"]) for item in blocks),
            "blocks": blocks,
            "majority": [majority(h) for h in range(1, 16, 2)],
            "coset_certificate": coset_certificate()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
