"""Exact packet and sign calculations for mq-minimum-packets.md, Python 3.10+."""

from __future__ import annotations

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path

# A dictionary encodes a rational linear combination of positive square roots.
Radical = dict[int, F]
OLD = (2, 3, 5, 7)
NEW = (11, 13, 17)


def check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def xor(a: int, b: int) -> int:
    return a*b//gcd(a, b)**2


def add(*args: Radical) -> Radical:
    out: Radical = {}
    for z in args:
        for d, a in z.items():
            out[d] = out.get(d, F(0))+a
    return {d: a for d, a in out.items() if a}


def times(x: Radical, y: Radical) -> Radical:
    return add(*({xor(d, e): a*b*gcd(d, e)} for d, a in x.items() for e, b in y.items()))


def scale(x: Radical, k) -> Radical:
    return {d: F(a*k) for d, a in x.items() if a*k}


def flip(x: Radical, signs: int) -> Radical:
    return {d: a*(-1)**sum(d % p == signs % p == 0 for p in OLD+NEW)
            for d, a in x.items()}


def rho(signs: int) -> int:
    return 1 if sum(signs % p == 0 for p in OLD[:3]) <= 1 else -1


def masks(primes):
    return [prod(p for p, chosen in zip(primes, bits, strict=True) if chosen)
            for bits in product((False, True), repeat=len(primes))]


def norm_old(x: Radical) -> F:
    n = {1: F(1)}
    for e in masks(OLD):
        n = times(n, flip(x, e))
    check(set(n) <= {1}, "rational norm")
    return n.get(1, F(0))


def packet_identities() -> dict:
    # The two relative generators have squares 7*11*13 and 3*11*17.
    D, c, f = 11*13, 11*17, 13*17
    check(xor(D, c) == f and c*f == D*17**2 and 17**2 >= D, "paired support")
    a, b = 7*D, 3*c
    check(a % 4 == b % 4 == 1, "integral half sums")
    z = scale(times({1: 1, a: 1}, {1: 1, b: 1}), F(1, 4))
    check(z == {1: F(1, 4), a: F(1, 4), b: F(1, 4), 21*f: F(11, 4)}, "expansion")
    coeff = {}
    for d, value in z.items():
        new = gcd(d, prod(NEW))
        coeff[new] = {d//new: value}
    check(set(coeff) == {1, D, c, f}, "code support")
    for u, coef in coeff.items():
        # Project by averaging the full eight-element new sign group.
        total = {}
        for v in masks(NEW):
            chi = flip({u: 1}, v)[u]
            total = add(total, scale(flip(z, v), chi))
        check(total == times({u: 8}, coef), "Fourier projection")
        check(all((4*x).denominator == 1 for x in coef.values()), "common denominator")
    principal = add(coeff[1], times({D: 1}, coeff[D]))
    other = add(times({c: 1}, coeff[c]), times({f: 1}, coeff[f]))
    check(add(principal, other) == z, "two packets")
    averaged = 0
    for old in masks(OLD):
        for branch in (1, -1):
            values = [old*new for new in masks(NEW) if flip({D: 1}, new)[D] == branch]
            check(len(values) == 4, "branch size")
            lhs = add(*(flip(times(z, z), v) for v in values))
            rhs = scale(flip(add(times(principal, principal), times(other, other)), values[0]), 4)
            check(lhs == rhs, "conditional orthogonality")
            averaged += 1

    # A two-entry column with old squared norm g gives (3) at both new characters.
    x, y = {1: F(2), 2: F(1)}, {1: F(3), 3: F(-1)}
    g = add(scale(times(x, x), c), scale(times(y, y), f))
    check(c**16*norm_old(x)**2 <= norm_old(g), "geometric bound 1")
    check(f**16*norm_old(y)**2 <= norm_old(g), "geometric bound 2")
    return {"new_primes": NEW, "projections": sorted(coeff), "paired_external_factor": 17,
            "common_denominator": 4, "means_at_fixed_old_signs_and_branch": averaged,
            "two_entry_old_norm_field_norm": str(norm_old(g))}


def majority() -> dict:
    # c=187, f=221 and W=7. Test the determinant estimate's exact cancellation.
    c, f, W = 187, 221, 7
    A = {1: F(1), 2: F(1)}
    Zf = {1: F(1), 3: F(1)}
    B = times({W: 1}, Zf)
    root = {c*W: F(1)}

    def error(mask: int) -> Radical:
        return add(times(root, flip(A, mask)), scale(times({f: 1}, flip(B, mask)), -rho(mask)))

    changed = []
    nonzero = []
    cancellations = 0
    for p in OLD:
        J = add(times(A, flip(B, p)), scale(times(flip(A, p), B), -1))
        nonzero.append(bool(J))
        diff = 0
        for mask in masks(OLD):
            moved = xor(mask, p)
            if rho(mask) != rho(moved):
                diff += 1
                continue
            left = add(times(error(mask), flip(B, moved)),
                       scale(times(error(moved), flip(B, mask)), -1))
            check(left == times(root, flip(J, mask)), "determinant cancellation")
            cancellations += 1
        changed.append(diff)
        if J:
            check(abs(norm_old(J)) >= 1, "nonzero integral determinant")
    check(changed == [8, 8, 8, 0] and any(nonzero), "majority influences")
    check(sum(rho(v) == 1 for v in masks(OLD)) == 8, "constant-ratio alternative")
    return {"old_primes": OLD, "old_embeddings": 16, "majority_changes_by_flip": changed,
            "nonzero_determinants": nonzero, "same_majority_identities": cancellations}


def exponents() -> dict:
    # Units are 1/10,000. The support denominators have an asymptotic o(1) loss.
    large, small = 5400, 300
    determinant_twice = 3*large+small+100-10000
    check(determinant_twice == 6600 < 10000, "nonprincipal pair")
    check(large+small+50-5000 == 750 < 5000, "constant ratio")
    check(2*small < 10000, "isolated projection")
    check(2*200+5200 == 5600 < 10000, "intermediate packet")
    N, T, slope = 30, 60, 5050
    check(N+2*slope == 10130 < 10200, "house")
    check(N+T+slope == 5140 < 5200, "geometric mean")
    check(100+N//2+slope == 5165 < large, "all embeddings")
    check(100+N//2+T == 175 < small, "small branch")
    recovery = [N+T+(100+200)//2-5000, N+2*T+100-10000]
    check(max(recovery) < 0, "two recovery exponents")
    return {"units": "1/10000", "determinant": determinant_twice//2,
            "house": N+2*slope, "geometric_mean": N+T+slope, "recovery": recovery}


def prime_at(n: int) -> tuple[int, int]:
    """A prime in (2^n,2^(n+1)), via trial division or a Proth witness."""
    if n <= 20:
        for p in range((1 << n)+1, 1 << (n+1), 2):
            if all(p % a for a in range(3, isqrt(p)+1, 2)):
                return p, 0
    s = n//2+2
    start = (1 << (n-s))+1
    for k in range(start, 1 << (n+1-s), 2):
        p = (k << s)+1
        # Each prime divisor then has multiplicative group order divisible
        # by 2^s, which exceeds sqrt(p). This certifies primality.
        for a in (3, 5, 7, 11, 13, 17, 19):
            if pow(a, (p-1)//2, p) == p-1:
                check(1 << (2*s) > p and k % 2 == 1, "Proth size condition")
                return p, a
    raise AssertionError("no certified prime found in this test interval")


def family() -> dict:
    packets = []
    small = [[1, 1, 1]]
    big = []
    prime_log = []
    prefix = 1
    introduced = []
    for i in range(1, 6):
        groups = []
        for start in (10*i*i+3, 10*i):
            group = []
            for n in range(start+1, start+4):
                p, a = prime_at(n)
                check(1 << n < p < 1 << (n+1), "interval")
                group.append(p)
                prime_log.append([n, p, a])
            groups.append(group)
        p, z = groups
        big.append(p)
        small.append(z)
        parent = 0 if i == 1 else isqrt(i)
        u = [p[j]*z[j]*small[parent][j] for j in range(3)]
        words = [u[j]*u[k] for j, k in combinations(range(3), 2)]
        P = prod(p+z)
        check(xor(words[0], words[1]) == words[2] and gcd(P, prefix) == 1, "rank two")
        projections = [gcd(w, P) for w in words]
        check(1 < projections[0] < projections[1] < projections[2], "minimum")
        check(all(c*xor(c, projections[0]) >= projections[0]**2 for c in projections[1:]),
              "nonprincipal projected pair")
        for earlier, q in enumerate(introduced, start=1):
            expected = small[parent][0]*small[parent][1] if parent <= earlier else 1
            check(gcd(words[0], q) == expected, "old prefix mask")
        prefix *= P
        introduced.append(prefix)
        packets.append([1]+words)
    seen = set()
    for parts in product(*packets):
        d = 1
        for word in parts:
            d = xor(d, word)
        check(d not in seen, "unexpected relation")
        seen.add(d)
        for i, primes in enumerate(big):
            used = sum(d % p == 0 for p in primes)
            check(used == (2 if parts[i] != 1 else 0), "triangle support")
    check(len(seen) == 4**len(packets), "finite rank")
    # Separate integer endpoint checks of (1) at late indices, using only
    # the dyadic bounds, not constructing primes in these very large ranges.
    for i in range(120, 241):
        check(100*(20*i+8) < 20*i*i, "marker upper bound versus projected minimum")
    return {"packets": len(packets), "square_classes": len(seen),
            "trial_primes": sum(a == 0 for _, _, a in prime_log),
            "proth_primes": sum(a != 0 for _, _, a in prime_log),
            "certificate_table_sha256": sha256(json.dumps(prime_log).encode()).hexdigest(),
            "late_dyadic_exponent_checks": 121}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Finite exact checks of projections, majority cancellation, "
                      "rational exponents and five rank-two packets. The finite prefix "
                      "need not satisfy asymptotic cutoffs. No test of the matrix input, "
                      "all representations or the infinite tower theorem."),
            "relative_expansion": packet_identities(), "majority": majority(),
            "exponents": exponents(), "rank_two_family": family()}
    target = source.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == encoded, "stored JSON or source hash changed")
    else:
        target.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
