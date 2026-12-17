"""Finite tests for research/open-directions/mq-critical-examples.md.

Python 3.10+, standard library. All logarithm comparisons use integer bounds.
Run with --check to compare a fresh result with the JSON next to this script.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path


# Each (h,c) specifies a prime c*2^h+1. The first supplies C_1, followed by
# A_i, B_i, C_i in order for each of the three further blocks.
CERTIFICATES = {
    F(1, 2): [(1255, 32801), (77, 32909), (79, 32831), (426, 44287), (124, 32995),
              (126, 32785), (654, 45823), (193, 33095), (195, 34007), (999, 47759)],
    F(3, 2): [(227, 33461), (75, 32831), (77, 32909), (176, 44023), (212, 33097),
              (214, 32785), (491, 45131), (552, 33337), (554, 35749), (1284, 43075)],
    F(31, 20): [(227, 33461), (79, 32831), (81, 32945), (182, 43759), (226, 33229),
                (228, 32935), (515, 47531), (601, 33545), (603, 33359), (1371, 47747)],
    F(8, 5): [(227, 33461), (89, 32795), (91, 32825), (174, 43879), (257, 33473),
              (259, 33737), (507, 44921), (693, 33461), (695, 33797), (1377, 43619)],
    F(9, 5): [(227, 33461), (102, 32965), (104, 32773), (200, 43813), (314, 32773),
              (316, 32887), (621, 45053), (908, 34441), (910, 33793), (1806, 43795)],
    F(2): [(227, 33461), (115, 32867), (117, 32771), (226, 43765), (376, 33223),
           (378, 33637), (745, 45743), (1160, 34093), (1162, 33385), (2310, 44557)],
}


def check(cond, label):
    if not cond:
        raise AssertionError(label)


def certify(h, c):
    n = (c << h)+1
    check(c % 2 and (1 << (2*h)) > n, "order certificate size")
    # Any prime divisor has ord(3) divisible by 2^h, hence exceeds sqrt(n).
    check(pow(3, (n-1)//2, n) == n-1, "order certificate")
    return n


def log_box(x):
    # Returns l and r with l <= log2(x) < r, without floating point arithmetic.
    v = (x**256).bit_length()-1
    return F(v, 256), F(v+1, 256)


def interval(y, old_logs, e, scale):
    lo, hi = old_logs
    left, right = log_box(y)
    check(left > e*hi+scale and right <= e*lo+scale+2, "prime size interval")


def xor(a, b):
    return a*b//gcd(a, b)**2


def constants(a):
    r = a/(3*a+2) if a < F(8, 5) else F(1, 4)
    lam = r/a
    delta = 1-2*r-lam
    check(lam >= F(1, 8) and delta > 0 and a*r < 1, "word and overlap exponents")
    check(F(2, 3)*(1+lam) >= 1-r, "ambient propagation")
    check((r+lam)/(1+lam) <= F(13, 37) < F(3, 8), "CRT exponent")
    if a > 1:
        check(delta*(1+a) > 1-1/a, "one earlier direction")
    if a < F(8, 5):
        check(a+r < 2, "small main word")
    else:
        check(r*(1+a)**2 > 1 and a*(1-2*r) <= 1, "two adjacent blocks")
    return r


def spaces(rank):
    out = {frozenset({0})}
    for v in range(1, 1 << rank):
        out |= {s | frozenset(w ^ v for w in s) for s in out if v not in s}
    return out


def trial(a):
    rho = constants(a)
    primes = [n for n in range(3, 68, 2) if all(n % j for j in range(2, isqrt(n)+1))]
    certs = [certify(h, c) for h, c in CERTIFICATES[a]]
    blocks = [(13, 17, certs[0], *primes[:4])]
    for j in range(3):
        blocks.append((*certs[1+3*j:4+3*j], *primes[6+4*j:10+4*j]))
    all_p = [p for block in blocks for p in block]
    check(len(all_p) == len(set(all_p)) == 28, "distinct primes")
    previous = 1
    words, queue, info, cumulative = [], [], [], [1]
    for i, block in enumerate(blocks):
        A, B, C, marker, private, s1, s2 = block
        P = prod(block)
        word = P
        if i:
            limits = log_box(previous)
            interval(A, limits, a*rho, 0)
            interval(B, limits, a*rho, 2)
            interval(C*prod(block[3:]), limits, a*(1-2*rho), 0)
            x = queue[i-1]
            word *= x
            for j, earlier in enumerate(blocks[:i]):
                word *= earlier[3]*earlier[0 if i-j <= 2 else 1]
            check(word//gcd(word, previous) == P, "fresh block")
            check(previous**a.numerator < P**a.denominator <=
                  256**a.denominator * previous**a.numerator, "growth")
        queue.extend((s1, s2))
        previous *= P
        cumulative.append(previous)
        words.append(word)
        info.append({"block": i+1, "P_bits": P.bit_length(),
                     "Q_bits": previous.bit_length(), "word_bits": word.bit_length()})
    vectors = [1]
    for w in words:
        vectors += [xor(d, w) for d in vectors]
    check(len(set(vectors)) == 16, "rank four")
    for i, block in enumerate(blocks):
        check([j for j, w in enumerate(words) if w % block[4] == 0] == [i],
              "private coordinate")
    counts = [0]*4
    for space in spaces(4):
        used = {p for p in all_p if any(vectors[v] % p == 0 for v in space)}
        k = next((j for j, block in enumerate(blocks) if not set(block) <= used), None)
        if k is None or k == 0:
            continue
        prefix = prod(used)
        missing = words[k]//gcd(words[k], prefix)
        check(missing > 1 and prod(blocks[k]) % missing == 0, "outside support")
        check(prefix % cumulative[k] == 0, "covered earlier blocks")
        check(missing**a.denominator <= 256**a.denominator * prefix**a.numerator,
              "prefix obstruction")
        counts[k] += 1
    check(sum(counts) > 0, "nonempty prefix check")
    # Partition the factors of d by their incidences in the original words
    # through k. These rows alone suffice to preclude the last-block criterion.
    profile_records = []
    for k in range(1, 4):
        ratios = []
        for d in vectors[1 << k:1 << (k+1)]:
            check(2*max(words[:k+1]) <= d**3, "tested rows below cutoff")
            j = (k+1)//2-1
            check(1 < gcd(d, words[j]) < d, "proper split")
            groups = {}
            for p in all_p:
                if d % p == 0:
                    key = tuple(w % p == 0 for w in words[:k+1])
                    groups[key] = p*groups.get(key, 1)
            check(prod(groups.values()) == d, "partition")
            for key, v in groups.items():
                check(prod(blocks[key.index(True)]) % v == 0, "one original block")
            J = max(groups.values())
            check(J < (d//J)**128, "no eligible last block at exponent 128")
            # A rational upper bound on log(J)/log(d), rounded up to permille.
            ratios.append((1000*J.bit_length()+d.bit_length()-2)//(d.bit_length()-1))
        profile_records.append({"highest_block": k+1, "words": len(ratios),
                                "max_log_ratio_upper_permille": max(ratios)})
    return {"alpha": str(a), "rho": str(rho), "lambda": str(rho/a),
            "blocks": info, "prefix_checks_by_first_missing_block": counts,
            "last_block_obstruction": profile_records}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    tests = [trial(a) for a in CERTIFICATES]
    data = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
            "scope": ("Finite checks only. Four real prime blocks per example. The "
                      "log-ratio bound uses only the indicated original rows. No "
                      "asymptotic, infinite-tower or uniqueness conclusions are tested."),
            "prefix_tests": sum(sum(t["prefix_checks_by_first_missing_block"]) for t in tests),
            "last_block_tests": sum(row["words"] for t in tests
                                    for row in t["last_block_obstruction"]),
            "examples": tests}
    path = script.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == encoded, "saved JSON or script hash changed")
    else:
        path.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
