"""Moving exception sets for private descent. Python 3.10+, standard library."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path


def check(test, message):
    if not test:
        raise ValueError(message)


def next_prime(n):
    p = n+1
    while p % 4 != 1 or any(p % d == 0 for d in range(2, isqrt(p)+1)):
        p += 1
    return p


def selected(mask, n):
    return [j for j in range(n) if mask >> j & 1]


def xor(a, b):
    return a*b//gcd(a, b)**2


def model():
    groups, b = 4, 3
    n = groups*3
    primes = []
    p = 100
    for _ in range(n):
        p = next_prime(p)
        primes.append(p)
    p *= p
    words, bundles, first = [], [], []
    for j in range(groups):
        x, y, z = primes[3*j:3*j+3]
        p1 = next_prime(p)
        p = next_prime(p1)
        check(x < y < 4096*x and y < z and p1 > x*x and p > z*z, "model inequalities")
        first.append(x)
        words.extend((p1*x, y*x*z, p*z))
        bundles.append([x, y, z, p1, p])
    check(len(set(sum(bundles, []))) == 5*groups, "prime disjointness")
    A = [gcd(w, lcm(*(words[:i]+words[i+1:]))) for i, w in enumerate(words)]
    J = [w//a for w, a in zip(words, A)]
    for j, (x, y, z, p1, p2) in enumerate(bundles):
        check(A[3*j:3*j+3] == [x, x*z, z] and J[3*j:3*j+3] == [p1, y, p2],
              "actual shared and private factors")
        check(y < 4096*lcm(*A[:3*j+1]), "cumulative obstruction")

    # Relative order of the four middle words only. A decreasing order
    # exists on a finite set and must not be rejected by this test.
    ascents, decreasing = 0, 0
    for order in permutations(range(groups)):
        shared = 1
        seen = set()
        hits = 0
        for j in order:
            if j-1 in seen:
                check(shared >= A[3*(j-1)+1] > J[3*j+1], "neighboring groups")
                hits += 1
            shared = lcm(shared, A[3*j+1])
            seen.add(j)
        if not hits:
            check(order == tuple(reversed(range(groups))), "decreasing finite order")
            decreasing += 1
        ascents += hits
    check(decreasing == 1, "one finite decreasing order")

    subsets = [selected(mask, n) for mask in range(1 << n)]
    d = [1]
    for mask, I in enumerate(subsets[1:], 1):
        d.append(xor(d[mask & (mask-1)], words[I[0]]))
    check(len(set(d)) == 1 << n, "independent words")
    obstructed = 0
    for pool in subsets[1:]:
        shared_union = lcm(*(A[i] for i in pool))
        for j in {i//3 for i in pool}:
            i = 3*j+1
            bound = max(gcd(A[i], A[h]) for h in pool)
            check(bound >= first[j] and gcd(A[i], shared_union) % bound == 0,
                  "single intersection and union")
            check(J[i] < 4096*bound, "obstruction on touched group")
            obstructed += 1

    types, checks, exceptions, mixed = 0, 0, 0, 0
    for mask in range(1 << groups):
        if mask.bit_count() > b:
            continue
        types += 1
        selected_groups = selected(mask, groups)
        S = prod(first[j] for j in selected_groups)
        bad = {3*j+1 for j in selected_groups}
        e = [Fraction(J[i], gcd(S, A[i])) for i in range(n)]
        for j, (x, y, z, p1, p2) in enumerate(bundles):
            check(e[3*j] >= Fraction(p1, x) and e[3*j+2] == p2, "nonexceptional lower bounds")
            check(e[3*j+1] == (Fraction(y, x) if 3*j+1 in bad else y), "moving exceptions")
        heights = [Fraction(w, gcd(w, S)**2) for w in d]
        for mask_I, I in enumerate(subsets):
            checks += 1
            check(heights[mask_I] >= prod(e[i] for i in I), "private product lower bound")
            F = [i for i in I if i in bad]
            if not F:
                continue
            mask_F = sum(1 << i for i in F)
            if mask_I == mask_F:
                exceptions += 1
                predicted = prod(Fraction(bundles[i//3][1]*bundles[i//3][2], first[i//3])
                                 for i in F)
                check(heights[mask_I] == predicted > prod(bundles[i//3][2] for i in F),
                      "exceptional subset height")
            else:
                mixed += 1
                check(heights[mask_F] <= d[mask_I ^ mask_F]*heights[mask_I],
                      "remove bounded factors")
    return {"group_entries_X_Y_Z_P1_P2": bundles, "words": n, "b": b,
            "nonempty_pools": len(subsets)-1, "pool_group_obstructions": obstructed,
            "neighboring_ascents_across_middle_orders": ascents,
            "finite_decreasing_orders": decreasing,
            "types": types, "support_subsets": len(subsets), "product_checks": checks,
            "nonempty_exception_subsets_across_types": exceptions, "mixed_checks": mixed}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    out = source.with_suffix(".json")
    record = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
              "scope": ("Finite arithmetic model only. No test of infinite limits, "
                        "field descent or uniqueness of Gram representations."),
              "model": model()}
    data = (json.dumps(record, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(data == out.read_bytes(), "saved record or source hash changed")
    else:
        out.write_bytes(data)
    print(record["status"], record["script_sha256"])


if __name__ == "__main__":
    main()
