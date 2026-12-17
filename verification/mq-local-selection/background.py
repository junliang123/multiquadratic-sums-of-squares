"""Exact finite examples for mq-background.md, using the Python 3.10+ stdlib.

The small main blocks test masks and coordinate supports. Only the auxiliary
top block is grown to the theorem's 256th power threshold.
"""

from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def primes_up_to(n):
    sieve = bytearray([1])*(n+1)
    for p in range(2, isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n+1:p] = bytes((n-p*p)//p+1)
    return [p for p in range(2, n+1) if sieve[p]]


def xor(x, y):
    return x*y // gcd(x, y)**2


def sums(words):
    result = [1]
    for x in words:
        result += [xor(x, y) for y in result]
    return result


def choose_masks(blocks, words, start):
    # Orient the last word, changing all older incidences at each step.
    W = start
    turned = []
    for j in reversed(range(len(blocks))):
        P = prod(blocks[j])
        if gcd(W, P)**2 < P:
            W = xor(W, words[j])
            turned.append(j+1)
    data, a = [], 1
    for j, block in enumerate(blocks):
        P = prod(block)
        H = gcd(W, P)
        check(H**2 >= P, "top overlap has at least half the log weight")
        tails = sums(words[j+1:])
        divisors = sorted(sums([p for p in block if H % p == 0]))
        good = []
        for u in divisors:
            minimum = min(P//gcd(P, xor(u, s)) for s in tails)
            if minimum**8 >= P:
                good.append((minimum, u))
        check(good, "one background divisor for all suffixes")
        minimum, selected = max(good)
        a *= selected
        data.append({"layer": j+1, "primes": block, "overlap": H,
                     "masks_tested": len(divisors), "masks_passing": len(good),
                     "suffixes_per_mask": len(tails), "selected_divisor": selected,
                     "minimum_complement": minimum,
                     "minimum_without_background": min(P//gcd(P, s) for s in tails)})
    check(data[0]["minimum_without_background"] == 1, "unshifted obstruction")
    check(a > 1 and W % a == 0 and gcd(a, 390) == 1, "mask uses no prefix prime")
    for j, block in enumerate(blocks):
        P = prod(block)
        minimum = min(P//gcd(P, xor(a, s)) for s in sums(words[j+1:]))
        check(minimum == data[j]["minimum_complement"], "product of all masks")
    for p in (2, 3, 5, 13):
        check(sum(xor(a, s) % p != 0 for s in sums(words)) >= 4, "integral leaves")
    return W, a, {"initial_top_old_part": start, "flipped_layers": turned,
                  "final_top_old_part": W, "background": a, "local": data}


def dispersed_block(primes):
    # One separate block where the variance criterion is already effective.
    block = primes[:256]
    P = prod(block)
    check(block[-1]**(16*8) < P, "16*2^3*eta < 1")
    overlap, chosen = prod(block[64:]), prod(block[64::2])
    tails = sums([prod(block[:128]), prod(block[::3]), prod(block[1::5])])
    minimum = min(P//gcd(P, xor(s, chosen)) for s in tails)
    check(overlap**2 >= P and overlap % chosen == 0 and minimum**8 >= P,
          "dispersed block mask")
    return {"first_prime": block[0], "last_prime": block[-1], "number_of_primes": len(block),
            "selection": "All primes 1 mod 4 in the stated interval, increasing. "
                         "Overlap from index 64, take every second prime there.",
            "suffixes": len(tails), "minimum_complement": minimum,
            "variance_test": "max_prime^(16*8) < P"}


def local_equivalence(all_primes, W, a):
    counts = {"in_background": 0, "in_W_only": 0, "outside_W": 0}
    for p in all_primes:
        in_a, in_W = int(a % p == 0), int(W % p == 0)
        key = "in_background" if in_a else "in_W_only" if in_W else "outside_W"
        # v is twice the valuation of X. Test the two input constraints
        # after the squared norm of U-aV has forced U=aV.
        for v in range(-7, 8):
            pair = v+2*in_a >= 0 and v >= -in_W
            check(pair == (v >= -in_a), "exact intersection of the two local constraints")
            counts[key] += 1
    check(all(counts.values()), "all three local types")
    return counts


def top_round(Q, W, a, fresh):
    threshold = Q**256
    P, count = 1, 0
    while P < threshold:
        P *= fresh[count]
        count += 1
    check(gcd(Q, P) == 1 and Q % W == 0 and W % a == 0, "disjoint top support")
    d = P*W
    check(d % 4 == 1 and W % 2 == 1 and Q % 4 == 2, "parity and odd units")
    N, M, odd = Q**5, Q**8, Q//2
    limit = isqrt(d)+16*N*Q
    c = ((limit//odd+1) | 1)*odd
    check(c > limit >= c-2*odd and c % W == 0 and (c*c-d) % 4 == 0, "top shift")
    check((c-16*N*Q)**2 > d and (c-2*(M-1))**2 <= d, "two-branch margin")
    check(4*N*M*(isqrt(d)+1+M) < P, "cleared diagonal error is below one")
    check(2*N*(M*M+P*Q) <= (P*Q)**3, "output height")
    # Competing U=a*z and V=v in a finite three-row integer box.
    # Compare both coefficients of 4*||U+(c+sqrt(d))*V/2||^2.
    vectors = list(product(range(-2, 3), repeat=3))
    target = (1, 2, -1)
    norm = sum(x*x for x in target)
    base = 4*a*a
    cross = 4*a*c
    top = c*c+d
    accepted = 0
    for z, v in product(vectors, repeat=2):
        zz, vv = sum(x*x for x in z), sum(x*x for x in v)
        zv = sum(x*y for x, y in zip(z, v, strict=True))
        same = (base*(zz-norm)+cross*(zv-norm)+top*(vv-norm) == 0
                and 2*a*(zv-norm)+c*(vv-norm) == 0)
        check(same == (v == z and vv == norm), "top pair and rank-one identity")
        accepted += int(same)
    check(accepted > 0, "nonempty recovered box")
    return d, c, {"old_Q": Q, "fresh_prime_count": count, "first_prime": fresh[0],
                  "last_prime": fresh[count-1], "P_bits": P.bit_length(),
                  "construction": "Successive primes 1 mod 4, stopping at P >= Q^256.",
                  "c_bits": c.bit_length(), "input_pair_box": "U=a*z, V=v, z,v in [-2,2]^3",
                  "target_X": target, "tested_pairs": len(vectors)**2,
                  "accepted_pairs": accepted}


def multiply(x, y, radicals):
    # Basis beta_I is the product of the indicated roots, also when the
    # underlying squarefree integers share prime factors.
    result = {}
    for i, u in x.items():
        for j, v in y.items():
            factor = prod(d for k, d in enumerate(radicals) if (i & j) >> k & 1)
            result[i ^ j] = result.get(i ^ j, 0)+u*v*factor
    return result


def subgroups(size):
    stack, seen = [{0}], {frozenset([0])}
    while stack:
        H = stack.pop()
        yield H
        for x in range(1, size):
            larger = H | {h ^ x for h in H}
            key = frozenset(larger)
            if key not in seen:
                stack.append(larger)
                seen.add(key)


def supports(words, d, c, a):
    # Positive multiples of the path coefficients give the same support.
    # Use positive test coefficients on every leaf, then include L_*^2.
    radicals = words+[d]
    k = len(words)
    total = {}
    for J in range(1 << k):
        leaf = {0: 1}
        for j in range(k):
            if J >> j & 1:
                leaf = multiply(leaf, {0: 2*j+1, 1 << j: 1}, radicals)
        check(set(leaf) == {i for i in range(1 << k) if i & J == i}, "leaf subsets")
        for i, x in leaf.items():
            total[i] = total.get(i, 0)+x
    main = multiply(total, total, radicals)
    L = {0: 2*a+c, 1 << k: 1}
    L2 = multiply(L, L, radicals)
    check(L2 == {0: (2*a+c)**2+d, 1 << k: 2*(2*a+c)}, "both coefficients of 4L_*^2")
    alpha = multiply(main, L2, radicals)
    size = 1 << (k+1)
    check(set(alpha) == set(range(size)) and min(alpha.values()) > 0, "full positive support")
    negative = multiply(alpha, {i: -x for i, x in alpha.items()}, radicals)
    check(set(negative) == set(alpha) and max(negative.values()) < 0, "negative product")
    count = 0
    for H in subgroups(size):
        restricted = {tuple((i & h).bit_count() % 2 for h in sorted(H)) for i in alpha}
        check(len(restricted) == len(H), "every restricted character occurs")
        count += 1
    check(count == 67, "all subgroups of the four-dimensional binary space")
    return {"leaf_count": 1 << k, "main_coordinates": len(main), "final_coordinates": len(alpha),
            "negative_product_coordinates": len(negative), "subgroups_checked": count,
            "scope": "Positive test coefficients on the main paths, actual top multiplier."}


def main():
    primes = [p for p in primes_up_to(200000) if p > 100 and p % 4 == 1]
    blocks = [primes[8*j:8*(j+1)] for j in range(3)]
    p, q, r = map(prod, blocks)
    words = [65*p, p*q, 65*prod(blocks[0][::2])*prod(blocks[1][1:])*r]
    Q = 390*p*q*r
    check(all(w % 4 == 1 and (w % 5 == 0) == (w % 13 == 0) for w in words),
          "fixed finite color kernel")
    W, a, masks = choose_masks(blocks, words, prod(block[0] for block in blocks))
    d, c, top = top_round(Q, W, a, primes[24:])
    check((d % 5 == 0) == (d % 13 == 0), "auxiliary word remains in color kernel")
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite masks and local conditions, top recovery in an integer box, "
                      "and signs of radical coordinates. Only the top block is grown to Q^256. "
                      "No infinite families or unrestricted representations are tested."),
            "prefix_Q": 390, "main_words": words, "masks": masks,
            "large_block": dispersed_block(primes),
            "twice_valuation_tests": local_equivalence([2, 3, 5, 13]+primes[:24], W, a),
            "top": top, "supports": supports(words, d, c, a)}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
