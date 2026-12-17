"""Finite checks for research/open-directions/mq-window-examples.md.

Run with Python 3.10+ and --check to compare with the stored JSON. All prime
and power tests use integer arithmetic. No infinite claim is inferred.
"""
from __future__ import annotations

import argparse
import json
from collections import deque
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def odd_primes(limit):
    sieve = bytearray(b"\1")*(limit+1)
    for d in range(2, isqrt(limit)+1):
        if sieve[d]:
            sieve[d*d::d] = b"\0"*((limit-d*d)//d+1)
    for p in range(3, limit+1, 2):
        if sieve[p]:
            yield p


def subspaces(rank):
    spaces = {frozenset({0})}
    for v in range(1, 1 << rank):
        spaces |= {s | frozenset(w ^ v for w in s) for s in spaces if v not in s}
    return spaces


def integer_tower():
    # log(2)>2/3 gives (2 floor(log2 U)/3)^2 < (log U)^2.
    stream = odd_primes(1_000_000)
    blocks, words, markers, queue = [], [], [], deque()
    support, radicands, totals = [], [], [1]
    bit, logs = 0, []
    for i in range(1, 6):
        old = totals[-1]
        if i == 1:
            fresh = [next(stream) for _ in range(60)]
            P = prod(fresh)
        else:
            fresh = []
            P, target = 1, old**3
            cap = (2*(old.bit_length()-1)//3)**2
            while P < target:
                p = next(stream)
                check(p <= cap, "prime lies below the natural-log cutoff")
                P *= p
                fresh.append(p)
            check(P//fresh[-1] < target <= P, "first crossing of the cube")
            check(P**2 <= old**7, "new product at most U^(7/2)")
        check(len(fresh) >= 4 and gcd(old, P) == 1, "fresh odd primes")
        block = ((1 << len(fresh))-1) << bit
        word, old_factor = block, 1
        if i > 1:
            x, q = queue.popleft()
            word |= 1 << x
            old_factor *= q
            for a, p in markers:
                word |= 1 << a
                old_factor *= p
            check(old % old_factor == 0, "old part divides previous product")
            check((P*old_factor)**2 <= old**9 < old**10, "small outside word")
        markers.append((bit, fresh[0]))
        queue.extend((bit+k, fresh[k]) for k in range(2, len(fresh)))
        blocks.append(block)
        support.append(block | (support[-1] if support else 0))
        words.append(word)
        radicands.append(P*old_factor)
        totals.append(old*P)
        logs.append({"index": i, "new_primes": len(fresh), "largest_prime": fresh[-1],
                     "new_product_bits": P.bit_length(), "word_bits": radicands[-1].bit_length(),
                     "cumulative_product_bits": totals[-1].bit_length()})
        bit += len(fresh)
    # Enumerate every subspace of the first four generators. Since all projections
    # are over F_2, taking the union of its words gives the support of any basis.
    vectors = [0]
    for word in words[:4]:
        vectors += [v ^ word for v in vectors]
    check(len(set(vectors)) == 16, "four independent directions")
    buckets = [0]*5
    spaces = subspaces(4)
    check(len(spaces) == 67, "complete rank-four enumeration")
    for s in spaces:
        union = 0
        for x in s:
            union |= vectors[x]
        k = next(j for j, block in enumerate(blocks) if block & ~union)
        buckets[k] += 1
        check(words[k] & ~union and all(vectors[x] != words[k] for x in s),
              "outside witness")
        if k:
            check(not (support[k-1] & ~union), "all preceding blocks covered")
            check(radicands[k]**2 <= totals[k]**9 < totals[k]**10,
                  "witness at most U^(9/2) and strictly below U^5")
    check(sum(buckets[1:]) > 0 and buckets[4] > 0, "nontrivial prefixes")
    return {"blocks": logs, "prefix_subspaces": len(spaces),
            "bounds_after_first_block": "U^3 <= P, P^2 <= U^7, w^2 <= U^9 < U^10",
            "counts_by_first_incomplete_block_1_to_5": buckets,
            "prefixes_with_nine_halves_power_test": sum(buckets[1:])}


def symbolic_queue():
    # Smaller combinatorial blocks exercise many visits to different old blocks.
    queue = deque()
    entries, rows = [], []
    bit = 0
    for i in range(1, 97):
        length = 4+i % 4
        mask = ((1 << length)-1) << bit
        row = mask
        if i > 1:
            j, x = queue.popleft()
            check(2*j <= i, "queue delay")
            row |= 1 << x
            for a, _, _ in entries:
                row |= 1 << a
            old = rows[j-1]
            check(old & (1 << x) and old & (1 << (entries[j-1][0]+1)),
                  "shared prime and private marker")
        entries.append((bit, length, mask))
        rows.append(row)
        queue.extend((i, bit+k) for k in range(2, length))
        bit += length
    complete = 0
    for j, (a, length, mask) in enumerate(entries):
        if any(v == j+1 for v, _ in queue):
            break
        later = {row & mask for row in rows[j+1:]}
        if 1 << a not in later:
            break
        check(later == {1 << a} | {(1 << a) | (1 << (a+k)) for k in range(2, length)},
              "every required later restriction")
        span = {0}
        for z in later | {mask}:
            span |= {u ^ z for u in span}
        check(len(span) == 1 << length, "full block projection")
        complete += 1
    check(complete >= 20, "enough completed blocks")
    return {"total_blocks": len(rows), "dequeues": len(rows)-1,
            "completed_blocks_with_full_projection": complete}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Finite checks for the third example only. The small symbolic queue "
                      "tests incidence, not the prime sizes. Infinite growth and the "
                      "nonexistence of alternative infinite presentations are not tested."),
            "integer_tower": integer_tower(), "symbolic_queue": symbolic_queue()}
    output = source.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(output.read_bytes() == encoded, "saved JSON or source hash differs")
    else:
        output.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
