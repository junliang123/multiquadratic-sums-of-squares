"""Exact support enumeration and the first two length steps for the ordered prime graph."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path


def supports(edges, start, budget):
    found = {}
    for size in range(1, len(edges)+1):
        for subset in combinations(edges, size):
            boundary = set()
            for (i, j), _ in subset:
                boundary.symmetric_difference_update((i, j))
            if len(boundary) != 2 or start not in boundary:
                continue
            primes = tuple(p for _, p in subset)
            if prod(primes) < budget * 4**size:
                end = next(iter(boundary - {start}))
                found.setdefault(end, []).append(primes)
    return found


def primes_mod_four(limit):
    sieve = bytearray([1]) * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p + 1)
    return [p for p in range(5, limit+1, 4) if sieve[p]]


def check():
    primes = primes_mod_four(300000)
    edge_order = [(i, j) for j in range(2, 7) for i in range(1, j)]
    small = list(zip(edge_order, primes[:len(edge_order)]))
    beta = supports([(e,p) for e,p in small if p < 84], 1, 21)
    assert beta == {2: [(5,), (13,17)], 3: [(13,), (5,17)],
                    4: [(29,), (5,37)], 5: [(53,), (5,61)]}
    # One-root support bound first, followed by the exact character space for gamma.
    gamma_space = supports([(e,p) for e,p in small if p < 36], 2, 10**6)
    assert set(gamma_space[3]) == {(17,), (5,13)}
    assert set(gamma_space[4]) == {(5,29), (13,17,29)}
    steps = []
    trace_times_four = 0
    j = 6
    while len(steps) < 2:
        first_index = (j-1)*(j-2)//2
        p, q = primes[first_index:first_index+2]
        trace_budget = trace_times_four + 1
        if p > trace_budget and q*q > 16*(5*q+1) and q*q > 16*trace_budget:
            assert p % 4 == q % 4 == 1
            trace_times_four += 1 + 5*p*q
            steps.append({"vertex":j, "p":p, "q":q, "trace":str(Fraction(trace_times_four,4))})
        j += 1
    return {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "ordered_beta_supports":beta,"gamma_character_spaces":{"3":gamma_space[3],"4":gamma_space[4]},
            "first_two_trace_steps":steps}


if __name__ == "__main__":
    result = check()
    Path(__file__).with_name("results.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(result["first_two_trace_steps"])
