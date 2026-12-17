"""Reproduce the finite character filtrations and four independent slope columns."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path


def require(condition, description):
    if not condition:
        raise ValueError(description)


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % q for q in range(3, isqrt(n) + 1, 2))


def first_primes(lower_bound, count, residue):
    p = lower_bound + (residue - lower_bound) % 4
    result = []
    while len(result) < count:
        require(p <= 2*lower_bound, "prime supply in stated interval")
        if is_prime(p):
            result.append(p)
        p += 4
    return result


def binary_span(words):
    span = {0}
    for w in words:
        if w not in span:
            span.update([s ^ w for s in span])
    return span


def filter_words(weights, bound):
    """weights[w] is the product of the odd primes on the restriction of w."""
    current = set(weights)
    history = []
    while True:
        rank = len(current).bit_length() - 1
        require(len(current) == 2**rank, "dimension of current binary space")
        cutoff = (4**rank)*bound
        remaining = sorted(w for w in current if weights[w] <= cutoff)
        next_space = binary_span(remaining)
        require(next_space <= current, "nested squareclass restrictions")
        history.append({"rank": rank, "cutoff": str(cutoff), "surviving_words": remaining})
        if next_space == current:
            return sorted(current), history
        current = next_space


def several_passes():
    primes = [3, 29, 67]
    weights = {v: prod(p for i, p in enumerate(primes) if v & (1 << i))
               for v in range(1 << len(primes))}
    final, history = filter_words(weights, 1)
    require(final == [0, 1] and [s["rank"] for s in history] == [3, 2, 1],
            "three-stage filtration")
    return {"primes": primes, "trace_bound": 1, "history": history}


def ceil_sqrt(n):
    r = isqrt(n)
    return r + int(r*r < n)


def simplex_fixture(rank, P, previous_trace, previous_house, used_primes, previous_pivots):
    s = 1 << (rank - 1)
    small = first_primes(P, s, 1)
    large = first_primes(P*P, 1, 3) + first_primes(P*P, s-2, 1)
    column_primes = {}
    for column in range(1, 1 << rank):
        if column & 1:
            column_primes[column] = small[column//2]
        else:
            column_primes[column] = large[column//2-1]
    primes = set(column_primes.values())
    require(len(primes) == 2*s-1 and not (used_primes & primes), "pairwise distinct labels")
    used_primes.update(primes)
    supports = {v: {column for column in column_primes if (v & column).bit_count() % 2}
                for v in range(2*s)}
    weights = {v: prod(column_primes[c] for c in support) for v, support in supports.items()}
    type_counts = Counter((len(support & supports[1]), len(support - supports[1]))
                          for support in supports.values())
    require(type_counts == {(0, 0): 1, (s, 0): 1, (s//2, s//2): 2*s-2},
            "small and large prime support counts")
    require(all(len(supports[v] & supports[w]) == s//2
                for v in range(1, 2*s) for w in range(v+1, 2*s)), "pair intersections")
    require(sum(weights[v] % 4 == 3 for v in weights) == s, "odd dyadic character")
    require(len({tuple(int(column in supports[1 << i]) for i in range(rank))
                 for column in column_primes}) == 2*s-1, "all full inertia columns distinct")
    d = weights[1]
    competitor = min(weights[v] for v in range(2, 2*s))
    require(d % 4 == 1 and d < competitor, "unique least nontrivial word")
    r = isqrt(d)
    k = 2*(r//2) + 1
    require((k-1)**2 <= d < (k+1)**2, "nearest odd integer to sqrt(d)")
    # T(4*((k+sqrt(d))/2)^2) = k^2+d; fixed multiplier L=2.
    target_trace = previous_trace + k*k + d
    require(4*target_trace >= max(primes), "all block primes survive the raw cutoff")
    final, history = filter_words(weights, target_trace)
    require(final == [0, 1] and competitor > (4**rank)*target_trace, "single surviving line")
    delta = Fraction(2*ceil_sqrt(previous_house)+1, r)
    error = 4*delta*(2+delta)
    require(error < 1, "slope norm error strictly less than one")
    require(all(p > 16 and d % p for p in previous_pivots), "orthogonality survives peeling")
    previous_pivots.append(small[0])
    # H(S_j) <= H(S_{j-1}) + (ceil(sqrt(d))+1)^2.
    house = previous_house + (ceil_sqrt(d)+1)**2
    record = {
        "rank": rank, "P": P, "small_labels": small, "large_labels": large,
        "word_count_by_small_large_support": [
            {"small": a, "large": b, "count": count} for (a,b),count in sorted(type_counts.items())],
        "pairwise_nonzero_distinct_intersection": s//2, "odd_mod_four_word_count": s,
        "d": str(d), "k": str(k), "smallest_competitor": str(competitor),
        "trace_of_4S_j": str(target_trace), "max_block_prime": max(primes),
        "raw_cutoff": str(4*target_trace), "filter_history": history,
        "floor_competitor_to_first_threshold_ratio": str(competitor//((4**rank)*target_trace)),
        "previous_house_upper": str(previous_house), "slope_error_upper": str(error),
        "chosen_prime": small[0],
    }
    return record, target_trace, house


def main():
    script = Path(__file__).resolve()
    trace, house = 0, 0
    used, pivots, blocks = set(), [], []
    for rank, P in [(4, 500), (5, 2000), (6, 8000), (7, 32000)]:
        record, trace, house = simplex_fixture(rank, P, trace, house, used, pivots)
        blocks.append(record)
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "multi_pass_example": several_passes(),
              "column_assignment": "ascending nonzero binary column masks, low bit selects small labels; consume each label list in order",
              "simplex_blocks": blocks, "distinct_odd_primes": len(used),
              "multiplier": 2, "certified_number_of_orthogonal_columns": len(pivots)}
    script.with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(f"PASS: three filtering ranks, {len(blocks)} simplex blocks, {len(used)} distinct odd primes, rank >= {len(pivots)}")


if __name__ == "__main__":
    main()
