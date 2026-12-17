"""Finite exact tests of the short-vector pool in mq-finite-pool.md.

Python 3.10+ standard library. Binary masks represent prime supports. For
logarithmic weights the comparison a*log(Q) > d*log(W) uses Q**a > W**d.
"""

from collections import Counter
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length()-1
        x -= bit


def product_on(mask, primes):
    return prod(primes[j] for j in bits(mask))


def basis(vectors):
    # Keep the original short vectors as well as the elimination pivots.
    pivots, originals = {}, []
    for x in vectors:
        y = x
        while y:
            j = y.bit_length()-1
            if j not in pivots:
                originals.append(x)
                pivots[j] = y
                break
            y ^= pivots[j]
    return originals


def sums(vectors):
    values = [0]
    for x in vectors:
        values += [v ^ x for v in values]
    return values


def union(vectors):
    support = 0
    for x in vectors:
        support |= x
    return support


def free_coordinates(full, space, short):
    original = basis(short)
    available = full & ~union(original)
    check(set(short) <= set(sums(original)) <= set(space), "basis spans all short vectors")
    check(available == full & ~union(short), "support of short basis")
    return available, original


def all_spaces(full):
    # Every space containing the all-one word is obtained by adding generators.
    initial = (0, full)
    todo, seen = [initial], {initial}
    while todo:
        space = todo.pop()
        yield space
        for x in range(1, full):
            if x in space:
                continue
            larger = tuple(sorted(space + tuple(x ^ y for y in space)))
            if larger not in seen:
                seen.add(larger)
                todo.append(larger)


def local_tests():
    primes = (3, 5, 7, 11, 13, 17)
    full = (1 << len(primes))-1
    weights = [product_on(x, primes) for x in range(full+1)]
    stats = Counter()
    for space in all_spaces(full):
        d = len(basis(space))
        check(len(space) == 1 << d, "binary dimension")
        stats["spaces"] += 1
        # Test the exact product at each jump and the next integer.
        thresholds = sorted({weights[x]+step for x in space for step in (0, 1)})
        minima = [min(weights[x] for x in space if x >> j & 1) for j in bits(full)]
        for threshold in thresholds:
            short = [x for x in space if weights[x] < threshold]
            free, chosen = free_coordinates(full, space, short)
            check(free == sum(1 << j for j, h in enumerate(minima) if h >= threshold),
                  "independent minimum through each coordinate")
            if threshold**d <= weights[full]:
                check(free != 0, "dimension bound implies a marker")
                stats["dimension_bound_applies"] += 1
            elif free:
                stats["marker_beyond_dimension_bound"] += 1
            else:
                stats["no_marker"] += 1
            stats["short_set_not_a_subspace"] += int(len(short) > 0 and len(short) < 1 << len(chosen))
            stats["integer_thresholds"] += 1
    check(stats["spaces"] == 374 and stats["short_set_not_a_subspace"], "exhaustive coverage")
    for d in range(1, 9):
        full = (1 << d)-1
        space = list(range(full+1))
        for threshold in (1, 2):
            short = [x for x in space if x.bit_count() < threshold]
            free, _ = free_coordinates(full, space, short)
            check(free == (full if threshold == 1 else 0), "equal-weight endpoint")
    edge_primes = (101, 103, 107, 109)
    free_primes = {}
    for threshold in (109, 110):
        space = list(range(16))
        short = [x for x in space if product_on(x, edge_primes) < threshold]
        free, _ = free_coordinates(15, space, short)
        free_primes[threshold] = [edge_primes[j] for j in bits(free)]
    check(free_primes == {109: [109], 110: []}, "actual prime threshold endpoint")
    return {"primes": primes, "all_subspaces_containing_full_support": dict(stats),
            "unit_weight_full_spaces_dimensions": list(range(1, 9)),
            "unit_weight_boundary": "All coordinates work at T=1. None work at T=2.",
            "log_weight_full_space_primes": edge_primes,
            "markers_by_minimum_allowed_product": free_primes}


def primes_up_to(limit):
    return [p for p in range(2, limit+1) if all(p % j for j in range(2, isqrt(p)+1))]


def make_window(primes, prefix, size, a, denominator):
    # Each new block uses consecutive unused odd primes and is grown until
    # P_i**denominator >= Q_previous**(a*(size+1)). Old supports overlap.
    blocks, words = [], list(prefix)
    seen = 0
    for x in words:
        blocks.append(x & ~seen)
        seen |= x
    check(seen == (1 << seen.bit_length())-1 and all(blocks), "initial segment")
    for j in range(size):
        start = seen.bit_length()
        end, value = start, 1
        cutoff = product_on(seen, primes)**(a*(size+1))
        while end < start+3 or value**denominator < cutoff:
            value *= primes[end]
            end += 1
        block = ((1 << end)-1) ^ seen
        previous = blocks[-1]
        old = sum(1 << t for t in bits(seen ^ previous) if (t*t+3*j*t+5*j) % 11 < 5)
        old |= (previous if j % 2 else 0) ^ (previous & -previous)
        if j >= 2:
            earlier = blocks[-2]
            others = earlier ^ (earlier & -earlier)
            old = (old & ~earlier) | (others & -others)
        words.append(block | old)
        blocks.append(block)
        seen |= block
    return blocks, words


def window(prefix, b, colors, a, denominator):
    primes = primes_up_to(50000)
    N, r = b*colors+1, len(prefix)
    blocks, words = make_window(primes, prefix, N, a, denominator)
    original = words.copy()
    first_even = next(j for j in range(r) if words[j] & 1)
    for j in range(r, len(words)):
        if words[j] & 1:
            words[j] ^= words[first_even]
        check(not words[j] & 1, "even direction eliminated")
    check(words != original, "nontrivial parity adjustment")
    logs, marks = [], {}
    for i in range(r+N-1, r-1, -1):
        block = blocks[i]
        old = product_on(union(blocks[:i]), primes)
        P = product_on(block, primes)
        check(P**denominator >= old**(a*(N+1)), "full window hypothesis")
        current = [w & block for w in words[i+1:]]
        generators = basis([block]+current)
        space = sums(generators)
        check(len(generators) <= N+1, "local rank")
        short = [x for x in space if product_on(x, primes)**denominator < old**a]
        free, vectors = free_coordinates(block, space, short)
        check(free != 0, "marker exists")
        mark = free & -free
        marks[i] = mark
        flips = 0
        for j in range(i+1, r+N):
            if words[j] & mark:
                words[j] ^= words[i]
                flips += 1
        # Enumerate all subsets with multiplicity, then compare with the
        # marker-one slice computed without performing any normalization.
        complements = [block ^ (x & block) for x in sums(words[i+1:])]
        check(set(complements) == {x for x in space if x & mark}, "complete affine slice")
        minimum = min(product_on(x, primes) for x in complements)
        check(minimum**denominator >= old**a, "minimum complementary product")
        logs.append({"layer": i+1, "block_primes": block.bit_count(),
                     "last_prime": primes[block.bit_length()-1],
                     "dimension": len(generators), "short_rank": len(vectors),
                     "marker": product_on(mark, primes), "normalization_flips": flips,
                     "subsets_including_empty": len(complements), "minimum_product": minimum})
    for i in range(r, r+N):
        check(words[i] & ~union(blocks[:i]) == blocks[i], "unchanged new primes")
        check(words[i] & sum(marks.values()) == marks[i], "unique marker")
        check(words[i] & 1 == 0, "still odd")
    # One color bit is mod 4. The optional second bit is a fixed low-prime parity.
    def color(w):
        return ((product_on(w, primes) % 4-1)//2 if colors > 1 else 0) + (
                2*((w & 0b101100).bit_count() % 2) if colors > 2 else 0)

    palette = [color(x) for x in words[r:]]
    target = max(range(colors), key=palette.count)
    indices = [r+j for j in range(N) if palette[j] == target][:b+1]
    check(len(indices) == b+1 and len(set(indices)) == b+1, "distinct same-color candidates")
    for i in range(r, r+N):
        for x in sums([words[j] for j in indices if j > i]):
            check(product_on(blocks[i] & ~x, primes)**denominator >=
                  product_on(union(blocks[:i]), primes)**a, "after all lower normalizations")
    return {"prefix_words": [product_on(x, primes) for x in prefix],
            "A": [a, denominator], "b": b, "color_bound": colors, "N": N,
            "rule": ("constant" if colors == 1 else "mod 4" if colors == 2 else
                     "mod 4 plus parity on primes 5, 7, 13"),
            "colors": palette, "selected_layers": [j+1 for j in indices],
            "selected_prefix_count": len({words[j] & union(blocks[:r]) for j in indices}),
            "layers": logs[::-1]}


def main():
    examples = [window((1,), 1, 1, 32, 1),
                window((7, 58), 3, 2, 1, 8),
                window((7, 58), 2, 4, 1, 10)]
    check(any(ex["selected_prefix_count"] > 1 for ex in examples), "prefixes can differ")
    check(any(row["short_rank"] >= 2 for ex in examples for row in ex["layers"]),
          "several independent short vectors")
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Exact finite checks only. Neither the infinite tower hypotheses nor "
                      "representation uniqueness are tested."),
            "log_comparison": "For A=a/d test product^d >= Q_previous^a with integers.",
            "local": local_tests(), "windows": examples}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
