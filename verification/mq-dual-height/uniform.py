"""Finite integer checks for gram-uniform-upper.md. Requires Python 3.10+."""

from __future__ import annotations

import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, isqrt
from pathlib import Path

Vector = tuple[int, ...]
Sparse = dict[tuple[int, Vector], int]


def check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def dot(u, v) -> int:
    return sum(a*b for a, b in zip(u, v, strict=True))


def gram(rows: list[Vector]) -> list[list[int]]:
    cols = list(zip(*rows, strict=True))
    return [[dot(u, v) for v in cols] for u in cols]


def norm1(h: Vector) -> int:
    return sum(map(abs, h))


@lru_cache(maxsize=None)
def table(p: int, b: int) -> tuple[Vector, ...]:
    return tuple(v for v in product(range(-b, b+1), repeat=p) if 0 < norm1(v) <= b)


def encode(h: Vector, b: int) -> Sparse:
    """Use the representative with positive first nonzero coordinate."""
    sign = next((1 if x > 0 else -1 for x in h if x), 0)
    digits = [i for i, x in enumerate(h) for _ in range(abs(x))]
    out = {}
    for pos in range(0, len(digits), b):
        v = [0]*len(h)
        for i in digits[pos:pos+b]:
            v[i] += 1 if sign*h[i] > 0 else -1
        out[pos//b, tuple(v)] = sign
    return out


def check_table() -> dict:
    cases = encodings = repeated = 0
    for p, b in product(range(1, 5), repeat=2):
        rows = table(p, b)
        count = sum(2**r*comb(p, r)*comb(b, r) for r in range(1, min(p, b)+1))
        check(len(rows) == count, "table size")
        gg = gram(list(rows))
        check(gg[0][0] > 0 and all(gg[i][j] == gg[0][0]*(i == j)
                                   for i, j in product(range(p), repeat=2)),
              "scalar Gram")
        allowed = set(rows)
        for h in product(range(-3, 4), repeat=p):
            f = encode(h, b)
            opposite = encode(tuple(-x for x in h), b)
            check(opposite == {z: -val for z, val in f.items()}, "odd encoding")
            check(all(0 <= copy < 3*p and v in allowed for copy, v in f), "table range")
            check(sum(z*z for z in f.values()) == (norm1(h)+b-1)//b, "table norm")
            decoded = tuple(sum(v[i]*z for (_, v), z in f.items()) for i in range(p))
            check(decoded == h, "table decoding")
            repeated += len({v for _, v in f}) < len(f)
            encodings += 1
        cases += 1
    check(repeated > 0, "repeated chunks were not tested")
    return {"tables": cases, "encodings": encodings, "with_repeated_chunks": repeated}


def binary(h: int, signs: Vector) -> Vector:
    """Unused bits on even remainders preserve the uniform sample space."""
    digits = []
    for sign in signs:
        e = sign if h % 2 else 0
        digits.append(e)
        h = (h-e)//2
    return (*digits, h)


@lru_cache(maxsize=None)
def binary_all(h: int, t: int) -> tuple[Vector, ...]:
    return tuple(binary(h, bits) for bits in product((-1, 1), repeat=t))


def inner_sum(h: int, z: int, t: int) -> int:
    # Sum over the full Cartesian product of the two independent bit spaces.
    return sum(dot(f, g) for f in binary_all(h, t) for g in binary_all(z, t))


def check_binary() -> dict:
    tuples = pairs = 0
    values = range(-8, 9)
    for t in range(5):
        a = 2**t
        weights = tuple(2**j for j in range(t+1))
        check(3*dot(weights, weights) == 4*a*a-1, "source norm")
        for h in values:
            rows = binary_all(h, t)
            check(len(rows) == a, "number of auxiliary choices")
            for f in rows:
                check(dot(weights, f) == h, "binary decoding")
                check(a*a*dot(f, f) <= a*a*(t+2)+2*h*h, "binary norm")
                tuples += 1
            check(tuple(map(sum, zip(*rows, strict=True))) == (0,)*t+(h,), "digit means")
        for h, z in product(values, repeat=2):
            check(inner_sum(h, z, t) == h*z, "independent auxiliary means")
            pairs += a*a
    shared = sum(dot(f, f) for f in binary_all(1, 1))
    separate = inner_sum(1, 1, 1)
    check((shared, separate) == (3, 1), "shared bits counterexample")
    return {"encodings": tuples, "independent_pairs": pairs,
            "control_h1_h2_a": [1, 1, 2],
            "mean_if_shared": f"{shared}/2", "mean_if_independent": f"{separate}/4"}


def columns(supports, indices):
    positions = [(i, r) for i in indices for r, row in enumerate(supports) if i in row]
    for signs in product((-1, 1), repeat=len(positions)):
        data = dict(zip(positions, signs, strict=True))
        yield tuple(tuple(data.get((i, r), 0) for r in range(len(supports))) for i in indices)


def check_conditioning() -> dict:
    supports = [(0, 1, 2, 3), (0, 2, 3), (1, 2), (1, 3)]
    sources = list(columns(supports, (0, 1)))
    targets = list(columns(supports, (2, 3)))
    t = 2
    total = nonzero_means = odd_total = 0
    for left, right in targets:
        expected = [sum(left[r]*right[r] for r, row in enumerate(supports) if i in row)
                    for i in (0, 1)]
        check(sum(expected) == 2*left[0]*right[0]+left[1]*right[1], "row weights")
        sums = [0, 0]
        mixed = 0
        for src in sources:
            h = tuple(dot(col, left) for col in src)
            z = tuple(dot(col, right) for col in src)
            x = tuple(inner_sum(h[i], z[i], t) for i in (0, 1))
            for i in (0, 1):
                sums[i] += x[i]
            mixed += x[0]*x[1]
            f, g = encode(h, 2), encode(z, 2)
            odd_total += sum(val*g.get(key, 0) for key, val in f.items())
        check(sums == [len(sources)*x for x in expected], "conditional means by source")
        check(mixed == len(sources)*expected[0]*expected[1], "conditional mixed moment")
        nonzero_means += sum(expected) != 0
        total += sum(sums)
    check(nonzero_means and total == odd_total == 0, "unconditional cancellation")
    return {"support_rows": supports, "target_choices": len(targets),
            "source_choices_per_target": len(sources),
            "nonzero_conditional_means": nonzero_means,
            "unconditional_binary_sum": total, "unconditional_table_sum": odd_total}


@lru_cache(maxsize=None)
def four_squares(n: int) -> Vector:
    check(n >= 0, "negative remainder")
    two = {a*a+b*b: (a, b) for a in range(isqrt(n)+1) for b in range(isqrt(n-a*a)+1)}
    for d, pair in two.items():
        if n-d in two:
            return (*pair, *two[n-d])
    raise AssertionError("four-square search failed")


def vector(m: int, entries: dict[int, int]) -> Vector:
    return tuple(entries.get(i, 0) for i in range(m))


def block_demo(mode: str) -> dict:
    # Hand-scaled encoding parameters. Padded supports deliberately test
    # the exact repair, not the large-m random support assumptions.
    m, s, p, b, t, padding = 8, 3, 2, 2, 2, 1024
    mixed = [
        {0: 1, 3: 1, 4: 1}, {0: 1, 3: 1, 4: 1}, {1: -1, 3: 1, 4: 1},
        {2: 1, 3: 1, 4: 1}, {1: 1, 4: -1, 6: 1}, {2: 1, 3: -1, 7: 1},
        {0: -1, 6: 1, 7: -1}, {3: 1, 6: -1, 7: 1}, {1: -1, 2: 1, 5: 1},
        {3: 1, 4: -1, 5: 1}, {0: 1, 1: -1, 2: 1},
    ]
    units = [vector(m, {i: 1}) for i in range(m)]
    original = [vector(m, row) for row in mixed]+units*padding
    g = gram(original)
    blocks = [tuple(range(i, min(i+s, m))) for i in range(0, m, s)]
    copies = p*max(sum(i in row and j in row for row in mixed)
                   for i, j in combinations(range(m), 2))
    rows = []
    for u, v in combinations(blocks, 2):
        offset = len(rows)
        if mode == "table":
            for pos in range(0, len(u), p):
                group = u[pos:pos+p]
                f = {j: encode(tuple(g[i][j] for i in group), b) for j in v}
                for copy in range(copies):
                    for w in table(len(group), b):
                        entries = dict(zip(group, w, strict=True))
                        entries.update({j: f[j].get((copy, w), 0) for j in v})
                        rows.append(vector(m, entries))
        elif mode == "binary":
            for i in u:
                # One fixed auxiliary realization suffices for exact reconstruction.
                f = {j: binary(g[i][j], (1 if i % 2 else -1, 1 if j % 2 else -1)) for j in v}
                for level in range(t+1):
                    rows.append(vector(m, {i: 2**level} | {j: f[j][level] for j in v}))
        else:
            raise ValueError(mode)
        partial = gram(rows[offset:])
        check(all(partial[i][j] == g[i][j] for i in u for j in v), "block decoding")
        check(all(partial[i][j] == 0 for i, j in combinations(u, 2)), "source orthogonality")
    base_count = len(rows)
    gg = gram(rows)
    check(all(gg[i][j] == g[i][j] for i, j in combinations(range(m), 2) if i//s != j//s),
          "cross-block residual")
    check(all(2*gg[i][i] <= g[i][i] for i in range(m)), "diagonal half-budget")
    extra = [gg[i][j] for block in blocks for i, j in combinations(block, 2)]
    check(any(extra), "nontrivial within-block interaction")
    remain = [g[i][i]-gg[i][i] for i in range(m)]
    nonzero = 0
    for block in blocks:
        for i, j in combinations(block, 2):
            z = g[i][j]-gg[i][j]
            nonzero += z != 0
            remain[i] -= abs(z)
            remain[j] -= abs(z)
            for w in four_squares(abs(z)):
                if w:
                    rows.append(vector(m, {i: w, j: w if z > 0 else -w}))
    check(min(remain) >= 0 and nonzero > 0, "residual diagonal dominance")
    for i, d in enumerate(remain):
        rows.extend(vector(m, {i: w}) for w in four_squares(d) if w)
    check(len(rows) <= base_count+4*(nonzero+m), "repair count")
    check(gram(rows) == g, "full Gram equality")
    shifted = [[g[i][j]+int(i == j) for j in range(m)] for i in range(m)]
    check(gram(rows+units) == shifted, "shifted Gram equality")
    check(len(rows) < len(original), "toy compression")
    return {"columns": m, "block_size": s, "original_rows": len(original),
            "parameters": {"p": p, "b": b, "R": copies} if mode == "table" else {"t": t},
            "encoded_rows_including_zeros": base_count,
            "nonzero_extra_pairs": sum(x != 0 for x in extra),
            "nonzero_residual_pairs": nonzero, "minimum_remaining_diagonal": min(remain),
            "rows_after_repair": len(rows), "rows_with_identity": len(rows)+m}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Exact finite checks of the encoders, conditional moments, and two "
                      "hand-scaled block reconstructions with singleton padding. No check "
                      "of asymptotic probability, thresholds, or optimal length."),
            "table": check_table(), "binary": check_binary(), "conditional": check_conditioning(),
            "toy_examples": {mode: block_demo(mode) for mode in ("table", "binary")}}
    target = source.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == encoded, "stored JSON or source hash changed")
    else:
        target.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
