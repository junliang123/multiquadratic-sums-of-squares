"""Finite exact checks for the fixed-support random-sign Gram upper bound.

Python 3.10+ standard library. Toy cutoffs and rational fees are specified
below. These tests do not estimate asymptotic probabilities or constants.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import ceil, comb, factorial, isqrt
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def gram(rows):
    cols = list(zip(*rows, strict=True))
    return [[dot(c, d) for d in cols] for c in cols]


def signs(n):
    return product((-1, 1), repeat=n)


def deletion():
    # The charging argument applies to any nonnegative fees. This example
    # uses fees 1/d, not the logarithmic function from the asymptotic proof.
    cutoff = F(3, 4)

    def run(rows):
        active = list(range(len(rows)))
        degree = Counter(i for row in rows for i in row)
        charges = set()
        removed = []
        while True:
            for index in active:
                row = rows[index]
                if sum(F(1, degree[i]) for i in row) > cutoff:
                    break
            else:
                break
            for i in row:
                item = (i, degree[i])
                check(item not in charges, "duplicate column-frequency fee")
                charges.add(item)
                degree[i] -= 1
            active.remove(index)
            removed.append(index)
        paid = sum(F(1, d) for _, d in charges)
        check(not removed or paid > cutoff * len(removed), "fee lower bound")
        check(degree == Counter(i for k in active for i in rows[k]), "degrees")
        return removed

    supports = [tuple(i for i in range(3) if mask >> i & 1) for mask in range(8)]
    counts = Counter(len(run(rows)) for rows in product(supports, repeat=4))
    cascade = run(((0,), (0, 1)))
    check(cascade == [1, 0], "one pass misses a newly expensive row")
    return {
        "toy_fee": "1/d",
        "cutoff": str(cutoff),
        "ordered_supports_4_by_3": sum(counts.values()),
        "removed_histogram": dict(sorted(counts.items())),
        "two_row_cascade_zero_based": cascade,
    }


class Table:
    def __init__(self, p, b, threshold):
        self.b = b
        self.copies = ceil(F(p * threshold, b))
        table = [v for v in product(range(-b, b + 1), repeat=p)
                 if 0 < sum(map(abs, v)) <= b]
        self.size = len(table)
        self.index = {v: i for i, v in enumerate(table)}
        self.rows = table * self.copies
        count = sum(2**i * comb(p, i) * comb(b, i) for i in range(1, min(p, b) + 1))
        check(count == self.size <= 2**min(p, b) * comb(p + b, b), "table count")
        g = gram(self.rows)
        check(all(g[i][j] == (i == j) * g[0][0]
                  for i in range(p) for j in range(p)), "table source Gram")

    def encode(self, h):
        direction = next((1 if a > 0 else -1 for a in h if a), 1)
        units = [(i, direction * (1 if a > 0 else -1))
                 for i, a in enumerate(h) for _ in range(abs(a))]
        out = [0] * len(self.rows)
        for k in range(0, len(units), self.b):
            v = [0] * len(h)
            for i, value in units[k:k + self.b]:
                v[i] += value
            out[(k // self.b) * self.size + self.index[tuple(v)]] = direction
        return tuple(out)


def dictionaries():
    tested = 0
    for p, b in product(range(1, 4), range(1, 5)):
        tab = Table(p, b, 2)
        cols = list(zip(*tab.rows))
        for h in product(range(-2, 3), repeat=p):
            x = tab.encode(h)
            check(tuple(dot(c, x) for c in cols) == h, "table decode")
            check(dot(x, x) == ceil(F(sum(map(abs, h)), b)), "rounding")
            check(tab.encode(tuple(-i for i in h)) == tuple(-i for i in x), "oddness")
            tested += 1
    tab = Table(1, 2, 5)
    used = [i for i, a in enumerate(tab.encode((5,))) if a]
    check([i // tab.size for i in used] == [0, 1, 2], "copies")
    check([tab.rows[i][0] for i in used] == [2, 2, 1], "repeated chunk")
    return {"p": [1, 2, 3], "b": [1, 2, 3, 4], "threshold": 2,
            "tested_vectors": tested, "chunks_for_5_at_b_2": [2, 2, 1]}


def encode_binary(h, coins):
    out = []
    for coin in coins:
        digit = coin if h % 2 else 0
        out.append(digit)
        h = (h - digit) // 2
    return tuple(out + [h])


@lru_cache(None)
def binary_law(h, u):
    return tuple(encode_binary(h, coins) for coins in signs(u))


@lru_cache(None)
def product_law(h, k, u):
    return tuple(dot(x, y) for x in binary_law(h, u) for y in binary_law(k, u))


def binary():
    vectors = pairs = 0
    for u in range(5):
        a = 2**u
        source = tuple(2**i for i in range(u + 1))
        for h in range(-12, 13):
            law = binary_law(h, u)
            for x in law:
                check(dot(source, x) == h, "binary decode")
                check(abs(a * x[-1] - h) < a, "binary rounding")
                check(dot(x, x) * a*a <= (u+2) * a*a + 2*h*h, "binary cost")
                vectors += 1
            check([sum(col) for col in zip(*law)] == [0]*u + [h], "binary means")
        for h, k in product(range(-3, 4), repeat=2):
            law = product_law(h, k, u)
            check(sum(law) == h*k, "binary independent inner product mean")
            pairs += len(law)
    shared = F(sum(dot(x, x) for x in binary_law(1, 1)), 2)
    independent = F(sum(product_law(1, 1, 1)), 4)
    check(shared == F(3, 2) and independent == F(1, 4), "shared coin example")
    return {"all_bit_strings": vectors, "independent_pairs": pairs,
            "u_range": [0, 4], "h_range": [-12, 12],
            "mean_at_h_k_1_a_2": {"shared": str(shared), "independent": str(independent)}}


def conditional_means():
    # Given two target columns, source supports can overlap arbitrarily.
    sources = [((0, 1, 2), 1), ((1, 2), 2)]
    count = 0
    for j, ell in product(signs(3), repeat=2):
        expected = sum(F(j[r]*ell[r], 4**u)
                       for rows, u in sources for r in rows)
        measured = F()
        for rows, u in sources:
            values = []
            for x in signs(len(rows)):
                h = dot(x, [j[r] for r in rows])
                k = dot(x, [ell[r] for r in rows])
                values.extend(product_law(h, k, u))
            mean = F(sum(values), len(values))
            measured += mean
            scale = 10 * (u + 2 + F(2*len(rows), 4**u))
            for power in range(1, 7):
                moment = sum(abs(F(v)-mean)**power for v in values) / len(values)
                check(moment <= factorial(power) * scale**power, "toy centered moment")
                count += 1
        check(measured == expected, "row expansion of conditional mean")
    return {"target_assignments": 64, "centered_moment_tests": count,
            "toy_scale": "10 (u + 2 + 2*support_size/4^u)"}


def limited_independence():
    # Five full columns of two signs each. In the second distribution the
    # entire array has row products +1, while every four columns are uniform.
    alphabet = list(signs(2))
    full = list(product(alphabet, repeat=5))
    dependent = [(a, b, c, d, tuple(w*x*y*z for w, x, y, z in zip(a, b, c, d)))
                 for a, b, c, d in product(alphabet, repeat=4)]
    for i in range(5):
        check(len({row[:i] + row[i+1:] for row in dependent}) == 4**4, "4-wise law")
    tab = Table(1, 2, 2)

    def moments(samples):
        # First two columns are targets. Each later column is a separate
        # source. Integrate out the independent binary coins exactly.
        out = {}
        for j, ell, *sources in samples:
            stats = out.setdefault((j, ell), [0, 0, 0, F(), F()])
            low = 0
            high = var = F()
            for v in sources:
                h, k = dot(j, v), dot(ell, v)
                low += dot(tab.encode((h,)), tab.encode((k,)))
                values = product_law(h, k, 2)
                mean = F(sum(values), len(values))
                high += mean
                var += F(dot(values, values), len(values)) - mean**2
            stats[0] += 1
            stats[1] += low**2
            stats[2] += low**3
            stats[3] += high
            stats[4] += high**2 + var
        return {key: tuple(F(n, vals[0]) for n in vals[1:]) for key, vals in out.items()}

    x, y = moments(full), moments(dependent)
    for key in x:
        check(x[key][0] == y[key][0], "low second moment transfer")
        check(x[key][2:] == y[key][2:], "high first and second moment transfer")
    key = ((1, 1), (1, 1))
    check(x[key][1] != y[key][1], "third moment can require a fifth column")
    return {"full_arrays": len(full), "four_wise_arrays": len(dependent),
            "conditional_second_moment_matches_per_codec": len(x),
            "low_third_moment_given_all_positive_targets": {
                "full": str(x[key][1]), "four_wise": str(y[key][1])}}


def quotient(h, b):
    v = (2*h+b) // (2*b)
    return h - b*v, v


def huge_degrees():
    # Stress the integer arithmetic, including nearest-integer ties. No
    # actual matrix with astronomically many rows is allocated.
    m, s = 128, 4
    tested = bits = 0
    for degree in [1, 2**12, 2**18, 2**512-1, 2**2048+1, 2**4096+2]:
        b = max(1, isqrt(degree // (m*s*s)))
        bits = max(bits, b.bit_length())
        check(degree <= 4*m*s*s*b*b and m*s*s*(b*b-1) <= degree, "quotient scale")
        for value in [0, b//2, b, isqrt(degree), degree]:
            for h in [value, -value]:
                x = quotient(h, b)
                check(dot((1, b), x) == h and abs(2*x[0]) <= b, "quotient rounding")
                check(dot(x, x)*b*b <= (1+b*b)*b*b + 2*h*h, "quotient cost")
                tested += 1
    return {"tested": tested, "largest_source_coefficient_bits": bits,
            "largest_input_degree_bits": degree.bit_length()}


def four(n):
    check(n >= 0, "negative residual")
    sums = {a*a + b*b: (a, b) for a in range(isqrt(n)+1)
            for b in range(isqrt(n-a*a)+1)}
    for t, pair in sums.items():
        if n-t in sums:
            return pair + sums[n-t]
    raise ArithmeticError("four squares missing")


def assembled():
    # A hand-tuned finite example with all three codecs, not a test that the
    # numerical asymptotic cutoffs already hold for eight columns.
    rows = [(1, 1, 1, 0, 1, -1, -1, 1), (1, 0, -1, 0, -1, 1, 1, -1),
            (1, 0, 1, 0, 1, 0, 1, 0), (0, 1, 0, 1, 0, 1, 0, 1)]
    m = 8
    g = gram(rows)
    for i in range(m):
        rows.extend([tuple(int(i == j) for j in range(m))] * (256-g[i][i]))
    g = gram(rows)
    c = gram([tuple(map(abs, row)) for row in rows])
    result = []

    def append(columns):
        for values in zip(*columns.values(), strict=True):
            row = [0]*m
            for i, v in zip(columns, values, strict=True):
                row[i] = v
            if any(row):
                result.append(row)

    def pair(i, j, h):
        v = four(abs(h))
        append({i: v, j: tuple(a if h >= 0 else -a for a in v)})

    # First two blocks are low, then one binary and one quotient block.
    table = Table(2, 2, 2)
    columns = dict(enumerate(zip(*table.rows)))
    for j in (2, 3):
        h = []
        for i in (0, 1):
            if c[i][j] > 2:
                pair(i, j, g[i][j])
                h.append(0)
            else:
                h.append(g[i][j])
        columns[j] = table.encode(h)
    append(columns)
    for i in range(4):
        append({i: (1, 2, 4), 4: encode_binary(g[i][4], (-1, 1)),
                5: encode_binary(g[i][5], (1, -1))})
    for i in range(6):
        append({i: (1, 2), 6: quotient(g[i][6], 2), 7: quotient(g[i][7], 2)})
    spent = gram(result)
    check(spent[2][3] == 1 and g[2][3] == 0, "nontrivial block correction")
    check(all(spent[i][j] == g[i][j] for i, j in product(range(m), repeat=2)
              if i//2 != j//2), "cross-block coordinates")
    check(all(spent[i][i] <= 128 for i in range(m)), "first half of budget")
    residual = []
    for i in range(0, m, 2):
        h = g[i][i+1] - spent[i][i+1]
        check(abs(h) <= 128, "second half of budget")
        pair(i, i+1, h)
        residual.append(h)
    filled = gram(result)
    for i in range(m):
        append({i: four(g[i][i]-filled[i][i])})
    check(gram(result) == g and len(result) < len(rows), "assembled matrix")
    scales = (0, 1, -2, 3, 2**150, -1, 0, 1)
    scaled = [[v*s for v, s in zip(row, scales)] for row in result]
    check(gram(scaled) == [[g[i][j]*scales[i]*scales[j] for j in range(m)]
                           for i in range(m)], "integer column scaling")
    return {"toy_block_widths": [2, 2, 2, 2], "padded_degree": 256,
            "input_rows": len(rows), "output_rows": len(result),
            "spent_before_within_block": [spent[i][i] for i in range(m)],
            "within_block_corrections": residual, "scaled_check": True}


def main():
    path = Path(__file__)
    record = {
        "status": "PASS",
        "script_sha256": sha256(path.read_bytes()).hexdigest(),
        "scope": "Exact finite algebra and toy distributions only. No asymptotic test.",
        "deletion": deletion(),
        "dictionaries": dictionaries(),
        "binary": binary(),
        "conditional_means": conditional_means(),
        "limited_independence": limited_independence(),
        "huge_degrees": huge_degrees(),
        "assembled": assembled(),
    }
    path.with_suffix(".json").write_bytes((json.dumps(record, indent=2)+"\n").encode("utf-8"))
    print(record["status"], record["script_sha256"])


if __name__ == "__main__":
    main()
