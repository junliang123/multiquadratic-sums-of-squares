"""Exact finite tests of mq-random-marking.md, Sections 2 and 3.

Python 3.10+ standard library. For log weights the code compares products of
integer powers. It uses neither floating-point logarithms nor random samples.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import isqrt, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def xor(words):
    value = 0
    for word in words:
        value ^= word
    return value


class Rule:
    """Compare b*weight(missing) < a*weight(base) for each marking rule."""

    def __init__(self, name, log, weights, a, b, base=None):
        self.name, self.log, self.weights = name, log, weights
        self.a, self.b = a, b
        self.total = self.mass([1]*len(weights))
        self.base = self.total if base is None else base
        check(self.scale(self.base, 2*a) <= self.scale(self.total, b), "delta <= 1/2")

    def mass(self, counts):
        pairs = zip(self.weights, counts, strict=True)
        return prod(w**n for w, n in pairs) if self.log else sum(w*n for w, n in pairs)

    def scale(self, value, n):
        return value**n if self.log else value*n

    def bad_markers(self, missing, marks, stats):
        # missing[j] is the actual complement after normalizing at marks[j].
        cutoff = self.scale(self.base, self.a)
        flags = 0
        for j, side in enumerate(missing):
            value = self.mass([int(bool(side & q)) for q in marks])
            scaled = self.scale(value, self.b)
            stats["strict_cutoff_ties"] += int(scaled == cutoff)
            if scaled < cutoff:
                flags |= 1 << j
        bad = self.mass([flags >> j & 1 for j in range(len(marks))])
        check(self.scale(bad, self.b) < cutoff, "fixed tuple, before matching")
        return flags

    def verify(self, k, matched, coarse, both, coarse_bad):
        # Each count is an unnormalized number of ordered tuples. Exponentiating
        # log sums avoids comparing products of two logarithms in the native rule.
        e, ef, star_f = map(self.mass, (matched, both, coarse_bad))
        factor = 1 << (k-1)
        check(ef <= star_f, "E is contained in the quotient event")
        check(self.scale(star_f, self.b) < self.scale(self.base, self.a*coarse),
              "bad mass within quotient event")
        check(self.scale(self.total, coarse) <= self.scale(e, factor),
              "weighted quotient comparison")
        if self.base == self.total:
            check(self.scale(ef, self.b) < self.scale(e, factor*self.a),
                  "direct conditional comparison for rational delta")


def eliminate(word, levels, words, marks):
    for j in levels:
        if word & marks[j]:
            word ^= words[j]
    return word


def normalize(words, marks):
    normalized = tuple(eliminate(w, range(n-1, -1, -1), words, marks)
                       for n, w in enumerate(words))
    for n, word in enumerate(normalized):
        check(word & sum(marks) == marks[n], "unique marker in normalized word")
    return normalized


def test_frame(words, candidates, i, blocks, color, fixed, rules, sizes, stats):
    # All indices are zero-based internally. No marker of layer i is read yet.
    marks = blocks[i]
    block = sum(marks)
    z = {n: eliminate(words[n], range(n-1, i, -1), words, fixed)
         for n in candidates if n > i}
    lower = range(i-1, -1, -1)
    direction = eliminate(words[i], lower, words, fixed)
    c = color(direction)
    base = {n: eliminate(z[n], lower, words, fixed) if n > i else
            eliminate(words[n], range(n-1, -1, -1), words, fixed) for n in candidates}
    quotient = {n: min(color(base[n]), color(base[n]) ^ c) for n in candidates}
    rows, colors = [], []
    for q in marks:
        row = normalize(words, fixed[:i] + (q,) + fixed[i+1:])
        palette = tuple(map(color, row))
        for n in candidates:
            flip = n > i and bool(z[n] & q)
            check(row[n] == base[n] ^ (direction if flip else 0), "normalization formula")
            check(palette[n] == color(base[n]) ^ (c if flip else 0), "common direction")
            check(min(palette[n], palette[n] ^ c) == quotient[n], "quotient color")
        rows.append(row)
        colors.append(palette)
    stats["frozen_other_marker_assignments"] += 1
    stats["zero_color_direction"] += int(c == 0)
    stats["changing_joint_colors"] += int(len(set(colors)) > 1)
    stats["changing_prefixes"] += int(len({tuple(r[n] & sum(blocks[0]) for n in candidates)
                                          for r in rows}) > 1)
    cache = {}
    for k in sizes:
        groups = [Counter() for _ in range(1 << k)]
        matched = [0]*len(marks)
        coarse = 0
        for sample in product(candidates, repeat=k):
            stats["ordered_samples"] += 1
            stats["samples_with_repetition"] += int(len(set(sample)) < k)
            same = len({quotient[n] for n in sample}) == 1
            coarse += int(same)
            flags = 0
            for j, palette in enumerate(colors):
                if len({palette[n] for n in sample}) == 1:
                    matched[j] += 1
                    flags |= 1 << j
            check(same or flags == 0, "matched samples belong to one quotient bucket")
            # Inspect every nonempty subset of positions, including equal values.
            # Mixed tuples are allowed. Only the selected positions must exceed i.
            for J in range(1, 1 << k):
                chosen = [n for t, n in enumerate(sample) if J >> t & 1]
                if min(chosen) <= i:
                    stats["ineligible_position_sets"] += 1
                    continue
                stats["eligible_position_sets"] += 1
                stats["eligible_in_mixed_samples"] += int(min(sample) <= i)
                t = xor(z[n] for n in chosen) & block
                missing = tuple(block & ~xor(row[n] for n in chosen) for row in rows)
                check(all(side == (t if q & t else block ^ t)
                          for side, q in zip(missing, marks, strict=True)), "side containing q_i")
                if missing not in cache:
                    cache[missing] = [rule.bad_markers(missing, marks, stats) for rule in rules]
                if same:
                    groups[J][flags, missing] += 1
        check(coarse == sum(x**k for x in Counter(quotient.values()).values()), "quotient count")
        for j, palette in enumerate(colors):
            buckets = Counter(palette[n] for n in candidates)
            check(matched[j] == sum(x**k for x in buckets.values()), "joint color count")
            check(coarse <= (1 << (k-1))*matched[j], "at most two colors per bucket")
            stats["sharp_quotient_bounds"] += int(coarse == (1 << (k-1))*matched[j])
        for group in groups[1:]:
            for u, rule in enumerate(rules):
                ef, star_f = [0]*len(marks), [0]*len(marks)
                for (flags, missing), count in group.items():
                    bad = cache[missing][u]
                    for j in range(len(marks)):
                        star_f[j] += count*((bad >> j) & 1)
                        ef[j] += count*(((bad & flags) >> j) & 1)
                rule.verify(k, matched, coarse, ef, star_f)
                stats["conditional_bounds_checked"] += 1
                stats["nonzero_intersections_" + rule.name] += int(any(ef))


def run(raw, masks, indices, sizes, weights, A, tested_layers):
    primes = sorted(set().union(*map(set, raw)))
    check(all(q > 2 and all(q % t for t in range(2, isqrt(q)+1)) for q in primes),
          "odd primes")
    bit = {p: 1 << j for j, p in enumerate(primes)}
    encode = lambda row: xor(bit[p] for p in row)
    words = tuple(map(encode, raw))
    blocks, seen = [], set()
    for row in raw:
        new = sorted(set(row)-seen)
        check(new and len(row) == len(set(row)), "new primes and squarefree words")
        blocks.append(tuple(bit[p] for p in new))
        seen.update(row)
    prefix = sum(blocks[0])
    linear = tuple(map(encode, masks))

    def color(word):
        value = word & prefix
        for mask in linear:
            value = (value << 1) | ((word & mask).bit_count() & 1)
        return value

    candidates = tuple(n-1 for n in indices)
    stats = Counter()
    for layer in tested_layers:
        i = layer-1
        check(1 <= i <= max(candidates), "layer lies after prefix and before sampling ends")
        old = prod(p for p in primes if bit[p] & sum(map(sum, blocks[:i])))
        local = tuple(p for p in primes if bit[p] in blocks[i])
        integer = weights[i-1]
        check(len(local) == len(integer) and min(integer) > 0, "positive integer masses")
        rules = (Rule("log_native", True, local, *A, old),
                 Rule("log_quarter", True, local, 1, 4),
                 Rule("integer_eighth", False, integer, 1, 8),
                 Rule("integer_tenth", False, integer, 1, 10),
                 Rule("integer_half", False, integer, 1, 2))
        choices = [block if j != i else (0,) for j, block in enumerate(blocks)]
        for fixed in product(*choices):
            test_frame(words, candidates, i, blocks, color, fixed, rules, sizes, stats)
    check(stats["samples_with_repetition"] and stats["strict_cutoff_ties"], "edge coverage")
    check(stats["changing_joint_colors"] and stats["nonzero_intersections_log_native"],
          "nontrivial conditioning")
    return {"word_supports": raw, "prefix_length": 1, "linear_parity_masks": masks,
            "candidate_layers": indices, "sample_sizes": sizes, "native_A": A,
            "tested_layers_i": tested_layers,
            "integer_weights_from_layer_2_in_ascending_prime_order": weights,
            "counts": dict(sorted(stats.items()))}


def stronger_claims():
    # Layers (7), (5,1009), (5,11), (13). The last two normalize to
    # (1009,11), (13) for q_2=5, and to (5,11), (13) for q_2=1009.
    # Only the first candidate ever has a small complement in layer 2.
    words = (1, 2 | 4, 2 | 8, 16)
    counts = {}
    for k in (2, 3):
        e, ef, distinct, distinct_bad = 0, 0, 0, 0
        for q, mass in ((2, 1), (4, 9)):
            rows = normalize(words, (1, q, 8, 16))
            for sample in product((2, 3), repeat=k):
                if len({(rows[n] & (4 | 16)).bit_count() % 2 for n in sample}) != 1:
                    continue
                e += mass
                chosen = sample if k == 2 else sample[:1]
                side = (2 | 4) & ~xor(rows[n] for n in chosen)
                weight = int(bool(side & 2)) + 9*int(bool(side & 4))
                bad = 8*weight < 10
                ef += mass*bad
                if len(set(sample)) == k:
                    distinct += mass
                    distinct_bad += mass*bad
        counts[k] = str(Fraction(ef, e))
        if k == 2:
            check(distinct_bad == distinct > 0 and 2*Fraction(1, 8) < 1,
                  "distinct sampling can force the bad event")
        else:
            check(Fraction(1, 8) < Fraction(ef, e) < 4*Fraction(1, 8),
                  "conditioning can cost more than delta")
    return {"example": "second tower, i=2, integer weights (1,9), delta=1/8",
            "k2_J_both_conditional_probability": counts[2],
            "k2_J_both_given_match_and_distinct": "1",
            "k3_J_first_conditional_probability": counts[3],
            "lesson": ("A fixed distinct pair, or sampling without replacement, can force "
                       "failure given a match. With replacement the factor cannot simply be 1.")}


def main():
    raw = ((3, 7), (3, 5, 13, 103), (7, 5, 13, 11, 107),
           (7, 13, 103, 11, 17, 1009), (3, 5, 103, 107, 17, 19, 1013),
           (3, 7, 13, 11, 107, 17, 1009, 1013, 23, 1019),
           (7, 103, 107, 1009, 19, 1019, 29, 10007))
    mod4 = sorted(p for p in set().union(*map(set, raw)) if p % 4 == 3)
    large = run(raw, (mod4, (5, 17, 1013)), (2, 3, 4, 5, 6, 7), (2, 3),
                ((1, 2, 7), (1, 9), (1, 7), (1, 1), (9, 1), (2, 3)), (1, 8),
                (2, 3, 4, 5, 6, 7))
    check(all(large["counts"][key] > 0 for key in
              ("changing_prefixes", "eligible_in_mixed_samples", "zero_color_direction")),
          "prefix, mixed positions and zero shift tested")
    # This small counterexample concerns i=2 alone. Higher layers here do not
    # satisfy delta_i <= 1/2 for A=1 and are only used to supply candidate words.
    small = run(((7,), (5, 1009), (5, 11), (13,)), ((1009, 13),), (3, 4), (2, 3, 4),
                ((1, 9),), (1, 1), (2,))
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite exact conditional bounds, not a test of the summability "
                      "hypothesis or an infinite-family conclusion."),
            "enumeration": ("All other marker choices, all ordered samples with replacement "
                            "and every fixed nonempty subset of positions. Layer labels start at 1."),
            "rules": ("Bad if complement mass is strictly less than delta times block mass. "
                      "Log weights use delta=A*log(Q_previous)/log(P_i) or 1/4. "
                      "Positive integer weights use delta=1/8, 1/10 or 1/2."),
            "checked": ("For each fixed assignment of the other markers, "
                        "Pr(F and E) < 2^(k-1)*delta*Pr(E), with E joint color equality."),
            "examples": [large, small], "counterexamples_to_stronger_claims": stronger_claims()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
