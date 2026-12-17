"""Carry four denominator bounds through successive merges on rational log scales.

All weights and logs are exact fractions. The models are not asserted to be
prime factorizations. No matrix existence assertion is checked by this file.
"""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json


def check(ok):
    if not ok:
        raise ArithmeticError("Invalid finite bound")


def weight(w, bits):
    return F(sum(v for k, v in enumerate(w) if (bits >> k) & 1), sum(w))


def new_log(q, low=True):
    # kappa = 2^-8. All logs in this script have base 2.
    p = 3*q/2-8 if low else 5*q
    check(p >= F(149, 100)*q)
    return p


def values(w, A, B, R):
    return [weight(w, R ^ j) for j in (0, A, B, A ^ B)]


def check_bounds(v, total, deficit):
    check(max(v) <= 2*total/3-deficit)
    check(sum(sorted(v)[-2:]) <= 7*total/6-deficit)
    check(sum(v)/4 <= total/2-deficit)


def record_symbol(w, A, B, R, idx, count, result, main):
    # The newly selected second auxiliary word is its original value B
    # plus all main words. The first higher one restricts to A on a gap.
    full = (1 << len(w))-1
    first = B
    old_second = B
    if main:
        higher = [B]*(count-idx-1)
        selected = [0]*idx + [full] + higher
    else:
        higher = [A]+[B]*(count-idx-1)
        selected = [0]*idx + higher
    new_second = old_second
    for support in selected:
        new_second ^= support
    part1, part2 = R & first, R & ~first
    check(not part2 & ~new_second and not part2 & first)
    check(part1 ^ part2 == R)
    result["prime_blocks"] += 1
    if part2:
        result["blocks_using_second_divisor"] += 1
    for subset in range(1 << len(higher)):
        s = part1 ^ part2
        for j, bitset in enumerate(higher):
            if (subset >> j) & 1:
                s ^= bitset
        if main:
            expected = R ^ (B if subset.bit_count() % 2 else 0)
        else:
            expected = R ^ (A if subset & 1 else 0)
            expected ^= B if (subset >> 1).bit_count() % 2 else 0
        check(s == expected)
        result["subset_projections"] += 1


# (weights, nearest later word, common word, a permitted untranslated set)
ORDINARY = (
    ((1, 1, 1), 2, 4, 0),
    ((1,)*12, 63, 4032, 15 | 448),
    ((1,)*10, 31, 992, 7 | 96),
    ((3, 2, 2, 2, 2, 1), 6, 24, 2 | 8),
    ((1, 1, 1), 6, 4, 0),
    ((1, 1, 1), 2, 4, 0),
)

# (main block, first skipped block), each triple is (weights, B, R).
# Class I uses the full 5/9 on the odd parity. Class II uses 1/9.
CONFIG = {
    "I": (((4, 4, 1), 4, 2), ((1, 1), 2, 0)),
    "II": (((5, 3, 1), 4, 0), ((51, 39), 2, 0)),
    "III": (((4, 1, 1, 1, 1, 1, 1), 0, 0),
            ((4, 1, 1, 1, 1, 1, 1), 126, 14)),
    "high": (((1,), 0, 0), ((1, 1), 2, 0)),
}


def refine(w, A, B, R):
    """Split every atom except a possible mark into ten equal pieces."""
    newer = []
    masks = [0, 0, 0]
    for pos, size in enumerate(w):
        n = 1 if pos == 0 and 3*size >= sum(w) else 10
        for j, bits in enumerate((A, B, R)):
            if bits & (1 << pos):
                masks[j] |= ((1 << n)-1) << len(newer)
        newer.extend([10*size//n]*n)
    check(values(newer, *masks) == values(w, A, B, R))
    return (tuple(newer), *masks)


def inspect(w, A, B, category, selected):
    second = F(sorted(w)[-2], sum(w)) if len(w) > 1 else F(0)
    kind = 0 if 9*second >= 4 else 1 if 9*second >= 1 else 2
    if category != "high":
        threshold = list(CONFIG).index(category)
        check(kind == threshold if selected else kind >= threshold)
    for support in (A, B):
        if 3*max(w) >= sum(w):
            check(not support & (1 << w.index(max(w))))
        else:
            check(2*weight(w, support) <= 1)


def run(category, depth, count=5):
    result = dict(category=category, main_layers=count, skipped_per_gap=depth,
                  prime_blocks=0, blocks_using_second_divisor=0,
                  subset_projections=0, descent_tests=0, strict_translations=0,
                  merge_bounds=0, unshifted_failures=0, auxiliary_tests=0)
    low = category != "high"
    main, first = CONFIG[category]
    q = F(1200)
    # Initial bound for log2(4 M H(g)), even and odd parities.
    incoming = [q*F(11, 15)]*2
    for idx in range(count):
        Q = q
        T = [q]*4
        bad = [q]*4
        deficit = F(0)
        for step in range(depth):
            p = new_log(Q, low)
            if step < 8:
                w, B, R = first if not step else ((1, 1, 1), 6, 2)
                A = B
                x = values(w, A, B, R)
                check(max(x) <= F(1, 2) and sum(x) <= F(4, 3))
                naive = x
            else:
                w, A, B, R = ORDINARY[(step-8) % len(ORDINARY)]
                naive = values(w, A, B, R)
                check_bounds(naive, F(1), F(0))
                check_bounds(T, Q, deficit)
                if max(naive) <= F(11, 18):
                    t = T.index(max(T)) ^ naive.index(min(naive))
                else:
                    t = T.index(min(T)) ^ naive.index(max(naive))
                R ^= (0, A, B, A ^ B)[t]
                x = values(w, A, B, R)
                check(x == [naive[k ^ t] for k in range(4)])
                for k in range(4):
                    check(T[k] + F(3, 2)*Q*x[k] <= F(3, 2)*Q-deficit/2)
                result["strict_translations"] += int(t != 0)
            if category == "III" and step:
                w, A, B, R = refine(w, A, B, R)
            inspect(w, A, B, category, selected=False)
            record_symbol(w, A, B, R, idx, count, result, main=False)
            for k in range(4):
                parity = k.bit_count() % 2
                previous = T[k] if step else incoming[parity]
                check(previous < p*(1-x[k]))
                result["descent_tests"] += 1
                if step >= 8 and bad[k] >= p*(1-naive[k]):
                    result["unshifted_failures"] += 1
                T[k] += p*x[k]
                bad[k] += p*naive[k]
            Q += p
            if step == 7:
                deficit = Q/10
                check(deficit > 100*q)
            if step >= 7:
                check_bounds(T, Q, deficit)
        check(Q >= 200*q)
        p = new_log(Q, low)
        w, B, R = main
        inspect(w, 0, B, category, selected=True)
        record_symbol(w, 0, B, R, idx, count, result, main=True)
        y = [weight(w, R), weight(w, R ^ B)]
        check(max(y) <= F(5, 9))
        incoming = []
        for bit in range(2):
            for parity in range(2):
                j = (bit | (parity << 1))
                a, C, h = T[j], T[j ^ 1], p*y[parity]
                check(max(a, C) <= 2*Q/3-100*q)
                # A factor of two bounds each sum by the larger summand.
                check(3+9*q+max((a+C-p)/2, 6*q+a+h-p) < 0)
                weighted = 2+3*q+max(a+h+12*q, p+C-h)
                check(weighted < 2*Q/3+max(h, p-h)-7)
                result["merge_bounds"] += 1
        for value in y:
            # 4/100 times a sum of two terms is bounded by 2^-3 times the larger.
            upper = 2*Q/3+p*max(value, 1-value)-3
            check(upper < Q+p-2)
            incoming.append(upper)
        q = Q+p
    for _ in range(2):
        Q = q
        for _step in range(depth):
            p = new_log(Q, low)
            check(p > q+2)
            Q += p
        p = new_log(Q, low)
        check(Q >= 200*q)
        # Shift bound 3 q Q^(1/10) sqrt(PQ) < P and the weighted output norm.
        check(2+q+Q/10+(p+Q)/2 < p)
        check(2+p+(q+2*Q)/3+q <= Q+p-4)
        q = Q+p
        result["auxiliary_tests"] += 1
    return result


def main():
    runs = [run(c, d) for c in CONFIG for d in (15, 32, 80)]
    check(sum(r["unshifted_failures"] for r in runs) > 0)
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Synthetic logarithmic weights with kappa=2^-8 or fifth powers. "
                      "The negative control is a failure of a sufficient inequality "
                      "with no translations. No algebraic existence conclusion."),
            "totals": {k: sum(row[k] for row in runs) for k in runs[0] if k not in ("category", "skipped_per_gap")},
            "runs": runs}


if __name__ == "__main__":
    answer = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(answer, indent=2)+"\n").encode())
    print(answer["totals"])
