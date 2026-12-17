"""Exact finite checks for the four-label atom flip. Python 3.10+.

Weights are positive integers divided by their sum. The checks include
equal weights and empty regions, without requiring a realization by primes.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def mass(row, mask):
    answer = 0
    while mask:
        bit = mask & -mask
        answer += row[bit.bit_length()-1]
        mask ^= bit
    return answer


def light(row, mask):
    """Greedily split a region and return its lighter side."""
    halves, sums = [0, 0], [0, 0]
    while mask:
        bit = mask & -mask
        j = int(sums[0] > sums[1])
        halves[j] |= bit
        sums[j] += row[bit.bit_length()-1]
        mask ^= bit
    check(abs(sums[0]-sums[1]) <= max(row), "greedy discrepancy")
    return halves[int(sums[0] > sums[1])]


def labels(row, A, B):
    regions = (A & ~B, B & ~A, A & B)
    R = sum(light(row, part) for part in regions)
    M = mass(row, A | B)
    masks = [R, R ^ A, R ^ B, R ^ A ^ B]
    x = [mass(row, label) for label in masks]
    gaps = sorted((mass(row, part)-2*mass(row, R & part) for part in regions))
    check(0 <= gaps[0] <= gaps[-1] <= max(row), "light-side orientation")
    check(sum(x) == 2*M and 2*x[0] == M-sum(gaps), "mean and minimum")
    check(min(x) == x[0] and max(x)+min(x) == M-gaps[0], "no triple-heavy label")
    check(sum(sorted(x)[2:]) <= M+max(row), "pair bound")
    return M, masks, x


def flip(row, M, masks, x, target, high_bit):
    """Pick an atom of a minimum label. Record every intermediate state."""
    n, m = sum(row), max(row)
    check(100*m < 6*n and M+m <= F(101, 100)*n, "small maximum atom")
    count = 0
    while 1000*min(x) > target*n:
        L, H = min(x), max(x)
        check(H+L <= M, "no label heavier than M minus the minimum")
        mask = masks[x.index(L)]
        bit = (1 << (mask.bit_length()-1)) if high_bit else mask & -mask
        weight = row[bit.bit_length()-1]
        check(sum(bool(s & bit) for s in masks) == 2, "atom occurs twice")
        for j in range(4):
            x[j] += -weight if masks[j] & bit else weight
            masks[j] ^= bit
        count += 1
        check(min(x) <= L-weight and max(x) <= H+weight, "strict descent")
        check(sum(x) == 2*M and min(x)+max(x) <= M, "preserve mean and extrema")
        check(1000*max(x) < (1010-target)*n, "new upper bound")
    check(x == [mass(row, s) for s in masks], "recompute after flips")
    return count


def instances():
    # Exhaust every assignment outside the mark on these individual rows.
    for row in ((1,), (2, 1), (1, 1, 1), (7, 6, 3, 3, 1),
                (18, 17, 16, 15, 14, 10, 6, 4), (1,)*8):
        for choices in product(range(4), repeat=len(row)-1):
            A = sum(1 << j for j, c in enumerate(choices, 1) if c & 1)
            B = sum(1 << j for j, c in enumerate(choices, 1) if c & 2)
            yield row, A, B
    # Structured samples just below and above both cutoffs. Include a
    # single large atom followed by many tiny ones to require many flips.
    rows = [(1,)*100, (1,)*101, (1,)*200, (1,)*1000]
    for m in (9, 10, 11, 17, 30, 33, 34, 59, 60, 61, 250, 333, 334, 500):
        k, rem = divmod(1000, m)
        rows.append((m,)*k + ((rem,) if rem else ()))
    rows.extend((m,) + (1,)*(1000-m) for m in (10, 11, 34, 59, 60, 61))
    for row in rows:
        n = sum(row)
        offset = int(100*max(row) >= n)
        length = len(row)-offset
        cuts = sorted({length*j//6 for j in range(7)} | {1, length-1})
        for i, j, k in combinations_with_replacement(cuts, 3):
            X = ((1 << i)-1) << offset
            Y = ((1 << j)-(1 << i)) << offset
            Z = ((1 << k)-(1 << j)) << offset
            A, B = X | Z, Y | Z
            if not offset and 2*max(mass(row, A), mass(row, B)) > n:
                continue
            yield row, A, B


def update(x, n, large, serial):
    # u is in units of 1/3000. Include the exact upper and lower thresholds.
    rows = ((1449,)*4, (2000, 2000, 2000, 0), (2000, 1500, 1500, 1000),
            (1551, 1551, 1449, 1449), (0, 0, 0, 0), (1449, 1700, 1600, 1251))
    u = rows[serial % len(rows)]
    s = (serial//len(rows)) % 4
    u = u[s:]+u[:s]
    check(max(u) <= 2000 and sum(u) <= 6000 and min(u) <= 1449, "input bounds")
    t = u.index(min(u)) ^ x.index(max(x) if large else min(x))
    margins = []
    for a, b in ((29, 20), (3, 2), (2, 1), (1000, 1)):
        y = [b*n*u[j]+3000*a*x[j ^ t] for j in range(4)]
        scale = (a+b)*n
        check(max(y) <= 2000*scale and sum(y) <= 6000*scale and min(y) <= 1449*scale,
              "three updated bounds")
        # a/b - max_j(u_j + a/b x_{j+t}) >= 1/3000
        margin = 3000*a*n-max(y)
        check(margin >= b*n, "simultaneous strict margin")
        margins.append(margin == b*n)
    return any(margins)


def finite_blocks():
    counts = Counter()
    for serial, (row, A, B) in enumerate(instances()):
        n, m = sum(row), max(row)
        marked, large = 100*m >= n, 100*m >= 6*n
        check(row[0] == m, "chosen maximum")
        if marked:
            check(not (A | B) & 1, "avoid mark")
        else:
            check(2*max(mass(row, A), mass(row, B)) <= n, "unmarked normalization")
        M, masks, x = labels(row, A, B)
        counts["instances"] += 1
        counts["at_mark_threshold"] += int(100*m == n)
        counts["at_large_threshold"] += int(100*m == 6*n)
        counts["full_union"] += int(M == n)
        counts["empty_union"] += int(M == 0)
        if large:
            check(M <= n-m and 3*max(x) <= 2*n and 2*max(x) <= n+m, "large maximum")
            check(sum(sorted(x)[2:]) <= n and 100*M <= 94*n, "large pair and mean")
            counts["large_cases"] += 1
        else:
            check(100*max(x) <= 53*n, "small initial maximum")
            for high_bit in (False, True):
                masks1, x1 = masks.copy(), x.copy()
                steps = flip(row, M, masks1, x1, 483, high_bit)
                check(1000*min(x1) <= 483*n and 100*max(x1) <= 53*n, "small final bounds")
                counts["four_label_flips"] += steps
                counts["longest_four_label_run"] = max(counts["longest_four_label_run"], steps)
            x = x1
            counts["small_cases"] += 1
        counts["exact_margin_cases"] += int(update(x, n, large, serial))
        if A != B:
            continue
        # Parity labels occur twice, with complementary fragments of B.
        M, masks, x = labels(row, A, B)
        check(x[0] == x[3] and x[1] == x[2] and 2*max(x) <= n, "parity split")
        check(100*M <= 99*n, "first seven means")
        if large:
            check(100*M <= 94*n, "eighth mean, large")
        else:
            steps = flip(row, M, masks, x, 460, False)
            check(100*max(x) <= 55*n and 100*min(x) <= 46*n, "eighth split, small")
            counts["eighth_flips"] += steps
            counts["longest_eighth_run"] = max(counts["longest_eighth_run"], steps)
        counts["parity_instances"] += 1
    check(all(counts.values()), "thresholds and both types of flips covered")
    return dict(counts)


def thresholds():
    r = F(29, 20)
    check(r/3-F(483, 1000) == F(1, 3000), "large critical margin")
    check(r*(1-F(53, 100))-F(2, 3) > F(1, 3000), "small critical margin")
    hi, avg = F(1), F(1)
    for _ in range(7):
        hi = (hi+r/2)/(1+r)
        avg = (avg+r*F(99, 200))/(1+r)
    check(hi < F(501, 1000) and avg < F(1, 2), "input to eighth split")
    check(hi+r*F(55, 100) < r and (hi+r*F(55, 100))/(1+r) < F(2, 3), "eighth maximum")
    bound8 = (hi+r*F(46, 100))/(1+r)
    bound_large = (F(1, 2)+r*F(47, 100))/(1+r)
    check(max(bound8, bound_large) < F(483, 1000), "eighth minimum and large mean")
    return {"r_min": str(r), "margin": "1/3000", "after_seven_max": str(hi),
            "after_seven_mean": str(avg), "eighth_small_min_upper": str(bound8),
            "large_mean_upper": str(bound_large)}


def negative_control():
    # Deliberately use all three heavier sides, forbidden by the construction.
    row = (1,)*100
    parts = [((1 << 33)-1) << (1+33*i) for i in range(3)]
    X, Y, Z = parts
    A, B = X | Z, Y | Z
    R = sum(((1 << 17)-1) << (1+33*i) for i in range(3))
    masks = [R, R ^ A, R ^ B, R ^ A ^ B]
    x = [mass(row, s) for s in masks]
    M = mass(row, A | B)
    check(M == 99 and x == [51, 49, 49, 49] and max(x)+min(x) > M, "noncanonical state")
    common = masks[0] & masks[1]
    check(common != 0, "common atom exists outside the canonical trajectory")
    bit = common & -common
    after = [mass(row, s ^ bit) for s in masks]
    check(after == [50, 48, 50, 50], "joint decrease outside the canonical trajectory")
    return {"denominator": 100, "excluded_all_heavy_orientation": x, "after_common_flip": after,
            "explanation": "H+L starts at most M and never increases on a minimum-label flip. "
                           "The common-atom branch only appears here after violating the initial orientation."}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Finite integer weight samples, parity splits, translation tests and rational "
                     "boundary comparisons. No enumeration of towers or representation lengths.",
            "blocks": finite_blocks(), "thresholds": thresholds(), "negative_control": negative_control()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode())
    print(data["status"], data["script_sha256"])
