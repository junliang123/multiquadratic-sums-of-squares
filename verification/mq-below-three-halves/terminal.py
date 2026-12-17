"""Exact terminal-label checks for mq-terminal-translation.md, Python 3.10+.

Only the numerical hypotheses after the eighth skipped level are needed here.
No prime samples or floating-point approximations are used. Test the recorded
output with --check, or regenerate it without arguments.
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


DEN = 3000
GAMMA = F(29, 20)
GAP = 10_000


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def control_bounds():
    g = GAMMA
    big = F(2, 3)
    small = F(53, 100)
    cover = F(303, 500)
    low = F(483, 1000)
    eight = 1+g
    after_eight = F(55, 100)+F(45, 100)/eight**8
    delta = eight**8/10
    check(after_eight < big-F(1, 10) and delta > 100, "absolute log reserve")
    margins = (g-low-g*big, g-big-g/2, g-big-small*g)
    check(min(margins) == F(1, 3000), "ordinary margins")
    check((F(1, 2)+g*F(47, 100))/(1+g) < low, "updated mean")
    ordinary = (g+(2-g)*big)/3
    exceptional = (big+2*small)/3
    check(ordinary == F(109, 180) < cover, "b <= 2")
    check(exceptional == F(259, 450) < cover, "b > 2, first input")
    # The endpoints control the two rational functions in b by monotonicity.
    check((1+g)*big-g > 0 and small < big, "derivative signs")

    y = F(58, 100)
    exponents = ((cover+big-g)/2, cover-g*(1-y))
    check(exponents == (F(-133, 1500), F(-3, 1000)), "diagonal exponents")
    diagonal = (9+GAP*exponents[0], 15+GAP*exponents[1])
    check(max(diagonal) <= -15, "recovery")
    budget = max(3+12-100, 3-100)
    check(budget == -85 and 200 < 2**(-budget), "height transmission")
    shift = F(1, 10)+(1-g)/2
    top = F(101, 100)-F(1, 100)*GAP
    check(shift == F(-1, 8) and 1+GAP*shift < -2, "short shift")
    check(top == F(-9899, 100) and top < -6, "auxiliary height")
    return {"gamma": str(g), "log_gap_minimum": GAP, "reserve_over_log_q": str(delta),
            "ordinary_margin": str(min(margins)), "terminal_ordinary": str(ordinary),
            "terminal_large_b_first_input": str(exceptional), "a_exponent": str(cover),
            "diagonal_Q_exponents": list(map(str, exponents)),
            "diagonal_q_exponents_at_minimum_gap": list(map(str, diagonal)),
            "weighted_norm_q_exponent": budget, "shift_Q_exponent": str(shift),
            "auxiliary_output_q_exponent": str(top)}


def permute(values, t):
    return tuple(values[j ^ t] for j in range(4))


def ordinary_choice(u, x, marked_large):
    # j = j1 + 2*j2. First inputs have indices 0 and 2.
    return u.index(min(u)) ^ x.index(max(x) if marked_large else min(x))


def terminal_choice(u, x, marked_large, n, d):
    if n <= 2*d:
        return ordinary_choice(u, x, marked_large)
    if max(x) > 1590:
        return x.index(max(x)) ^ 1
    return 0


def update(u, x, n, d):
    # Input weights are divided by DEN, and b=n/d. Return integer numerators
    # for the common denominator DEN*(n+d).
    return tuple(d*a+n*b for a, b in zip(u, x))


def transitions():
    # These are abstract vectors satisfying the lemma's output bounds. They
    # need not all arise from actual masks. We include equalities and ties.
    batches = (
        (True, (0, 1000, 1000, 2000)), (True, (2000, 1000, 1000, 1000)),
        (True, (1400, 1400, 1400, 1440)), (True, (1800, 1200, 1200, 1200)),
        (True, (1591, 1409, 1409, 1200)), (False, (1590, 1490, 1471, 1449)),
        (False, (1449, 1449, 1449, 1449)), (False, (0, 0, 0, 0)),
        (False, (1449, 1590, 1449, 1512)),
    )
    for large, x in batches:
        if large:
            check(max(x) <= 2000 and sum(x) <= 5640 and sum(sorted(x)[2:]) <= DEN,
                  "large-block fixture")
        else:
            check(max(x) <= 1590 and sum(x) <= 6000 and min(x) <= 1449,
                  "small-block fixture")

    candidates = (0, 1410, 1449, 1450, 1500, 1590, 2000)
    inputs = [u for u in product(candidates, repeat=4)
              if min(u) <= 1449 and sum(u) <= 6000]
    slopes = ((29, 20), (3, 2), (1999, 1000), (2, 1), (2001, 1000),
              (3, 1), (10, 1), (10**6, 1))
    counts = dict(ordinary=0, terminal=0, low_b=0, high_b=0,
                  large_weight_to_second=0, changed_translation=0,
                  ordinary_exceeds_0609_on_first=0)
    first_max, first_control = F(0), F(0)
    for u in inputs:
        for large, original in batches:
            t = ordinary_choice(u, original, large)
            x = permute(original, t)
            check(all(20*a+29*b < 29*DEN for a, b in zip(u, x)),
                  "ordinary descent at gamma")
            for n, d in slopes:
                after = update(u, x, n, d)
                scale = n+d
                den = DEN*scale
                check(max(after) < n*DEN, "ordinary strict descent")
                check(max(after) <= 2000*scale and min(after) <= 1449*scale
                      and sum(after) <= 6000*scale, "ordinary invariant")
                counts["ordinary"] += 1
                if max(after[0], after[2])*1000 > 609*den:
                    counts["ordinary_exceeds_0609_on_first"] += 1

                t2 = terminal_choice(u, original, large, n, d)
                z = permute(original, t2)
                terminal = update(u, z, n, d)
                first = max(terminal[0], terminal[2])
                check(max(terminal) < n*DEN and max(terminal) <= 2000*scale,
                      "terminal strict descent and common ratio")
                check(first*500 <= 303*den, "terminal first input")
                if first*first_max.denominator > first_max.numerator*den:
                    first_max = F(first, den)
                counts["terminal"] += 1
                if n <= 2*d:
                    check(t == t2 and max(terminal)*180 < 109*den, "low terminal slope")
                    counts["low_b"] += 1
                else:
                    check(max(z[0], z[2]) <= 1590, "first-input weight")
                    check(first*450 <= 259*den, "high terminal slope")
                    counts["high_b"] += 1
                    if max(original) > 1590:
                        check(z[1] == max(original), "forced second position")
                        counts["large_weight_to_second"] += 1
                    counts["changed_translation"] += int(t != t2)
                first_bad = max(after[0], after[2])
                if first_bad*first_control.denominator > first_control.numerator*den:
                    first_control = F(first_bad, den)
    check(min(counts.values()) > 0, "nonempty controls")
    return {"input_vectors": len(inputs), "block_vectors": len(batches),
            "b_values": [str(F(n, d)) for n, d in slopes],
            "counts": counts, "largest_first_ratio": str(first_max),
            "largest_first_ratio_without_terminal_choice": str(first_control)}


def concrete_control():
    u = (1410, 1440, 1440, 1440)
    x = (0, 1000, 1000, 2000)
    before = ordinary_choice(u, x, True)
    after = terminal_choice(u, x, True, 10, 1)
    u0 = update(u, permute(x, before), 10, 1)
    u1 = update(u, permute(x, after), 10, 1)
    num0, num1 = max(u0[0], u0[2]), max(u1[0], u1[2])
    high, low = F(num0, DEN*11), F(num1, DEN*11)
    check(high == (F(47, 100)+10*F(2, 3))/11 > F(609, 1000), "unmodified control")
    check(low < F(303, 500), "modified control")
    return {"label_encoding": "j1+2*j2", "b": 10, "ordinary_t": before, "terminal_t": after,
            "ordinary_first_ratio": str(high), "terminal_first_ratio": str(low)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Exact exponent comparisons and finite abstract transitions after "
                      "the eighth skipped level. No existence or uniqueness test for "
                      "number-field representations. Ordinary control failures concern "
                      "the sufficient numerical estimate only."),
            "bounds": control_bounds(), "transitions": transitions(),
            "control": concrete_control()}
    target = source.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == encoded, "stored JSON or source hash changed")
    else:
        target.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
