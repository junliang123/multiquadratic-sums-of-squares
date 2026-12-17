"""Exact finite tests for mq-first-jump.md, Python 3.10+ standard library.

Integer partitions give rational models for normalized log weights. Ties are
allowed here. This does not enumerate number fields or prove the theorem.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def partitions(n, cap, slots):
    if not n:
        yield ()
    elif slots:
        for a in range(min(n, cap), 0, -1):
            if a*slots < n:
                break
            for tail in partitions(n-a, a, slots-1):
                yield (a,) + tail


def subsets(row):
    sums = [0]
    for a in row:
        sums += [s+a for s in sums]
    return sums


def split(row, sums, B, numerator, denominator):
    """Return a subset of B with both parts at most numerator/denominator."""
    u, cap = sums[B], sum(row)*numerator
    goal = denominator*u-cap
    if goal <= 0:
        return 0
    ids = [1 << j for j in range(len(row)) if B & (1 << j)]
    for bit in ids:
        if denominator*sums[bit] >= goal:
            return bit
    R = 0
    for bit in ids:
        R |= bit
        if denominator*sums[R] >= goal:
            return R
    raise ArithmeticError("unreachable split")


def closest_half(row, sums, B):
    R, best = 0, 0
    for j in range(len(row)):
        R |= B & (1 << j)
        if abs(2*sums[R]-sums[B]) < abs(2*sums[best]-sums[B]):
            best = R
    return best


def profiles():
    y = {i: set() for i in range(1, 4)}
    z = {i: set() for i in range(1, 4)}
    counts = Counter()
    for n in range(1, 19):
        for row in partitions(n, n, 9):
            counts["partitions"] += 1
            second = row[1] if len(row) > 1 else 0
            category = 1 if 9*second >= 4*n else 2 if 9*second >= n else 3
            marked = 3*row[0] >= n
            sums = subsets(row)
            for B, u in enumerate(sums):
                if (marked and B & 1) or (not marked and 2*u > n):
                    continue
                counts["normalized_projections"] += 1
                counts[f"class_{category}"] += 1
                counts["empty"] += int(not B)
                counts["single_atom_blocks"] += int(len(row) == 1)
                counts["max_at_1_3"] += int(3*row[0] == n)
                counts["second_at_4_9"] += int(9*second == 4*n)
                counts["second_at_1_9"] += int(9*second == n)
                check(3*u <= 2*n, "total projection")
                H = split(row, sums, B, 1, 2)
                check(H & ~B == 0 and 2*max(sums[H], sums[H ^ B]) <= n,
                      "ordinary half cut for initial and square-growth cases")
                R = H
                if category == 1 and 2*u <= n and not (B & 2):
                    R = 2
                if category == 2 and 9*u < n:
                    R = 2
                counts["needs_second_support"] += int(bool(R & ~B))
                # On a selected block W1 gives B and W2, after adding all
                # main words, gives the whole complement of B outside B.
                check(R & ~B in (0, 2), "outside B only the second atom is used")
                yy = (sums[R], sums[R ^ B])
                check(9*max(yy) <= 5*n, "selected upper bound")
                if category == 1:
                    check(4*max(yy) >= n, "class I lower bound")
                if category == 2:
                    check(9*max(yy) >= n, "class II lower bound")
                if category == 3:
                    check(2*max(yy) <= n, "class III cut")
                if not marked:
                    T = split(row, sums, B, 1, 3)
                elif category == 3:
                    T = closest_half(row, sums, B)
                elif category == 2:
                    T = split(row, sums, B, 4, 9)
                else:
                    T = H
                zz = (sums[T], sums[T ^ B])
                check(T & ~B == 0 and sum(zz) == u, "partition of adjacent projection")
                check(3*min(zz) <= n and 18*max(zz) <= (9, 8, 7)[category-1]*n,
                      "adjacent layer limits")
                # Replacing T by T xor B swaps the two parity slots.
                check((sums[T ^ B], sums[(T ^ B) ^ B]) == zz[::-1], "parity swap")
                y[category].add(tuple(F(a, n) for a in yy))
                z[category].add(tuple(F(a, n) for a in zz))
    check(all(counts.values()), "all boundary classes reached")
    counts["distinct_y_profiles"] = [len(y[i]) for i in y]
    counts["distinct_z_profiles"] = [len(z[i]) for i in z]
    return y, z, dict(counts)


def beta(rho, y):
    return (F(2, 3)+rho*max(y, 1-y))/(1+rho)


def exponents(y, z):
    table = []
    for label, m, u, b, gap in (
        ("I+", F(3, 4), F(1, 2), F(13, 18), F(41, 1800)),
        ("II+", F(8, 9), F(4, 9), F(22, 27), F(7, 540)),
        ("III", F(1), F(7, 18), F(8, 9), F(13, 600)),
        ("I- or II-", F(1), F(1, 3), F(8, 9), F(47, 450)),
    ):
        check(beta(2, m) == b and F(149, 100)*(1-u)-b == gap, "table")
        check(F(22, 15)*(1-u) >= b, "weaker endpoint")
        table.append({"row": label, "gap_at_1.49": str(gap), "threshold": str(b/(1-u))})
    cases = swaps = 0
    transitions = {}
    grid = (F(22, 15), F(149, 100), F(3, 2), F(7, 4), F(2))
    for c in y:
        for d in range(c, 4):
            least = F(2)
            for yy, zz in product(y[c], z[d]):
                if (yy[0]-yy[1])*(zz[0]-zz[1]) < 0:
                    zz = zz[::-1]
                    swaps += 1
                check((yy[0]-yy[1])*(zz[0]-zz[1]) >= 0, "alignment")
                for t, rho in product((0, 1), grid):
                    b = beta(rho, yy[t])
                    gap = F(149, 100)*(1-zz[t])-b
                    check(gap >= F(7, 540), "strict exponent margin")
                    check(F(22, 15)*(1-zz[t]) >= b, "endpoint with prefactor")
                    check(b <= 1 <= 2*(1-zz[t]), "square successor")
                    least = min(least, gap)
                    cases += 1
            transitions[f"{c} to {d}"] = str(least)
    return {"table": table, "rho_grid_including_closure": list(map(str, grid)),
            "parity_exponent_tests": cases, "profile_pairs_requiring_swap": swaps,
            "minimum_gap_at_1.49_by_transition": transitions}


def startup():
    # Base-2 logs of kappa, Q_{r0}, N0 and Q_r. Test both threshold and slack.
    count = 0
    for cost, raw, H, slack in product((-7, 0, F(1, 3), 1, 1000), (4, 80), (0, 7, 501), (1, 23)):
        prefix = max(F(raw), 100*cost)
        check(F(3, 2)*prefix-cost >= F(149, 100)*prefix, "cost of fixed kappa")
        q = 15*(2+H+prefix/3)+slack
        upper = 2+H+prefix/3+2*q/3
        check(upper < F(11, 15)*q <= q-2, "initial height and linear bound")
        check(upper < (F(3, 2)*q-cost)/2, "initial square-root complement")
        count += 1
    return count


def warning():
    # Abstract class I weights. If B_i is empty, allowing only R_i inside
    # B_i forces both y values to vanish. A wrong parity alignment can also
    # couple a zero y with the large z when B_i contains the second atom.
    y, z = (F(0), F(4, 9)), (F(49, 100), F(0))
    rho = F(3, 2)
    wrong = rho*(1-z[0])-beta(rho, y[0])
    correct = [rho*(1-z[1-t])-beta(rho, y[t]) for t in (0, 1)]
    check(wrong < 0 < min(correct), "wrong-pairing obstruction")
    check(beta(rho, y[1]) < rho*(1-max(z)), "extra atom rescue")
    return {"selected_atoms": ["5/9", "4/9"], "adjacent_atoms": ["51/100", "49/100"],
            "rho_both_layers": str(rho), "wrong_gap": str(wrong),
            "aligned_gaps": list(map(str, correct)),
            "scope": "Failure of an exponent comparison with wrong parity or restricted support."}


def main():
    y, z, counts = profiles()
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Rational weights from all partitions of 1 through 18 into at most 9 parts. "
                     "No assertion about arbitrary weights follows from this enumeration.",
            "blocks": counts, "exponents": exponents(y, z), "initial_cases": startup(),
            "negative_control": warning()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode())
    print(data["status"], data["script_sha256"])
