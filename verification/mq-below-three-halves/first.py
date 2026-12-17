"""Finite exact tests for mq-first-below.md. Python 3.10+ standard library.

All weights are integers divided by the sum of their tuple. Ties are allowed.
These tests cover only the first descent and assume the main norm budget.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def partitions(n, cap, length):
    if not n:
        yield ()
    elif length:
        for a in range(min(n, cap), 0, -1):
            if length*a < n:
                break
            for rest in partitions(n-a, a, length-1):
                yield (a,) + rest


def bits(mask):
    while mask:
        atom = mask & -mask
        yield atom
        mask ^= atom


def category(row, n):
    p = row[0]
    s = row[1] if len(row) > 1 else 0
    if 20*p <= 3*n:
        return 1
    if 50*p <= 11*n:
        return 2
    if 3*p < n:
        return 3
    if 50*s >= 21*n:
        return 4
    if 25*s >= 3*n:
        return 5
    return 6


def greedy(B, mass):
    X = Y = 0
    for bit in bits(B):
        if mass(X) <= mass(Y):
            X |= bit
        else:
            Y |= bit
    return X


def fourth_ninths(B, mass, n):
    lo = 9*mass(B)-4*n
    if lo <= 0:
        return 0
    for bit in bits(B):
        if 9*mass(bit) >= lo:
            return bit
    R = 0
    for bit in bits(B):
        R |= bit
        if 9*mass(R) >= lo:
            return R
    raise ArithmeticError("infeasible split")


def reduced(n, values):
    a, b = values
    g = gcd(n, a, b)
    return n//g, a//g, b//g


def profiles():
    y = {i: set() for i in range(1, 7)}
    z = {i: set() for i in y}
    counts = Counter()

    def inspect(row, mass, projections, label):
        n, full = sum(row), (1 << len(row))-1
        c = category(row, n)
        p = row[0]
        s = row[1] if len(row) > 1 else 0
        marked = 100*p >= n
        counts[label+"_blocks"] += 1
        for B in projections:
            if (B & 1 if marked else 2*mass(B) > n):
                continue
            counts[label+"_projections"] += 1
            counts[f"class_{c}"] += 1
            counts["unmarked"] += int(not marked)
            counts["empty"] += int(B == 0)
            counts["max_at_0.01"] += int(100*p == n)
            counts["max_at_0.15"] += int(20*p == 3*n)
            counts["max_at_0.22"] += int(50*p == 11*n)
            counts["max_at_1/3"] += int(3*p == n)
            counts["second_at_0.42"] += int(50*s == 21*n)
            counts["second_at_0.12"] += int(25*s == 3*n)
            pre = greedy(B, mass)
            u, v = mass(pre), mass(B ^ pre)
            check(pre & ~B == 0 and abs(u-v) <= p and 2*max(u, v) <= n,
                  "ordinary split for the last main layer, first gap and high successors")
            R = pre
            if c <= 3:
                lo = (49, 16, 0)[c-1]
                extra = 0
                for bit in bits(full ^ B):
                    if 200*(max(u, v)+extra) >= 49*n and 200*(min(u, v)+extra) >= lo*n:
                        break
                    R |= bit
                    extra += mass(bit)
                check(200*max(mass(R), mass(R ^ B)) >= 49*n and
                      200*min(mass(R), mass(R ^ B)) >= lo*n, "two simultaneous lower bounds")
                if c == 1:
                    check(200*max(mass(R), mass(R ^ B)) <= 109*n, "class I upper")
                elif c == 2:
                    check(25*max(mass(R), mass(R ^ B)) <= 13*n, "class II upper")
            elif c in (4, 5) and 2*mass(B) <= n:
                lo = 49 if c == 4 else 24
                R = 0 if 200*mass(B) >= lo*n else 2
                check(R == 0 or (len(row) >= 2 and not B & 2), "second atom outside B")
            yy = mass(R), mass(R ^ B)
            check(50*max(yy) <= 29*n, "0.58 upper")
            check(200*max(yy) >= (49, 49, 49, 49, 24, 0)[c-1]*n, "large y lower")
            counts["outside_support"] += int(bool(R & ~B))
            counts["y_at_0.58"] += int(50*max(yy) == 29*n)
            # The split used on this block if it occurs immediately after
            # a selected block. For cases V and VI this split also works
            # when the selected predecessor is of any earlier class.
            T = fourth_ninths(B, mass, n) if c == 5 else pre
            zz = mass(T), mass(T ^ B)
            check(not T & ~B and sum(zz) == mass(B), "split of the common restriction")
            check((mass(T ^ B), mass((T ^ B) ^ B)) == zz[::-1], "orientation reversal")
            check(2*max(zz) <= n, "large z bound")
            if c >= 2:
                check(40*min(zz) <= 17*n, "small z in classes II-VI")
            if c >= 3:
                check(100*min(zz) <= 39*n, "small z in classes III-VI")
            if c >= 5:
                check(3*min(zz) <= n and 9*max(zz) <= 4*n, "class V and VI cuts")
            if c == 6:
                check(150*max(zz) <= 59*n, "class VI upper")
            y[c].add(reduced(n, yy))
            z[c].add(reduced(n, zz))

    # Exhaust all projections of all sorted partitions in this box.
    for n in range(1, 19):
        for row in partitions(n, n, 9):
            sums = [0]
            for p in row:
                sums += [x+p for x in sums]
            inspect(row, sums.__getitem__, range(len(sums)), "exhaustive")
    # Extra blocks hit sharp category boundaries and the 0.58 endpoint.
    extra = ((15, 15, 14, 14, 14, 14, 14), (22, 21, 20, 19, 18),
             (42, 42, 16), (40, 12, 12, 12, 12, 12), (34, 11, 11, 11, 11, 11, 11))
    for row in extra:
        check(sum(row) == 100 and tuple(sorted(row, reverse=True)) == row, "extra partition")
        sums = [0]
        for p in row:
            sums += [x+p for x in sums]
        inspect(row, sums.__getitem__, range(len(sums)), "extra")
    # At >= 100 tied atoms, use one representative of each possible
    # cardinality, reserving atom zero when the 0.01 mark is active.
    for n in (99, 100, 101, 127, 201):
        marked = n <= 100
        projections = [((1 << t)-1) << int(marked) for t in range(n if marked else n//2+1)]
        inspect((1,)*n, int.bit_count, projections, "uniform")
    check(all(counts.values()), "all events and boundary classes reached")
    counts["distinct_y"] = [len(y[c]) for c in y]
    counts["distinct_z"] = [len(z[c]) for c in z]
    return y, z, dict(counts)


def comparison_table():
    result = {}
    for label, a, z, expected in (
        ("I and II-IV larger", F(49, 200), F(1, 2), F(83, 41400)),
        ("II smaller", F(2, 25), F(17, 40), F(917, 165600)),
        ("III-V smaller", 0, F(39, 100), F(2183, 414000)),
        ("V larger", F(3, 25), F(4, 9), F(59, 20700)),
        ("VI", 0, F(59, 150), F(91, 207000)),
        ("high successor", 0, F(1, 2), F(4, 5175))):
        rho = F(44, 25)
        beta = (F(2, 3)+rho*(1-a))/(1+rho)
        gamma = rho if label == "high successor" else F(29, 20)
        gap = gamma*(1-z)-beta
        check(gap == expected and gap >= F(91, 207000), "exact exponent table")
        result[label] = {"beta": str(beta), "gap": str(gap)}
    return result


def exponents(y, z):
    pairs = swapped = tests = 0
    minimum = {}
    for c in y:
        for d in range(c, 7):
            least_n, least_d = 10, 1
            for (n, y0, y1), (k, z0, z1) in product(y[c], z[d]):
                pairs += 1
                if (y0-y1)*(z0-z1) < 0:
                    z0, z1 = z1, z0
                    swapped += 1
                check((y0-y1)*(z0-z1) >= 0, "parity orientation")
                for a, b in ((y0, z0), (y1, z1)):
                    # beta is monotone for fixed a/n. Its two endpoints
                    # on the closed rho interval therefore suffice.
                    for num, den in ((29, 20), (44, 25)):
                        bn = 2*den*n+3*num*max(a, n-a)
                        bd = 3*n*(num+den)
                        gn = 29*(k-b)*bd-20*k*bn
                        gd = 20*k*bd
                        check(gn*207000 >= gd*91, "uniform low-successor margin")
                        check((44*bd-50*bn)*5175 >= 4*50*bd, "high successor margin")
                        if gn*least_d < gd*least_n:
                            least_n, least_d = gn, gd
                        tests += 1
            check(least_n < 10*least_d, "transition was exercised")
            minimum[f"{c} to {d}"] = str(F(least_n, least_d))
    return {"profile_pairs": pairs, "swaps": swapped, "parity_endpoint_checks": tests,
            "minimum_low_gap_by_class_pair": minimum}


def startup():
    # q, raw and H are base-two logarithms of Q_r, Q_{r0} and N_0.
    count = 0
    for raw, H, slack in product((1, 100, 1000), (0, 1, 200), (1, 50)):
        q = 30*(2+H+F(raw, 3))+slack
        bound = 2+H+F(raw, 3)+F(2, 3)*q
        check(bound < F(7, 10)*q < F(29, 40)*q, "prefix")
        count += 1
    # With a half-weight successor atom, assigning its larger z to
    # y = 0 need not give a strict gain. This concerns only the estimate.
    rho = F(29, 20)
    bad = (F(2, 3)+rho)/(1+rho)
    check(bad > rho/2 and F(99, 100) > rho/2, "negative controls")
    return {"prefix_checks": count, "bad_pairing_beta": str(bad),
            "successor_exponent": str(rho/2), "weak_prefix_bound": "99/100"}


if __name__ == "__main__":
    path = Path(__file__)
    y, z, counts = profiles()
    data = {"status": "PASS", "script_sha256": sha256(path.read_bytes()).hexdigest(),
            "scope": ("Normalized integer weights. Exhaustive partitions up to total 18 "
                      "with at most nine parts, five extra partitions and five equal-weight "
                      "blocks by cardinality. This is not a field or full descent test."),
            "profiles": counts, "table": comparison_table(),
            "comparisons": exponents(y, z), "startup": startup()}
    path.with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode("utf-8"))
    print(data["status"], data["script_sha256"])
