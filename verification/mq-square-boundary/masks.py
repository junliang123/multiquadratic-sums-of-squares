"""Exact finite checks of four weights, translation and auxiliary support.

Python 3.10+ standard library. Integer scales are used throughout. Numerical
four-tuples in the translation test need not be realizable by prime blocks.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def partitions(total, maximum, length):
    if not total:
        yield ()
    elif length:
        for a in range(min(total, maximum), 0, -1):
            if length*a >= total:
                for rest in partitions(total-a, a, length-1):
                    yield (a,)+rest


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def discrepancy(mask, mass):
    first = second = 0
    for bit in bits(mask):
        if mass[first] <= mass[second]:
            first |= bit
        else:
            second |= bit
    return first


def split_third(mask, mass, total):
    """Both parts must weigh at most a third, not just differ by a third."""
    if 3*mass[mask] <= total:
        return 0
    lo = 3*mass[mask]-total
    for bit in bits(mask):
        if 3*mass[bit] >= lo:
            return bit
    chosen = 0
    for bit in bits(mask):
        chosen |= bit
        if 3*mass[chosen] >= lo:
            return chosen
    raise ArithmeticError("split did not terminate")


def select(A, B, mass, total, marked, counts):
    X, Y, Z = A & ~B, B & ~A, A & B
    if marked:
        counts["marked"] += 1
        return discrepancy(X, mass) | discrepancy(Y, mass) | discrepancy(Z, mass)
    if 6*mass[Z] >= total:
        counts["large_intersection"] += 1
        return 0
    counts["small_intersection"] += 1
    X0, Y0 = (split_third(s, mass, total) for s in (X, Y))
    check(3*max(mass[X0], mass[X ^ X0], mass[Y0], mass[Y ^ Y0]) <= total,
          "one-third pieces")
    # Orient Z so the designated heavy sides have odd total bit parity.
    # With an empty or tied group either side can be designated heavy.
    x = int(mass[X ^ X0] > mass[X0])
    y = int(mass[Y ^ Y0] > mass[Y0])
    return X0 | Y0 | (Z if x ^ y else 0)


def single_blocks():
    counts = dict(partitions=0, marked=0, large_intersection=0, small_intersection=0,
                  coincident_labels=0, translated_sets=0, tight_single=0,
                  tight_pair=0, tight_mean=0)
    for total in range(1, 11):
        for parts in partitions(total, total, 6):
            counts["partitions"] += 1
            size = 1 << len(parts)
            mass = [0]*size
            for s in range(1, size):
                mass[s] = mass[s & (s-1)]+parts[(s & -s).bit_length()-1]
            marked = 3*parts[0] >= total
            legal = [s for s in range(size)
                     if (not s & 1 if marked else 2*mass[s] <= total)]
            for A, B in product(legal, repeat=2):
                e = (0, A, B, A ^ B)
                counts["coincident_labels"] += int(len(set(e)) < 4)
                R = select(A, B, mass, total, marked, counts)
                check(not R & ~(A | B), "support")
                w = [mass[R ^ s] for s in e]
                two = sum(sorted(w)[-2:])
                check(3*max(w) <= 2*total and 6*two <= 7*total, "single and pair")
                check(sum(w) == 2*mass[A | B] <= 2*total, "average")
                check(not marked or two <= total, "marked pair")
                counts["tight_single"] += int(3*max(w) == 2*total)
                counts["tight_pair"] += int(6*two == 7*total)
                counts["tight_mean"] += int(sum(w) == 2*total)
                for t in range(4):
                    Rt = R ^ e[t]
                    check(all(mass[Rt ^ e[j]] == w[j ^ t] for j in range(4)),
                          "translation even with equal projections")
                    counts["translated_sets"] += 1
    return counts


def margin(v, unit):
    """Greatest possible d, in integer units. Here unit is a multiple of 6."""
    check(unit % 6 == 0 and sum(v) % 4 == 0, "exact integer margin scale")
    return min(2*unit//3-max(v), 7*unit//6-sum(sorted(v)[-2:]),
               unit//2-sum(v)//4)


def translation(u, w, unit):
    if 18*max(w) <= 11*unit:
        return u.index(max(u)) ^ w.index(min(w))
    return u.index(min(u)) ^ w.index(max(w))


def pairing_grid():
    # Grid 0, 1/6, ..., 2/3. Use unit 72 so averages and the extra
    # 11/18 endpoint example are all represented without rounding.
    unit = 72
    grid = [v for v in product(range(0, 49, 12), repeat=4)
            if margin(v, unit) >= 0]
    counts = dict(grid_vectors=len(grid), cases=0, small_maximum=0, large_maximum=0,
                  strict_cases=0, nonzero_translation=0, equality_cases=0)
    for u in grid:
        d = margin(u, unit)
        for w in grid:
            t = translation(u, w, unit)
            v = tuple(2*u[j]+3*w[j ^ t] for j in range(4))
            check(max(v) <= 3*unit-d, "strict simultaneous pairing")
            check(margin(v, 5*unit) >= 2*d, "propagated grid margin")
            counts["cases"] += 1
            counts["strict_cases"] += int(d > 0)
            counts["nonzero_translation"] += int(t != 0)
            counts["equality_cases"] += int(max(v) == 3*unit-d)
            key = "small_maximum" if 18*max(w) <= 11*unit else "large_maximum"
            counts[key] += 1
    # At w_max = 11/18 and d = 1/12 the stated d/2 saving can be exact
    # for the deterministic choice of a largest old and smallest new label.
    u, w = (39, 39, 21, 21), (44, 24, 24, 40)
    d = margin(u, unit)
    t = translation(u, w, unit)
    check(12*d == unit and margin(w, unit) >= 0 and 18*max(w) == 11*unit,
          "threshold tuple")
    check(max(2*u[j]+3*w[j ^ t] for j in range(4)) == 3*unit-d,
          "threshold equality")
    counts["threshold_example"] = {"unit": unit, "u": u, "w": w, "d": d, "shift": t}
    return counts


def recurrence():
    # Carry unnormalized u*H in units of 1/72. H and T are integers,
    # T/H >= 3/2. No rounding of the strict margin is needed.
    unit = 72
    H, dH = 2, 72
    old = [0]*4
    samples = [(44, 24, 24, 40), (48, 36, 24, 36), (36, 36, 36, 36),
               (12, 48, 36, 24), (0, 48, 36, 24)]
    for step in range(100):
        T = (3*H+1)//2 if step % 2 else (step+2)*H
        w = samples[step % len(samples)]
        check(margin(w, unit) >= 0 and 2*T >= 3*H, "recurrence inputs")
        t = translation(old, w, unit)
        old = [old[j]+T*w[j ^ t] for j in range(4)]
        check(6*max(old) <= 6*T*unit-3*dH-(2*T-3*H)*unit, "extra slack for large r")
        H += T
        check(margin(old, H*unit) >= dH, "constant absolute margin")
    return {"steps": 100, "fixed_absolute_margin": str(Fraction(dH, unit)),
            "last_normalized_margin_bound": str(Fraction(dH, H*unit))}


def coverage():
    # Four atoms in each block. Exhaust all A, B and desired subsets R
    # independently of their weights. Repeat for both parities of the
    # number of higher main words with common projection B.
    full = 15
    selected = unselected = 0
    for parity, B in product((0, 1), range(16)):
        common = B if parity else 0
        W2 = B ^ common ^ full
        for R in range(16):
            check((R & ~B) & ~W2 == 0, "selected block coverage")
            selected += 1
        for A in range(16):
            W2 = B ^ common ^ A
            check((W2 & ~B) == (A & ~B), "ordinary block projection")
            for R in range(16):
                if R & ~(A | B):
                    continue
                a1, a2 = R & B, R & ~B
                check(a1 | a2 == R and not a2 & (B | ~W2), "exact ordinary coverage")
                unselected += 1
    # Simultaneous realization by one XOR, on a tower with both kinds of block.
    words = [0, 0, 0]
    W1 = W20 = desired = 0
    for i, B in enumerate((3, 4, 8, 9, 1, 10), 1):
        A = 1 << (i % 4)
        base = 4*(i-1)
        W1 |= B << base
        W20 |= B << base
        for j, level in enumerate((2, 4, 6)):
            here = 0 if level < i else full if level == i else A if level == i+1 else B
            words[j] |= here << base
        desired |= (full if i % 2 == 0 else A | B) << base
    W20 |= 3 << 24
    W2 = W20 ^ words[0] ^ words[1] ^ words[2]
    check(W2 >> 24 == W20 >> 24, "upper projections unchanged")
    check(not desired & ~(W1 | W2), "single XOR covers all choices at once")
    check(bool(desired & ~(W1 | W20)), "coverage before XOR should fail in this example")
    return {"selected": selected, "unselected": unselected,
            "simultaneous_blocks": 6, "simultaneous_main_words": 3}


if __name__ == "__main__":
    path = Path(__file__)
    result = {"status": "PASS", "script_sha256": sha256(path.read_bytes()).hexdigest(),
              "scope": ("Finite combinatorics only. Blocks use positive integer weight "
                        "partitions of totals 1 to 10 in at most six parts. The grid "
                        "uses abstract four-tuples, without requiring a field realization."),
              "blocks": single_blocks(), "pairing": pairing_grid(),
              "iteration": recurrence(), "coverage": coverage()}
    path.with_suffix(".json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(json.dumps(result, indent=2))
