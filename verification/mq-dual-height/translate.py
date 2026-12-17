"""Finite exact checks of the English mq-dual-height proof, Sections 4-5.

Python 3.10+ standard library. Reuse only arithmetic and block construction
from under.py. The English recurrence and whole-gap translation are tested
here separately from the Chinese manuscript's terminal-block construction.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__)
UNDER = HERE.with_name("under.py")
# Execute the source directly, without importing a module or writing a cache.
helpers = run_path(str(UNDER))
alpha, c, block = helpers["rho"], helpers["c"], helpers["block"]
floor_beta = F("1.3027")
cap, pair = F(2, 3), F("1.132")
labels = range(4)


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def constants():
    g, loss = floor_beta, F(1, 100000)
    check(alpha*(1+alpha) == 3 and c*(1+alpha) == 1 and alpha > g, "endpoint")
    check(c > F(".434") and 2*(1-c) < pair, "initial pair")
    check(c*g+c-F(".501")-loss > F(".38")*g, "initial threshold")
    check(cap/g < F(".512") and pair-g/2 < F(".481"), "second case")
    check(F(".481") < g*(1-F(".512")), "other positions")
    check(F(".962")+2*cap < 1+g-3*loss, "second case extremal sum")
    check(pair/2-g/2 < F("-.085"), "recovery exponent")
    check(F(".016")+pair/2+g/2 < F(".58")*(1+g), "geometric bound")
    check(F(".016")+cap < 1, "largest conjugate")
    check(F(".001")+F(".6") < g/2, "short shift")
    for cost in (0, 1, 11, 100):
        L = 300000*(cost+1)
        a = F(cost+1, L)
        beta = alpha-F(cost, L)
        check(beta > g and c-a < beta*F(1, 3), "strict one-third bound")
        check(1-3*a < c*(1+beta)-a, "strict protection")
        if cost:
            check(c > beta*F(1, 3) and 1 > c*(1+beta), "omitted loss control")


def invariant(y, a, scale=F(1)):
    # y is a numerator with denominator scale. a is A_0/L before the step.
    high, second, _, low = sorted(y, reverse=True)
    check(high <= cap*scale and low <= c*scale-a, "extremes")
    check(high+second <= pair*scale, "all pair sums")
    check(high+low <= scale-3*a and sum(y) <= 2*scale-6*a, "absolute deficits")


def translate(x, shift):
    return [x[j ^ shift] for j in labels]


def step(old, spec, beta, a):
    invariant(old, a)
    R, _, _, offsets, mass, weights, total, x = spec
    R = R.copy()
    high, _, third, low = sorted(old, reverse=True)
    hi = old.index(high)
    lo = 3-old[::-1].index(low)
    mid = sorted(labels, key=lambda j: -old[j])[2]
    scale = 1+beta
    target = c*scale-a

    def toggle():
        atom = min(R ^ offsets[x.index(min(x))])
        weight = mass({atom})
        R.symmetric_difference_update({atom})
        changed = weights(R)
        check(min(changed) <= min(x)-weight and max(changed) <= max(x)+weight,
              "toggle progress")
        check(min(changed)+max(changed) <= total, "toggle sum")
        return changed

    if 2*high < beta and beta*max(x) < beta-high:
        mode, index = "1", lo
        while low+beta*min(x) > target:
            mode = "1_toggle"
            x = toggle()
        if mode == "1_toggle":
            check(max(x) <= 1-c, "case 1 protection")
        source = x.index(min(x))
    elif 2*high >= beta and beta*max(x) <= high:
        mode, index = "2", hi
        while beta*min(x) >= beta-high:
            mode = "2_toggle"
            x = toggle()
        check(beta*max(x) <= high, "case 2 protection")
        source = x.index(min(x))
    else:
        source = x.index(max(x))
        t = 1-max(x)
        check(beta*t <= high and high+beta*t < beta, "case 3 split")
        if third < beta*t:
            mode, index = "3a", mid
        else:
            mode, index = "3b", lo
            check(total <= 2*t and low < beta*t, "case 3b")
    shift = source ^ index
    R ^= offsets[shift]
    chosen = weights(R)
    check(chosen == translate(x, shift) and sum(chosen) == 2*total, "block translation")
    y = [u+beta*z for u, z in zip(old, chosen, strict=True)]
    check(max(y) < beta, "strict descent")
    invariant(y, a, scale)
    return mode, y, R


def check_terminal(y, scale):
    # The first bit of the label is its least significant bit.
    shifted = translate(y, y.index(max(y)) ^ 1)
    for j in (0, 2):
        check(shifted[j] <= F(".566")*scale, "first input")
        check(shifted[j+1] <= cap*scale, "second input")
        check(shifted[j]+shifted[j+1] <= pair*scale, "product")


def blocks():
    # First atom marked, then the three disjoint regions X, Y, Z.
    samples = [
        ((1,)*3, (1, 1, 0)), ((1,)*4, (1, 1, 1)),
        ((1,)*7, (1, 2, 3)), ((1,)*20, (7, 7, 5)),
        ((1,)*100, (33, 33, 33)), ((1,)*101, (50, 50, 0)),
        ((1,)*30, (0, 0, 29)), ((1,)*501, (200, 200, 100)),
        ((1,), (0, 0, 0)), ((3, 3, 2, 1, 1), (1, 1, 2)),
        ((1,)*10, (3, 3, 3)),
    ]
    return [block(*spec) for spec in samples]


def profiles(specs):
    examples = [
        (".666", ".465", ".45", ".303"), (".65135", ".48065", ".45", ".30"),
        (".6514", ".479", ".434", ".33"), (".620", ".512", ".48", ".37"),
        (".61", ".49", ".48", ".32"), (".50", ".49", ".48", ".424"),
        (".43", ".43", ".43", ".43"), (".50", ".50", ".49", ".43"),
        (".56", ".55", ".54", ".32"), (".65", ".482", ".47", ".34"),
    ]
    betas = (alpha, F(4, 3), F("1.4"), F("1.9"), F(7), F(100))
    counts = Counter()
    for row, spec, beta, cost, start in product(examples, specs, betas, (1, 11), labels):
        a = F(cost+1, cost*300000)
        old = tuple(map(F, row[start:]+row[:start]))
        mode, y, _ = step(old, spec, beta, a)
        check_terminal(y, 1+beta)
        counts[mode] += 1
    check(len(counts) == 6 and sum(counts.values()) == 5280, "branch coverage")
    return {"old_profiles": len(examples), "blocks": len(specs),
            "beta": ["alpha", "4/3", "7/5", "19/10", "7", "100"],
            "loss_profiles": 2, "rotations": 4, "steps": sum(counts.values()),
            "branches": dict(sorted(counts.items()))}


def whole_gap(specs):
    # A toy normalized trajectory. The short common prefix is for checking
    # translation identities, not the required number of primes in a tower.
    initial = [F(".58")]*4
    old = initial
    a = F(1, 200000)
    beta = F(4, 3)
    path = []
    common = block((1,)*101, (0, 0, 100))
    for k, spec in enumerate([common]*9 + specs):
        R, _, _, offsets, _, weights, _, _ = spec
        if k < 9:
            R = R.copy()
            if k == 8:
                while min(old)+beta*min(weights(R)) > c*(1+beta)-a:
                    R.remove(min(R))
                R ^= offsets[old.index(min(old))]
            y = [u+beta*x for u, x in zip(old, weights(R), strict=True)]
            if k == 8:
                invariant(y, a, 1+beta)
        else:
            _, y, R = step(old, spec, beta, a)
        check(max(y) < beta, "trajectory descent")
        old = [z/(1+beta) for z in y]
        a /= 1+beta
        path.append((offsets, weights, R, old))

    for shift in labels:
        replay = initial
        for offsets, weights, R, state in path:
            changed = weights(R ^ offsets[shift])
            y = [u+beta*x for u, x in zip(replay, changed, strict=True)]
            check(max(y) < beta, "translated trajectory descent")
            replay = [z/(1+beta) for z in y]
            check(replay == translate(state, shift), "same translation throughout")
    check_terminal(old, F(1))
    return {"toy_steps": len(path), "translations": 4, "replayed_steps": 4*len(path)}


def main():
    constants()
    specs = blocks()
    record = {
        "status": "PASS",
        "script_sha256": sha256(HERE.read_bytes()).hexdigest(),
        "under_sha256": sha256(UNDER.read_bytes()).hexdigest(),
        "scope": "English recurrence on normalized finite samples, not an infinite tower.",
        "sample": profiles(specs),
        "gap": whole_gap(specs),
    }
    HERE.with_suffix(".json").write_bytes((json.dumps(record, indent=2)+"\n").encode("utf-8"))
    print(record["status"], record["script_sha256"])


if __name__ == "__main__":
    main()
