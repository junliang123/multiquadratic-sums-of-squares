"""Exact finite checks for mq-partner-split.md, Python 3.10+ standard library.

Use integer models of logarithmic weights. A separate check with actual primes
uses direct integer products, with no floating-point approximation to logs.
"""

from hashlib import sha256
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def partitions(n, cap, length):
    if not n:
        yield ()
    elif length:
        for a in range(min(n, cap), 0, -1):
            if a*length < n:
                break
            for tail in partitions(n-a, a, length-1):
                yield (a,)+tail


def subset_sums(row):
    weights = [0]
    for a in row:
        weights += [w+a for w in weights]
    return weights


def best(row):
    weights, n = subset_sums(row), sum(row)
    heavy, mask = min((w, i) for i, w in enumerate(weights) if 2*w >= n)
    diff = 2*heavy-n
    check(diff <= max(row), "best difference bounded by largest atom")
    check(all(a >= diff for i, a in enumerate(row) if mask & (1 << i)),
          "moving one heavy-side atom cannot improve the optimum")
    if diff:
        count = mask.bit_count()
        check(count*diff <= heavy <= count*max(row), "heavy-side count")
        check((2*count-1)*diff <= n, "critical discrepancy")
    return mask, diff


def greedy(row):
    low, high = 0, 0
    for w in row:
        low, high = sorted((low+w, high))
    return low, high


def choose(row, mask):
    return tuple(w for i, w in enumerate(row) if mask & (1 << i))


def additive_cut(active, T0, T1):
    """First partial sum strictly larger than W-T1, including zero."""
    W, x = sum(active), 0
    for a in active:
        if x > W-T1:
            break
        x += a
    check(x < T0 and W-x < T1, "strict additive cut")
    return x, W-x


def small_models():
    rows = subsets = cuts = equality = 0
    for n in range(1, 19):
        for row in partitions(n, n, 8):
            rows += 1
            best(row)
            for mask in range(1 << (len(row)-1)):
                active = choose(row[1:], mask)
                W = sum(active)
                subsets += 1
                low, high = greedy(active)
                check(low+high == W and 2*high <= n and 2*low <= n-row[0], "greedy cutoff")
                # Total capacity n+1/4, scaled by four. Include W=T1,
                # when the empty side would violate strict inequality.
                for B in {1, 4*n, max(1, 4*W), 2*n, max(1, 4*(n-row[0]))}:
                    A = 4*n+1-B
                    x, y = additive_cut(tuple(4*a for a in active), A, B)
                    check(x+y == 4*W, "additive conservation")
                    equality += int(4*W == B)
                    cuts += 1
    check(equality, "strict threshold exercised")
    # If the total capacity is only n, a two-atom block may fail.
    check(not any(x < 1 and 1-x < 1 for x in (0, 1)), "zero-slack negative control")
    return {"partition_totals": [1, 18], "max_parts": 8, "partitions": rows,
            "unmarked_subsets": subsets, "strict_cuts": cuts, "W_equals_T1": equality,
            "negative_control": "For weights (1,1), one atom available and T0=T1=1, "
                                "neither allocation satisfies the two strict inequalities."}


def critical_row(n, extra):
    largest = 500*n*n
    big = tuple(largest-j for j in range(2*n-1))
    return big+(sum(range(2*n-1))+extra,)


def critical_models():
    rows = subsets = marked_heavy = 0
    for n in range(2, 8):
        for extra in (1, 5, 13):
            row = critical_row(n, extra)
            total, odd = sum(row), 2*n-1
            mask, diff = best(row)
            check(odd*max(row) < total and mask.bit_count() == n, "p below critical value")
            check(2*(total-row[0]-(n-1)*diff) < total, "whole remainder bound")
            marked_heavy += int(bool(mask & 1))
            for selected in range(1 << (len(row)-1)):
                active = choose(row[1:], selected)
                low, other = sum(active[:n-1]), sum(active[n-1:])
                check(odd*low <= (n-1)*total and 2*other < total, "subset critical split")
                subsets += 1
            rows += 1
    # At equality either side of an optimal split may contain the mark.
    # This variant checks the case in which the mark is outside the heavy side.
    row = (1,)*5
    heavy = (1, 2, 3)
    check(0 not in heavy and sum(row[i] for i in heavy) == 3 and best(row)[1] == 1,
          "mark can be outside the heavy side")
    return {"n_range": [2, 7], "near_critical_rows": rows, "all_subsets_checked": subsets,
            "marked_on_chosen_heavy_side": marked_heavy, "separate_unmarked_heavy_example": True}


def prime_models():
    """Use actual prime products in the after-partner capacity argument."""
    primes = (3, 5, 7, 11, 13, 17, 19, 23)
    check(all(all(p % a for a in range(2, isqrt(p)+1)) for p in primes), "prime input")
    blocks = cases = exact = 0
    for k in range(1, 7):
        for block in combinations(primes, k):
            blocks += 1
            P = prod(block)
            for mask in range(1 << (k-1)):
                active = choose(block[:-1], mask)
                W = prod(active)
                for B1 in {1, 2, P-1, isqrt(P), P//W, block[-1]}:
                    B0 = (P-1)//B1
                    if B0 == 0:
                        continue
                    check(B0*B1 < P and W*block[-1] <= P, "strict capacity and omitted prime")
                    x = 1
                    for p in active:
                        if (W//x)*B1 < P:
                            break
                        exact += int((W//x)*B1 == P)
                        x *= p
                    check(x*B0 < P and (W//x)*B1 < P, "integer product comparison")
                    cases += 1
    check(exact > 0, "integer equality exercised")
    return {"blocks": blocks, "strict_cuts": cases, "equality_before_next_prime": exact}


def scaled_length(L, cost, row, factor=1):
    unit = sum(row)
    return ((factor*(L+cost)+unit-1)//unit)*unit


def interval(kind, cost, factor, n=0):
    """All logs in this model are base two. cost = log2(kappa)."""
    q = 12
    L = q
    start = q+cost-2
    work = [start, start]
    previous = 0
    if kind == "record":
        pre = [(1,)*3, (1,)*4]
        special = (1,)*5
        num, den = 0, 1
    elif kind == "strict_gap":
        pre = [(4, 3, 2, 1), (1, 1, 1)]
        special = (3, 2)
        num, den = 1, 3
    else:
        pre = [critical_row(n, 2), (1,)*(2*n-1)]
        special = critical_row(n, 1)
        num, den = 1, 2*n-1
    for _ in range(16):
        P = L+cost
        check(max(work) < P, "zero prefix")
        previous, L = P, L+P
    R = L
    check((den-num)*R >= 1000*q*den, "long common prefix")
    heavy, discrepancy = best(special)
    theta2 = sum(special)-discrepancy
    check(2*den*theta2 >= (den-num)*sum(special), "uniform lower bound for theta")
    for row in pre:
        P = scaled_length(L, cost, row)
        if kind == "critical" and den*row[0] < sum(row):
            parts = (sum(row[1:n]), sum(row[n:]))
        else:
            parts = greedy(row[1:])
        check(2*parts[0]*sum(special) <= theta2*sum(row) and 2*parts[1] <= sum(row),
              "caps before partner")
        work = [v+part*(P//sum(row)) for v, part in zip(work, parts)]
        check(max(work) < P, "strict pre-partner comparison")
        previous, L = P, L+P
    # The projection at s may include the marked prime, including all of P_s.
    P = scaled_length(L, cost, special, factor)
    weight = sum(choose(special, heavy))
    parts = (weight, sum(special)-weight)
    work = [v+part*(P//sum(special)) for v, part in zip(work, parts)]
    check(max(work) < P, "strict partner comparison")
    previous, L = P, L+P
    naive_fail = False
    for idx, row in enumerate(((1,)*101, (13, 7, 5, 1), (1,), (5, 3, 2), (1,)*113)):
        P = scaled_length(L, cost, row)
        check(max(work) < previous < P and sum(work) < P, "capacity induction")
        active = tuple(a*(P//sum(row)) for a in row[1:])
        if not idx:
            light, high = greedy(active)
            naive_fail = max(work)+light >= P
        parts = additive_cut(active, P-work[0], P-work[1])
        work = [v+part for v, part in zip(work, parts)]
        check(max(work) < P, "post-partner strict comparison")
        previous, L = P, L+P
    check(sum(work)-2*start <= L-R, "two-side product bound")
    return naive_fail


def intervals():
    totals = {}
    for kind in ("record", "strict_gap", "critical"):
        cases = failures = 0
        for cost, factor in product_cases():
            for n in (range(2, 6) if kind == "critical" else (0,)):
                failures += int(interval(kind, cost, factor, n))
                cases += 1
        totals[kind] = {"cases": cases, "naive_successor_split_failures": failures}
    check(totals["record"]["naive_successor_split_failures"], "large-partner stress")
    return {"log2_kappa": [-6, 0, 3], "partner_scale_factors": [1, 2, 1000, 10**8],
            "cases_by_criterion": totals}


def product_cases():
    for cost in (-6, 0, 3):
        for factor in (1, 2, 1000, 10**8):
            yield cost, factor


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Finite integer log-weight profiles and separate exact prime-product cuts. "
                     "No claim about asymptotic subsequences or number-field representations.",
            "small_blocks": small_models(), "critical": critical_models(),
            "prime_products": prime_models(), "intervals": intervals()}


if __name__ == "__main__":
    report = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(report, indent=2)+"\n").encode())
    print(report["status"], report["script_sha256"])
