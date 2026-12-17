"""Exact finite checks for the quotient ordering problem. Python 3.10+."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def primes_after(n, count):
    ans = []
    x = max(3, n + 1)
    x += not (x % 2)
    while len(ans) < count:
        if all(x % j for j in range(3, isqrt(x) + 1, 2)):
            ans.append(x)
        x += 2
    return ans


def quotients(rank):
    """Each edge carries the actual coset outside H, and the new subspace."""
    zero = (0,)
    table = {}
    todo = {zero}
    while todo:
        H = todo.pop()
        outside = set(range(1 << rank)).difference(H)
        rows = []
        while outside:
            x = min(outside)
            coset = tuple(sorted(x ^ h for h in H))
            outside.difference_update(coset)
            K = tuple(sorted(H + coset))
            if K not in table:
                todo.add(K)
            rows.append((coset, K))
        table[H] = rows
    return dict(sorted(table.items(), key=lambda item: (-len(item[0]), item[0])))


def analyse(table, labels, details=False):
    """Compare all paths by dynamic programming with the separate cut formula."""
    if any(all(x in H for x in labels) for H in table if table[H]):
        return None
    cuts = {}
    dp = {}
    greedy = {}
    graph = {}
    checks = 0
    for H, rows in table.items():
        den = prod(l for x, (l, g) in labels.items() if x not in H)
        edges = []
        for coset, K in rows:
            num = local = 1
            for x in coset:
                if x in labels:
                    l, g = labels[x]
                    local *= l
                    num *= g
            if num * local == 1:
                continue
            score = Fraction(num, den // local)
            edges.append((num * local, score, K, coset, den, local, num))
        graph[H] = edges
        if den == 1:
            dp[H] = None  # already at the goal, bottleneck +infinity
            continue
        best = max(edges)
        check(sum(e[0] == best[0] for e in edges) == 1, "unique largest class")
        greedy[H] = best
        cuts[H] = max(e[1] for e in edges)
        via_any = []
        for _, score, K, *_ in edges:
            via_any.append(score if dp[K] is None else min(score, dp[K]))
            checks += 1
        dp[H] = max(via_any)

    start = (0,)
    threshold = min(cuts.values(), default=None)
    check(dp[start] == threshold, "path value and minimum over all quotients")
    path = []
    H = start
    while H in greedy:
        step = greedy[H]
        path.append((H, step))
        H = step[2]
    check(min((row[1][1] for row in path), default=None) == threshold,
          "greedy bottleneck")

    # Exhaust all eligible moves, including those after the denominator is gone.
    # Check that the final closed space agrees with the intersection of ALL
    # closed spaces, including ones not visited from the initial space.
    tests = {Fraction(1)}
    if threshold is not None:
        tests.update((threshold, threshold / 2))
    legal = 0
    for bound in sorted(tests):
        final = {}
        intersection = set(next(iter(table)))
        for H, moves in graph.items():
            outcomes = set()
            for _, score, K, *_ in moves:
                if score > bound:
                    outcomes.add(final[K])
                    legal += 1
            check(len(outcomes) <= 1, "order-independent closure")
            if not outcomes:
                intersection.intersection_update(H)
            final[H] = next(iter(outcomes), H)
        check(set(final[start]) == intersection, "smallest closed space")
        check((dp[final[start]] is None) == (threshold is None or bound < threshold),
              "strict threshold including equality")
    if not details:
        return checks, len(tests), legal, threshold
    steps = [{"H": list(H), "coset": list(e[3]), "a": e[4], "L": e[5],
              "G": e[6], "score": str(e[1])} for H, e in path]
    return {"labels": [[x, l, g] for x, (l, g) in sorted(labels.items())],
            "greedy": steps, "best": str(threshold),
            "minimizing_subspaces": [list(H) for H in cuts if cuts[H] == threshold],
            "min_cut_nonzero_H": str(min((b for H, b in cuts.items() if len(H) > 1),
                                       default=None))}


def exhaust_three():
    table = quotients(3)
    check(len(table) == 16, "subspaces in dimension three")
    ps = primes_after(1, 14)
    counts = dict(assignments=0, spanning=0, empty_denominator=0,
                  paths_dp_edges=0, threshold_runs=0, all_legal_edges=0,
                  passes_at_one=0, fails_at_one=0)
    for kinds in product(range(4), repeat=7):
        counts["assignments"] += 1
        labels = {i + 1: (ps[i] if k & 1 else 1, ps[13-i] if k & 2 else 1)
                  for i, k in enumerate(kinds) if k}
        result = analyse(table, labels)
        if result is None:
            continue
        counts["spanning"] += 1
        moves, tests, legal, value = result
        counts["paths_dp_edges"] += moves
        counts["threshold_runs"] += tests
        counts["all_legal_edges"] += legal
        if value is None:
            counts["empty_denominator"] += 1
        counts["passes_at_one" if value is None or value > 1 else "fails_at_one"] += 1
    check(counts["spanning"] == 4**7 - 7 * (4**3 - 3 * 3 - 1) - 7 * 3 - 1,
          "count by span")
    return counts


def external_first():
    # Coordinates x=1, y=2 and tau=4. Build the words independently.
    p, q, r, u, v, h = (primes_after(n, 1)[0] for n in (10**10, 1000, 2000, 10, 20, 10**7))
    columns = [(p, 4), (q, 5), (r, 6), (u, 1), (v, 2), (h, 3)]
    words = [prod(prime for prime, vec in columns if (vec & z).bit_count() % 2)
             for z in range(8)]
    w = words[4]
    check(len(set(words)) == 8 and w == p*q*r, "full block")
    check(words[7] == p*u*v and words[3] == q*r*u*v, "small alternatives")
    check(h*h < w and p > q*r and u < r and v < q and h > q*r, "scales")
    check(all(min(d for d in words if d % pivot == 0) < w
              for pivot in (p, q, r)), "three pivot comparisons")
    result = analyse(quotients(2), {1: (q, u), 2: (r, v), 3: (1, h)}, True)
    check(result["greedy"][0]["coset"] == [3], "pure exterior first")
    check(Fraction(result["best"]) == min(Fraction(h, q*r), u*v), "exact value")
    return dict(primes=[p, q, r, u, v, h], words=words, J_over_a=str(Fraction(p, q*r)),
                quotients=result)


def deep_certificate(rank):
    t = 2**rank - 1
    L = primes_after(10 if rank == 2 else 1, t)
    D = prod(L)
    G = primes_after(isqrt(D), t)
    check(len(set(L + G)) == 2*t and max(x*y for x, y in zip(L, G)) < D,
          "small initial scores")
    check(G[0]**2 > D, "every merger is large")
    result = analyse(quotients(rank), {j+1: pair for j, pair in enumerate(zip(L, G))},
                     True)
    check(result["minimizing_subspaces"] == [[0]], "only the original quotient")
    check(Fraction(result["best"]) < 1 < Fraction(result["min_cut_nonzero_H"]),
          "all proper nontrivial quotients miss the obstruction")
    return result


def examples():
    late = analyse(quotients(3), {1: (3, 1009), 2: (5, 11), 4: (7, 13)}, True)
    check([e["score"] for e in late["greedy"]] == ["1009/35", "13/5", "11"],
          "critical step can occur later")
    check(late["minimizing_subspaces"] == [[0, 1]], "intermediate certificate")
    short = analyse(quotients(2), {1: (3, 11), 2: (1, 101)}, True)
    check(len(short["greedy"]) == 2 and short["best"] == "11", "one step also works")
    return dict(late=late, more_steps=short, exterior=external_first(),
                deep={str(rank): deep_certificate(rank) for rank in (2, 3, 4)})


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "scope": "Finite quotient ordering and strict thresholds only. "
                       "No certification of infinite sequences or arithmetic descent.",
              "exhaustive": exhaust_three(), "examples": examples()}
    data = (json.dumps(report, indent=2) + "\n").encode("utf-8")
    path = script.with_suffix(".json")
    if args.check:
        check(path.read_bytes() == data, "record or source hash mismatch")
    else:
        path.write_bytes(data)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
