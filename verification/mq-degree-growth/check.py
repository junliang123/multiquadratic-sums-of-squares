"""Deterministic toy checks for two lower bounds on quadratic Waring length.

The examples test finite identities. They do not test the asymptotic
existence of random hypergraphs or theorems over all number fields.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, factorial, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def gram(rows):
    columns = list(zip(*rows))
    return tuple(tuple(int(i == j) + sum(a*b for a, b in zip(u, v))
                       for j, v in enumerate(columns)) for i, u in enumerate(columns))


def recover_signed_rows():
    # Small example. The missing-pair cutoff here is relaxed to 2.
    m, k, holes = 18, 8, 2
    supports = [tuple(range(8)), (0, 1, 8, 9, 10, 11, 12, 13),
                (2, 3, 8, 9, 14, 15, 16, 17)]
    negatives = [{4, 7}, {1, 10, 11}, {3, 15}]
    rows = [tuple((1-2*int(i in neg))*int(i in supp) for i in range(m))
            for supp, neg in zip(supports, negatives)]
    G = gram(rows)
    graph = [sum(1 << j for j in range(m) if i != j and G[i][j]) for i in range(m)]
    canceled = [(i, j) for i, j in combinations(range(m), 2)
                if not G[i][j] and any(row[i]*row[j] for row in rows)]
    check(canceled == [(0, 1), (2, 3)] and G[8][9] == 2, "signed pair multiplicity")
    histogram = Counter()
    decoded = set()
    candidates = 0
    for S in combinations(range(m), k):
        mask = sum(1 << i for i in S)
        degrees = [(nb & mask).bit_count() for nb in graph]
        lost = comb(k, 2)-sum(degrees[i] for i in S)//2
        histogram[lost] += 1
        if lost <= holes:
            candidates += 1
            decoded.add(tuple(i for i in range(m) if 2*degrees[i] > k))
    check(sum(histogram.values()) == comb(m, k), "all subsets tested")
    check(decoded == set(supports), "recovered support collection")
    # Reconstruct signs on the graph of pairs contained in only one row.
    pair_count = Counter(pair for S in decoded for pair in combinations(S, 2))
    output = []
    edge_counts = []
    for S in sorted(decoded):
        signs = {S[0]: 1}
        todo = [S[0]]
        while todo:
            i = todo.pop()
            for j in S:
                if i == j or pair_count[tuple(sorted((i, j)))] != 1:
                    continue
                check(abs(G[i][j]) == 1, "exclusive pair")
                value = signs[i]*G[i][j]
                if j in signs:
                    check(signs[j] == value, "consistent signs around cycles")
                else:
                    signs[j] = value
                    todo.append(j)
        check(len(signs) == k, "connected exclusive graph")
        edge_counts.append(sum(pair_count[e] == 1 for e in combinations(S, 2)))
        output.append(tuple(signs.get(i, 0) for i in range(m)))
    normalized = [tuple(x*next(y for y in row if y) for x in row) for row in rows]
    check(sorted(normalized) == sorted(output) and gram(output) == G, "signed reconstruction")
    return {"scope": "toy; relaxed missing-pair threshold", "m": m, "k": k,
            "hole_limit": holes, "tested_subsets": sum(histogram.values()),
            "candidates": candidates, "canceled_pairs": canceled,
            "reinforced_pair": [8, 9], "exclusive_edge_counts": edge_counts,
            "reconstructed_rows": output}


def integer_index(x):
    # Order 0,1,-1,2,-2,... for interpolation at signed integers.
    return 2*abs(x)-int(x > 0)


def integer_at(i):
    return (i+1)//2 if i % 2 else -(i//2)


def interpolation():
    # Work with the full ordered matrix, including the diagonal.
    m = 3
    rows = list(product((-1, 0, 1), repeat=m))
    matrices = {sum(gram((u, v)), ()) for u, v in product(rows, repeat=2)}
    def score(g):
        return sum(map(integer_index, g))
    ordered = sorted(matrices, key=lambda x: (score(x), x))
    evaluations = []
    for g in ordered:
        values = []
        for h in ordered:
            value = prod(y-integer_at(j) for x, y in zip(g, h) for j in range(integer_index(x)))
            values.append(value)
        evaluations.append(values)
    for i, g in enumerate(ordered):
        check(all(v == 0 for v in evaluations[i][:i]), "vanishing at earlier indices")
        check(abs(evaluations[i][i]) == prod(factorial(integer_index(x)) for x in g),
              "nonzero diagonal")
        check(2*score(g) <= 4*sum(map(abs, g)), "degree in row entries")
    check(any(min(g) < 0 for g in ordered), "negative Gram entries")
    check(any(evaluations[i][j] for i, j in combinations(range(len(ordered)), 2)),
          "nontrivial upper triangle")
    return {"dimension": m, "input_matrices": len(rows)**2, "distinct_grams": len(ordered),
            "tested_entries": len(ordered)**2, "max_degree_in_row_entries": 2*max(map(score, ordered)),
            "nonzero_diagonal": len(ordered),
            "evaluation_sha256": sha256(json.dumps(evaluations).encode()).hexdigest()}


def multisets():
    m, r = 3, 3
    costs = [sum(row) for row in product((0, 10, 10, 11), repeat=m) if any(row)]
    # The two weight-10 choices are distinct signs even when costs coincide.
    check(len(costs) == 4**m-1, "all nonempty row types")
    direct = Counter()
    for size in range(r+1):
        for indices in combinations_with_replacement(range(len(costs)), size):
            direct[size, sum(costs[i] for i in indices)] += 1
        check(sum(v for (j, _), v in direct.items() if j == size) ==
              comb(len(costs)+size-1, size), "multiset size")
    # Multiply grouped factors (1-y*x^w)^(-multiplicity) through y^r.
    gf = Counter({(0, 0): 1})
    weights = Counter(costs)
    for weight, count in sorted(weights.items()):
        nxt = Counter()
        for (j, k), old in gf.items():
            for l in range(r-j+1):
                nxt[j+l, k+weight*l] += old*comb(count+l-1, l)
        gf = nxt
    check(gf == direct, "all bivariate coefficients agree")
    # Logarithmic derivative in y gives j*G_j=sum_l P(x^l)*G_(j-l).
    x = F(2, 3)
    values = [sum(v*x**k for (u, k), v in direct.items() if u == j) for j in range(r+1)]
    for j in range(1, r+1):
        rhs = sum(((1+2*x**(10*l)+x**(11*l))**m-1)*values[j-l] for l in range(1, j+1))
        check(j*values[j] == rhs, "power sums at a rational argument")
    return {"columns": m, "max_rows": r, "cost_unit": "1/10",
            "row_types": len(costs), "types_by_cost": dict(sorted(weights.items())),
            "enumerated_multisets": sum(direct.values()), "nonzero_coefficients": len(direct),
            "counts_by_rows": [sum(v for (u, _), v in direct.items() if u == j)
                               for j in range(r+1)]}


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def check_constants():
    t, p = 2**10, 2**31-1
    check(prime(p) and 2**20*t <= p <= 2**21*t, "sample large prime")
    # Use e<3 and log(t)<10 for the following conservative comparisons.
    check(2*16*t*3**9 < p, "forest probability exponent")
    check(3*t <= F(p, 32), "isolate centers")
    check(F(p, 16*16)-F(2*t, 8) >= F(p, 512), "truncated moment bound")
    check((4096*10**2+3*10)*1024 <= p, "second union bound")
    check((p//16+1)*(p//48+1) > F(p*p, 768), "error polynomial")
    check(F(p, 4)+6*t < F(7*p, 8)-3*t, "polynomial identity")
    check(F(3*p, 4)-6*t >= F(2*p, 3), "surviving directions")
    left = F(2, 3)*(1-F(24576*t*t, p*p)-F(576*t, p))
    right = F(1, t)+F(27*t, p)+F(1, 8)
    check(left > F(1, 2) and right < F(1, 4), "overlap inequality")
    check(t**4+p**3*t <= 2**64*t**4 and 17*5 == 85, "dimension and padding")
    return {"t": t, "p": p, "left": str(left), "right": str(right)}


def degree_at_most(values, degree, p):
    # Evaluate finite differences on consecutive elements of the prime field.
    for _ in range(degree+1):
        values = [(b-a) % p for a, b in zip(values, values[1:])]
    return not any(values)


def finite_field_moments():
    # A toy observed row, separate from the large-parameter existence proof.
    # The true curves meet at two abscissas. A third curve is a paired error
    # with opposite contributions to the two observed colors.
    p = 1031
    check(prime(p) and p % 4 == 3, "toy prime")
    rows = []
    for a in range(p):
        f, g = (a**3+7*a+3) % p, (a**3+a*a+7*a+2) % p
        err = (f-2) % p
        check(err not in {f, g}, "external error")
        rows.append((f, g, err))
    check(sum(f == g for f, g, _ in rows) == 2, "two intersections")
    check(1024*len(rows) <= p*p, "toy error budget")
    colors = ((-1, 0, 2), (0, 1, -2))
    for weights in colors:
        for h in range(9):
            vals = [sum(w*pow(b, h, p) for w, b in zip(weights, row)) % p for row in rows]
            check(degree_at_most(vals, 3*h, p), "moment bound")
    surviving = []
    for i in (0, 1):
        alpha = colors[i][i]
        def L(row, y):
            return (y-row[2])*(y-row[1-i]) % p
        H = [L(row, row[i]) for row in rows]
        check(degree_at_most(H, 6, p) and any(H), "isolating polynomial")
        for j, weights in enumerate(colors):
            values = [alpha*sum(w*L(row, y) for w, y in zip(weights, row)) % p
                      for row in rows]
            check(degree_at_most(values, 6, p), "weighted moment")
            check(all(u*(u-h) % p == 0 for u, h in zip(values, H)), "pointwise identity")
            check(values == (H if i == j else [0]*p), "common color")
        surviving.append(sum(h != 0 for h in H))
    return {"scope": "toy row with external errors; not a full competing matrix",
            "p": p, "errors": len(rows), "moments": 18, "weighted_moments": 4,
            "surviving_directions": surviving}


def main():
    raw = Path(__file__).read_bytes()
    return {"status": "PASS", "script_sha256": sha256(raw).hexdigest(),
            "signed_cliques": recover_signed_rows(), "interpolation": interpolation(),
            "multisets": multisets(), "five_fourths_constants": check_constants(),
            "finite_field_moments": finite_field_moments()}


if __name__ == "__main__":
    result = main()
    Path(__file__).with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(result["status"], result["script_sha256"])
