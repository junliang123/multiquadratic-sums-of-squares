"""Exact reserve-group apportionment. Python 3.10+, standard library only."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def plus(x, y, scale=1):
    check(len(x) == len(y), "vector length")
    return tuple(a+scale*b for a, b in zip(x, y))


def combine(rows, weights):
    check(len(rows) == len(weights), "linear combination length")
    return tuple(sum(c*v for c, v in zip(weights, col)) for col in zip(*rows))


def squares(row):
    return tuple(z*z for z in row)


def encode(v):
    return [str(x) for x in v]


def blocks(v, sizes):
    out = []
    pos = 0
    for width in sizes:
        out.append(v[pos:pos+width])
        pos += width
    check(pos == len(v), "block partition")
    return out


def subset_sums(rows):
    values = {(0,)*len(rows[0])}
    for row in rows:
        values |= {plus(v, row) for v in values}
    return values


def trinary_maps(groups, other):
    # Maximality is tested at each removal, including all later groups.
    maps = []
    tests = []
    for j, group in enumerate(groups):
        sums = subset_sums(group)
        check(len(sums) == 2**len(group), "distinct subset sums")
        unused = [x for later in groups[j+1:] for x in later]+list(other)
        for row in unused:
            check(any(plus(v, row) in sums for v in sums), "maximal family")
        tests.append(len(unused))
        choices = list(product((-1, 0, 1), repeat=len(group)))
        # Choose the first witness, even if a different expansion is shorter.
        d = [next(u for u in choices if combine(group, u) == row) for row in other]
        check([combine(group, u) for u in d] == list(other), "X_U = D_j X_j")
        maps.append(d)
    return maps, tests


def null_direction(columns):
    """A dependence if one exists, with a deterministic free column."""
    n = len(columns)
    if n == 0:
        return None
    matrix = [list(map(F, row)) for row in zip(*columns)]
    pivots = []
    for j in range(n):
        i = len(pivots)
        pick = next((k for k in range(i, len(matrix)) if matrix[k][j]), None)
        if pick is None:
            x = [F(0)]*n
            x[j] = F(1)
            for k, col in enumerate(pivots):
                x[col] = -matrix[k][j]
            check(not any(combine(columns, x)), "null vector")
            return tuple(x)
        matrix[i], matrix[pick] = matrix[pick], matrix[i]
        pivot = matrix[i][j]
        matrix[i] = [z/pivot for z in matrix[i]]
        for k, row in enumerate(matrix):
            if k != i and row[j]:
                matrix[k] = list(plus(row, matrix[i], -row[j]))
        pivots.append(j)
    return None


def rank(rows):
    independent = []
    for v in rows:
        if null_direction(independent+[v]) is None:
            independent.append(v)
    return len(independent)


def float_to_vertex(columns, weights, t, reserved):
    # Subtract the floor, also for negative weights. A zero remainder fixes
    # the whole row at zero, so its coordinates will never be active.
    base = [w//t for w in weights]
    quotas = [w-t*q for w, q in zip(weights, base)]
    y = [F(r, t) for r in quotas for _ in range(t)]
    target = combine(columns, y)
    counts, steps = [], []
    while True:
        check(combine(columns, y) == target, "all linear constraints unchanged")
        check(all(0 <= z <= int(quotas[a//t] != 0) for a, z in enumerate(y)),
              "translated floor-ceiling box")
        free = [a for a, z in enumerate(y) if 0 < z < 1]
        counts.append(len(free))
        active = {a//t for a in free}
        check(all(sum(a//t == i for a in free) >= 2 for i in active),
              "an active row cannot have just one fractional entry")
        direction = null_direction([columns[a] for a in free])
        if direction is None:
            break
        step = min(((1-y[a])/v if v > 0 else -y[a]/v)
                   for a, v in zip(free, direction) if v)
        check(step > 0, "forward step")
        for a, v in zip(free, direction):
            y[a] += step*v
        steps.append(str(step))
    check(len(counts) >= 2 and all(a > b for a, b in zip(counts, counts[1:])),
          "nontrivial floating elimination")
    check(0 < counts[-1] <= len(active)+reserved <= 2*reserved,
          "vertex rank and active-row bound")
    vertex = [tuple(y[i*t+j]+q for j in range(t)) for i, q in enumerate(base)]
    check(all(sum(row) == w for row, w in zip(vertex, weights)), "row sums at vertex")
    return vertex, counts, steps, len(active)


def round_row(row):
    """Return every path of a same-row sum-preserving martingale."""
    free = [j for j, z in enumerate(row) if z.denominator != 1]
    if not free:
        return [(F(1), tuple(int(z) for z in row))]
    check(len(free) >= 2, "pair to round")
    i, j = free[:2]
    x, y = row[i] % 1, row[j] % 1
    up, down = min(1-x, y), min(x, 1-y)
    paths = []
    for move, prob in [(up, down/(up+down)), (-down, up/(up+down))]:
        v = list(row)
        v[i] += move
        v[j] -= move
        check(sum(v) == sum(row), "row quota during rounding")
        paths.extend((prob*p, ints) for p, ints in round_row(tuple(v)))
    probs = [p for p, result in paths]
    outputs = [result for p, result in paths]
    check(sum(probs) == 1 and combine(outputs, probs) == row, "conditional row mean")
    variances = combine([squares(plus(x, row, -1)) for x in outputs], probs)
    check(variances == tuple((z % 1)*(1-z % 1) for z in row), "conditional row variance")
    return paths

def example(groups, other, protected_w, w):
    t = len(groups)
    sizes = list(map(len, groups))
    m = len(other)
    p = max(sizes)
    h = sum(sizes)
    check(len(w) == m and len(protected_w) == h and min(w) < 0, "input weights")
    d, maximality = trinary_maps(groups, other)

    # Each independent variable contributes to its own row sum and to
    # exactly one block of group constraints. Keep redundant equations.
    columns = []
    for i in range(m):
        for j in range(t):
            head = tuple(int(k == i) for k in range(m))
            tail = tuple(z if g == j else 0
                         for g in range(t) for z in d[g][i])
            columns.append(head+tail)
    vertex, counts, steps, active = float_to_vertex(columns, w, t, h)
    # The column vectors of X give dependencies among the linear constraints.
    # Delete the inactive row-sum equations, retaining every group equation.
    x_prot = [row for g in groups for row in g]
    x_rank = rank(x_prot+list(other))
    active_ids = [i for i, row in enumerate(vertex) if any(z % 1 for z in row)]
    check(len(active_ids) == active, "active row count")
    relations = list(zip(*[tuple(-z for z in other[i]) for i in active_ids],
                         *x_prot))
    check(rank(relations) == x_rank, "independent equation dependencies")
    free_cols = []
    for i in active_ids:
        for j, value in enumerate(vertex[i]):
            if value % 1:
                col = columns[i*t+j]
                restricted = tuple(col[k] for k in active_ids)+col[m:]
                check(all(sum(a*b for a, b in zip(v, restricted)) == 0 for v in relations),
                      "linear relation on fractional variables")
                free_cols.append(restricted)
    check(rank(free_cols) == counts[-1] <= active+h-x_rank,
          "rank with redundant equations removed")
    check(counts[-1] <= 2*(h-x_rank), "improved vertex bound")

    def image(i, row):
        return tuple(row[g]*z for g in range(t) for z in d[g][i])

    zero = (F(0),)*h
    ideal = tuple(z for g in range(t) for z in combine(d[g], [F(x, t) for x in w]))
    means = [image(i, row) for i, row in enumerate(vertex)]
    variances = [tuple((row[g] % 1)*(1-row[g] % 1)*z*z
                       for g in range(t) for z in d[g][i])
                 for i, row in enumerate(vertex)]
    future_mean, future_var = [zero]*(m+1), [zero]*(m+1)
    for i in reversed(range(m)):
        future_mean[i] = plus(future_mean[i+1], means[i])
        future_var[i] = plus(future_var[i+1], variances[i])
    check(future_mean[0] == ideal, "group means equal the initial real split")
    paths = [round_row(row) for row in vertex]
    target = combine(x_prot+list(other), tuple(protected_w)+tuple(w))
    best = None
    leaves, prefixes = 0, 0

    def enumerate_rows(i, value, history):
        nonlocal leaves, prefixes, best
        expected = plus(value, future_mean[i])
        if i == m:
            leaves += 1
            check(all(z.denominator == 1 for z in value), "integer group totals")
            corrected = plus(protected_w, tuple(int(z) for z in value))
            check(combine(x_prot, corrected) == target, "exact integer repair")
            cost = sum(squares(plus(value, ideal, -1)))
            if best is None or cost < best[0]:
                best = (cost, history, corrected)
            return value, zero
        prefixes += 1
        mean, var = zero, zero
        mass = F(0)
        for prob, row in paths[i]:
            check(sum(row) == w[i] and all(w[i]//t <= x <= -((-w[i])//t) for x in row),
                  "terminal row sum and floor-ceiling bounds")
            child, child_var = enumerate_rows(i+1, plus(value, image(i, row)), history+[row])
            mean = plus(mean, child, prob)
            centered = squares(plus(child, expected, -1))
            var = plus(var, plus(child_var, centered), prob)
            mass += prob
        check(mass == 1 and mean == expected, "all prefix means")
        check(var == future_var[i], "all prefix conditional variances")
        return mean, var

    mean, var = enumerate_rows(0, zero, [])
    check(mean == ideal, "unconditional group means")
    budget = F(p*counts[-1], 4)
    check(0 <= best[0] <= sum(var) <= budget, "total variance bound")
    check(leaves == prod(map(len, paths)), "joint paths")
    check(budget <= F(p*(h-x_rank), 2), "improved uniform bound")
    return {
        "groups": groups, "other_rows": other, "protected_weights": protected_w,
        "remaining_weights": w, "trinary_maps": d,
        "later_rows_tested_for_maximality": maximality,
        "initial_variables": m*t, "active_rows_at_vertex": active,
        "fractional_counts": counts, "positive_step_sizes": steps,
        "vertex": [encode(row) for row in vertex], "twice_reserved": 2*h,
        "rank_X": x_rank, "improved_fractional_bound": 2*(h-x_rank),
        "improved_variance_bound": str(F(p*(h-x_rank), 2)),
        "paths_by_row": list(map(len, paths)), "joint_paths": leaves,
        "prefix_moment_checks": prefixes, "ideal_group_totals": blocks(encode(mean), sizes),
        "coordinate_variances": blocks(encode(var), sizes),
        "group_variances": encode([sum(block) for block in blocks(var, sizes)]),
        "total_variance": str(sum(var)), "variance_bound": str(budget),
        "target_inner_products": target, "best_squared_deviation": str(best[0]),
        "best_integer_split": best[1], "best_correction": blocks(best[2], sizes),
    }


def build():
    x, y, z = (1, 0), (0, 1), (1, 1)
    first = example(
        [(x, y), (y, (-1, 0))],
        [z, (1, -1), (-1, -1), (-1, 1), z, (1, -1), z],
        [-1, 2, 0, -4],
        [-5, 3, 1, -1, 7, -3, -2],
    )
    second = example(
        [(x, y, (2, 2)), (x, y, (2, 1)), (x, z), (y, z)],
        [x, y, z, (-1, 0), (0, -1), (-1, -1), x, y, z, x],
        [0, -1, 5, 4, 0, -2, 3, 7, -1, 2],
        [-7, 3, -1, 6, -6, 1, 7, -3, 2, -8],
    )
    check(first["total_variance"] == first["variance_bound"], "sharp example")
    check(first["fractional_counts"][-1] == first["improved_fractional_bound"],
          "sharp improved vertex bound")
    check(max(second["paths_by_row"]) > 2, "multistage same-row rounding")
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "sharp": first, "different_group_sizes": second}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    raw = (json.dumps(build(), sort_keys=True, indent=2)+"\n").encode("utf-8")
    record = Path(__file__).with_suffix(".json")
    if args.check:
        check(record.read_bytes() == raw, "record mismatch")
    else:
        record.write_bytes(raw)
    print("PASS")


if __name__ == "__main__":
    main()
