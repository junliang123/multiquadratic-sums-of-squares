"""Finite exact checks for gram-sparse-obstruction.md. Python 3.10+.

Coloring is exhaustive only in the listed tiny instances. The larger trees
use prescribed colors and signs. No probabilistic limit is inferred.
"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def transpose(table):
    return tuple(zip(*table))


def key(tables, c):
    return tuple(transpose(table) if (c >> j) & 1 else table
                 for j, table in enumerate(tables))


def admissible(colors, a, b):
    if a == b or a not in colors or b not in colors:
        return True
    return any(set(x).intersection(y) for x, y in zip(colors[a], colors[b]))


def coloring(sizes, supports, k, h, tau):
    """Sum over all R=2 colors, even the private ones, and all row types."""
    m, b, N = sum(sizes), max(sizes), len(supports)
    t, M = 1 << h, 1 << (k*k*h)
    high = {i for i in range(len(sizes)) if sum(i in S for S in supports) > tau*N}
    low = [i for i in range(len(sizes)) if i not in high]
    next_id = len(sizes)
    slots = []
    for S in supports:
        S = tuple(i for i in S if i not in high)
        check(len(S) <= k and len(set(S)) == len(S), "distinct low blocks")
        slots.append(S+tuple(range(next_id, next_id+k-len(S))))
        next_id += k-len(S)
    ids = low+list(range(len(sizes), next_id))
    words = tuple(product(tuple(product(range(2), repeat=k)), repeat=h))
    type_lists = list(product(range(t), repeat=N))
    total = sum_D = sum_U = sum_sq = sum_Z = pair_checks = 0
    row1_cells = Counter()
    for assignment in product(words, repeat=len(ids)):
        colors = dict(zip(ids, assignment))
        D = sum(a*b_ for i, a in enumerate(sizes) for j, b_ in enumerate(sizes)
                if admissible(colors, i, j))
        sum_D += D*len(type_lists)
        keys = []
        for row in slots:
            raw = tuple(tuple(colors[i][j] for i in row) for j in range(h))
            keys.append([key(raw, c) for c in range(t)])
        for types in type_lists:
            buckets = {}
            row1_cells[keys[0][types[0]], types[0]] += 1
            for i, c in enumerate(types):
                buckets.setdefault(keys[i][c], [0]*t)[c] += 1
            U = sum(max(counts) for counts in buckets.values())
            sum_U += U
            sum_sq += sum(n*n for counts in buckets.values() for n in counts)
            if h == 1:
                sum_Z += sum((x-y)**2 for x, y in buckets.values())
                check(2*U == N+sum(abs(x-y) for x, y in buckets.values()),
                      "two-color pairing identity")
            for i, j in combinations(range(N), 2):
                if types[i] == types[j] or keys[i][types[i]] != keys[j][types[j]]:
                    continue
                check(all(admissible(colors, a, b_) for a in supports[i] for b_ in supports[j]),
                      "transposed tables imply a common color")
                pair_checks += 1
            total += 1
    check(len(row1_cells) == M*t and set(row1_cells.values()) == {total//(M*t)},
          "joint uniformity for the first row")
    variance = F(sum_sq, total)-F(N*N, M*t)
    var_bound = N+k*tau*N*N/t
    avg_D, avg_U = F(sum_D, total), F(sum_U, total)
    D0 = 2*m*b*k/tau+m*b+F(m*m*h*k*k, 2)
    check(0 <= variance <= var_bound and avg_D <= D0, "support and variance")
    check(0 <= avg_U-F(N, t) and (avg_U-F(N, t))**2 <= M*variance, "group count")
    if h == 1:
        check(F(sum_Z, total) <= N+k*tau*N*N, "original discrepancy estimate")
    check(pair_checks > 0, "nonvacuous check")
    return {"sizes": sizes, "row_supports": supports, "k": k, "h": h, "tau": str(tau),
            "high_blocks": sorted(high), "private_slots": len(ids)-len(low),
            "assignments_with_types": total, "in_bucket_distinct_type_pairs": pair_checks,
            "mean_D": str(avg_D), "mean_U": str(avg_U), "variance": str(variance),
            "variance_bound": str(var_bound), "two_type_discrepancy": str(F(sum_Z, total)) if h == 1 else None}


def add(x, y, e=1):
    return tuple(a+e*b for a, b in zip(x, y))


def cross(x, y):
    return tuple(a*d+b*c for a, b in zip(x, y) for c, d in zip(x, y))


def outer(x):
    return tuple(a*b for a in x for b in x)


def gram(rows, width):
    return tuple(sum(x[i]*x[j] for x in rows) for i in range(width) for j in range(width))


def collision(matrices):
    """Exhaust the subset sums, returning disjoint sides of a collision."""
    if not matrices:
        return []
    zero = (0,)*len(matrices[0])
    seen = {zero: 0}
    for i, matrix in enumerate(matrices):
        for partial, mask in list(seen.items()):
            v, new = add(partial, matrix), mask | (1 << i)
            if v in seen:
                return [((new >> j) & 1)-((seen[v] >> j) & 1) for j in range(len(matrices))]
            seen[v] = new
    check(len(seen) == 2**len(matrices), "dissociated remainder")
    return []


def tree(h, extra):
    """Each original row uses two private-to-type blocks of two coordinates."""
    t, m = 1 << h, 4 << h
    tables = tuple(((j & 1, 1), (0, (j+1) & 1)) for j in range(h))
    colors, base = {}, []
    for c in range(t):
        raw = key(tables, c)
        check(key(raw, c) == tables, "common bucket")
        for a in range(2):
            colors[2*c+a] = tuple(table[a] for table in raw)
        row = [0]*m
        row[4*c:4*c+4] = (c+1, -2, 1, 2-c)
        base.append(tuple(row))
    allowed = {i*m+j for i in range(m) for j in range(m) if admissible(colors, i//2, j//2)}
    K = max(sum(map(abs, row)) for row in base)*(7 if extra else 1)
    active = {}
    for g, c in product(range(t), repeat=2):
        sign = (-1)**((g & c).bit_count())
        active[g, c] = tuple(sign*v for v in base[c])
    if extra:
        for c in (0, 1, 3):
            active[t, c] = tuple(7*v for v in base[c])
    original = len(active)
    target = gram(list(active.values()), m)
    retained, layers = [], []
    for depth in range(h):
        pending = {}
        for (group, c), row in active.items():
            pending.setdefault((group, c//2), []).append(row)
        active = {slot: rows[0] for slot, rows in pending.items() if len(rows) == 1}
        pairs = [(slot, x, y, cross(x, y)) for slot, rows in pending.items()
                 if len(rows) == 2 for x, y in [rows]]
        start = len(pairs)
        for _, x, y, C in pairs:
            check(all(i in allowed for i, a in enumerate(C) if a), "same cross support after merging")
            check(sum(map(abs, C)) <= 2*(t*K)**2, "entry mass")
        relations = 0
        while pairs:
            if not extra:
                eps = [1]*len(pairs)  # Walsh signs give one simultaneous relation.
            else:
                eps = collision([pair[3] for pair in pairs])
            if not eps:
                break
            check(any(eps) and set(eps) <= {-1, 0, 1}, "signed relation")
            check(all(sum(e*pair[3][i] for e, pair in zip(eps, pairs)) == 0
                      for i in range(m*m)), "zero total cross contribution")
            relations += 1
            for e, (slot, x, y, _) in zip(eps, pairs):
                if e:
                    active[slot] = add(x, y, e)
            pairs = [pair for pair, e in zip(pairs, eps) if not e]
        for slot, x, y, _ in pairs:
            retained.append(x)
            active[slot] = y
        check(len(active) == len(pending), "one row per nonempty node")
        check(all(sum(map(abs, row)) <= (1 << (depth+1))*K for row in active.values()),
              "row height")
        check(gram(retained+list(active.values()), m) == target, "Gram after every layer")
        layers.append({"pairs": start, "relations": relations, "set_aside": len(pairs),
                       "max_occupied_blocks": max(sum(any(row[i:i+2]) for i in range(0, m, 2))
                                                  for row in active.values())})
    check(bool(retained) == extra and len(active) == t+int(extra), "roots and leftovers")
    check(len(active)+len(retained) < original, "strict shortening")
    return {"h": h, "input_rows": original, "final_rows": len(active)+len(retained),
            "allowed_positions": len(allowed), "layers": layers}


def four_squares(n):
    from math import isqrt
    choices = {(a*a+b*b): (a, b) for a in range(isqrt(n)+1) for b in range(isqrt(n)+1)}
    return next(pair+choices[n-x] for x, pair in choices.items() if n-x in choices)


def multiplicities():
    rows = [(3, 0), (4, 0), (5, 0), (1, 2), (2, -1), (2, 1), (1, -2)]
    counts = [13, 27, 35, 46, 24, 61, 13]
    size, K = sum(counts), max(sum(map(abs, row)) for row in rows)
    target = gram([row for row, c in zip(rows, counts) for _ in range(c)], 2)
    trace = target[0]+target[-1]
    history = [size]
    while True:
        eps = collision([outer(row) for row in rows])
        if not eps:
            break
        check(1 in eps and -1 in eps, "two sides for nonzero positive outer products")
        step = min(c for c, e in zip(counts, eps) if e == 1)
        counts = [c-step*e for c, e in zip(counts, eps)]
        check(min(counts) == 0 and max(counts) <= trace <= size*K*K, "trace controls each count")
        rows = [row for row, c in zip(rows, counts) if c]
        counts = [c for c in counts if c]
        history.append(sum(counts))
        check(gram([row for row, c in zip(rows, counts) for _ in range(c)], 2) == target,
              "nonnegative integral weights preserve Gram")
    reduced = [tuple(a*u for u in row) for row, c in zip(rows, counts) for a in four_squares(c) if a]
    check(gram(reduced, 2) == target and max(history) > size, "reduced matrix and growth example")
    check(all(sum(map(abs, row))**2 <= size*K**4 for row in reduced), "height after four squares")
    return {"total_multiplicities": history, "surviving_directions": len(rows),
            "rows_after_squares": len(reduced), "gram": target}


def bounds():
    single = multi = 0
    for k, R, b in product((1, 2, 3, 5), (1, 2, 5), (1, 4)):
        M = R**(k*k)
        for s in (R**(k*k+1), (R+1)**(k*k+1)-1):
            m, tau = b*s, F(1, 128*k*M)
            D0 = 2*m*b*k/tau+m*b+F(m*m*k*k, R)
            check(M*R <= s < (2*R)**(k*k+1), "floor edge")
            check(D0*R <= 258*k*k*m*m, "one-round support")
            for N in (1, M, 64*M, m*m, m**3):
                check(M*(N+k*tau*N*N/2) <= (F(N, 8)+4*M)**2, "one-round square-root bound")
                single += 1
    for k, h, b in product((1, 2, 3, 5), range(1, 5), (1, 4)):
        t, s = 2**h, 2**(k*k*(h+1)**2)
        m, M = b*s, t**(k*k*h)
        tau = F(1, k*M*t)
        D0 = 2*m*b*k/tau+m*b+F(m*m*h*k*k, t)
        check(M*t*t <= s and D0*t <= (h+3)*k*k*m*m, "tree support")
        for N in (1, M, M*t*t, m*m, m**3):
            check(M*(N+k*tau*N*N/t) <= (F(3*N, 2*t)+F(M*t, 2))**2, "tree imbalance")
            multi += 1
    return {"one_round_cases": single, "tree_cases": multi}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Three exact finite probability spaces, two explicit integer trees, "
                     "one multiplicity reduction and parameter samples. No general length search.",
            "colorings": [
                coloring((2, 1, 2), ((0,), (0,), (1,), (2,)), 1, 2, F(1)),
                coloring((2, 1, 1, 2), ((0, 1), (0, 2), (0, 3), (1, 2)), 2, 1, F(1, 2)),
                coloring((1, 2), ((0, 1), (1, 0), (0, 1)), 2, 2, F(1))],
            "trees": [tree(2, True), tree(3, False)],
            "weighted_reduction": multiplicities(), "bounds": bounds()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode())
    print(data["status"], data["script_sha256"])
