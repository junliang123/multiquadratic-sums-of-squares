"""Exact examples for gram-entropy-obstruction.md. Python 3.10+, stdlib."""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def add(x, y, sign=1):
    return tuple(a+sign*b for a, b in zip(x, y))


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    check(len(a[0]) == len(b), "inner dimension")
    cols = transpose(b)
    return [tuple(sum(x*y for x, y in zip(row, col)) for col in cols) for row in a]


def gram(a):
    return multiply(transpose(a), a)


def inverse(a):
    n = len(a)
    m = [list(map(F, row))+[F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if m[i][j]), None)
        check(pivot is not None, "nonsingular matrix")
        m[pivot], m[j] = m[j], m[pivot]
        m[j] = [x/m[j][j] for x in m[j]]
        for i in range(n):
            if i != j and m[i][j]:
                u = m[i][j]
                m[i] = [x-u*y for x, y in zip(m[i], m[j])]
    return [row[n:] for row in m]


def subsets(vectors):
    sums = {(0,)*len(vectors[0])}
    for v in vectors:
        sums |= {add(x, v) for x in sums}
    return len(sums)


def unit(i, width):
    return tuple(int(i == j) for j in range(width))


def make_labels():
    # A small explicit template, not the asymptotic formula for s.
    z = [(1,)*4]+[tuple(1-2*a for a in unit(i, 4)) for i in range(4)]
    check(subsets(z) == 32, "template subset sums")
    inverse([(1,)+row for row in z])
    labels = [(0,)*(4*j)+v+(0,)*(12-4*j) for j in range(4) for v in z]
    return labels


def energy(labels):
    # P0 from the centered columns. Direct rational computation with no QR.
    n, p = len(labels[0]), len(labels)
    mean = [F(sum(col), p) for col in transpose(labels)]
    centered = [add(v, mean, -1) for v in labels]
    P = multiply(multiply(centered, inverse(gram(centered))), transpose(centered))
    check(multiply(P, P) == P and sum(P[i][i] for i in range(p)) == n,
          "projection rank")
    norm = [F(1, p)+P[j][j]/n for j in range(p)]
    totals = []
    # Uniform cyclic shifts also make the second label uniform at every
    # fixed first label. All pairs of anchors use the same shift.
    for shift in range(p):
        value = F(0)
        for j in range(p):
            h = (j+shift) % p
            value += 2*norm[j]*norm[h]+2*(P[j][h]/n)**2
        totals.append(value*(n//2))
    expected = sum(totals)/p
    budget = F(2*n*(2*n+1), n*p)
    check(expected == F(4*n+1, p) < budget, "normalized cost")
    shift = totals.index(min(totals))
    return shift, dict(average=str(expected), budget=str(budget),
                       minimum=str(totals[shift]), shifts=p, best_shift=shift)


def check_matching(labels, edges, pairs):
    # For every anchor row in the upper-right block of a relation, the
    # partner labels are distinct, so the verified template suffices.
    touched, projected = set(), set()
    for i, j in pairs:
        check(i != j and i not in touched and j not in touched, "disjoint pairs")
        touched.update([i, j])
        for source, partner in [(i, j), (j, i)]:
            key = edges[source][0], edges[partner][1]
            check(key not in projected and 0 <= key[1] < len(labels),
                  "distinct directed anchor-label positions")
            projected.add(key)
    return len(pairs)


def cross(x, y):
    return tuple(x[i]*y[j]+y[i]*x[j] for i in range(len(x)) for j in range(i, len(x)))


def outer(x):
    return tuple(x[i]*x[j] for i in range(len(x)) for j in range(i, len(x)))


def switched(a, u):
    pairs = []
    for i, j in product(range(2), repeat=2):
        pairs.append(((a[i], u[j]), (a[2+j], u[2+i]), (-1)**(i+j)))
        pairs.append(((a[i], u[2+j]), (a[2+j], u[i]), -(-1)**(i+j)))
    check({z for x, y, _ in pairs for z in (x, y)} == set(product(a, u)),
          "rectangle covered once")
    return pairs


def small_rectangle(labels):
    a = list(range(4))
    row = {(i, j): unit(i, 4)+labels[j][:4] for i, j in product(a, repeat=2)}
    plain = [cross(row[i, j], row[i+1, j]) for i in (0, 2) for j in a]
    changed = switched(a, a)
    new_cross = [cross(row[x], row[y]) for x, y, _ in changed]
    signed = [tuple(c*v for v in w) for w, (_, _, c) in zip(new_cross, changed)]
    check(all(sum(col) == 0 for col in transpose(signed)), "nontrivial relation")
    merged = [add(row[x], row[y], c) for x, y, c in changed]
    check(gram(merged) == gram(list(row.values())), "signed re-pairing")
    counts = [subsets([outer(x) for x in row.values()]), subsets(plain), subsets(new_cross)]
    check(counts[:2] == [65536, 256] and counts[2] < 256, "subset counts")
    return dict(outer_sums=counts[0], fixed_pair_sums=counts[1],
                switched_pair_sums=counts[2], initial_rows=len(row), merged_rows=len(merged))


def sylvester(r):
    a = [(1,)]
    while len(a) < r:
        a = [row+row for row in a]+[row+tuple(-x for x in row) for row in a]
    check(len(a) == r and gram(a) == [tuple(r*x for x in unit(i, r)) for i in range(r)],
          "Sylvester identity")
    return a


def compress(a, js, labels):
    n, r = len(labels[0]), len(a)
    check(len(js) == r and len(set(a)) == len(set(js)) == r, "square rectangle")
    left = [unit(i, n) for i in a]
    right = [labels[j] for j in js]
    head, *tail = sylvester(r)
    out = [multiply([head], left)[0]+multiply([head], right)[0]]
    out.extend(x+(0,)*n for x in multiply(tail, left))
    out.extend((0,)*n+x for x in multiply(tail, right))
    check(len(out) == 2*r-1, "short rectangle size")
    return out


def complete(labels):
    n, p = len(labels[0]), len(labels)
    edges = list(product(range(n), range(p)))
    row = {(a, j): unit(a, n)+labels[j] for a, j in edges}
    before = gram(list(row.values()))
    inverse(before)
    shift, stats = energy(labels)
    pairs = [(i*p+j, (i+1)*p+(j+shift) % p) for i in range(0, n, 2) for j in range(p)]
    check_matching(labels, edges, pairs)
    merged = []
    for i, j in product(range(0, n, 4), range(0, p, 4)):
        for x, y, sign in switched(range(i, i+4), range(j, j+4)):
            merged.append(add(row[x], row[y], sign))
    check(gram(merged) == before and len(merged)*2 == len(row), "all switched groups")
    shortened = compress(range(n), range(n), labels)
    for i in range(0, n, 4):
        shortened += compress(range(i, i+4), range(n, p), labels)
    check(gram(shortened) == before, "Sylvester recovery")
    return dict(columns=2*n, rank=2*n, anchors=n, labels=p, original_rows=len(row),
                prescribed_pairs=len(pairs), normalized_cost=stats, switched_rows=len(merged),
                sylvester_rows=len(shortened),
                max_column_square=max(before[i][i] for i in range(2*n)))

def several(labels):
    n, p = len(labels[0]), len(labels)
    w = p//3
    count = n*w
    anchors = [i//w for i in range(count)]
    pairs = []
    for step in [5, 17]:
        order = [(step*i+3) % count for i in range(count)]
        check(len(set(order)) == count, "permutation")
        pairs.append(list(zip(order[::2], order[1::2])))
    pairs[1].pop()
    perms = [list(range(count))]
    for matching in pairs:
        perm = list(range(count))
        for i, j in matching:
            perm[i], perm[j] = j, i
        perms.append(perm)
    conflict = [{j for j in range(count) if j != i and
                 any(anchors[f[i]] == anchors[f[j]] for f in perms)} for i in range(count)]
    degree = max(map(len, conflict))
    check(degree <= 3*(w-1) < p, "degree bound")
    # Four small affine bases instead of a single large one, since w<n+1.
    colors = {a*w+j: 5*a+j for a in range(4) for j in range(5)}
    for i in range(count):
        if i not in colors:
            blocked = {colors[j] for j in conflict[i] if j in colors}
            colors[i] = next(c for c in range(p) if c not in blocked)
    edges = list(zip(anchors, [colors[i] for i in range(count)]))
    check(len(set(edges)) == count, "no repeated inputs")
    pair_counts = [check_matching(labels, edges, matching) for matching in pairs]
    initial = gram([unit(i, n)+labels[j] for i, j in edges])
    inverse(initial)
    unused = set(edges)
    after, rectangles = [], Counter()
    for r in (4, 2):
        for a in combinations(range(n), r):
            while True:
                js = [j for j in range(p) if all((i, j) in unused for i in a)][:r]
                if len(js) < r:
                    break
                unused.difference_update(product(a, js))
                after.extend(compress(a, js, labels))
                rectangles[r] += 1
    after.extend(unit(i, n)+labels[j] for i, j in sorted(unused))
    check(gram(after) == initial and len(after) < count, "edge-disjoint rectangles")
    return dict(pairs_per_matching=pair_counts, max_conflict_degree=degree, rank=2*n,
                original_rows=count, final_rows=len(after), single_edges=len(unused),
                rectangles_by_side={str(r): rectangles[r] for r in [2, 4]})


def build():
    labels = make_labels()
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "template": dict(dimension=4, words=5, affine_dimension=4, subset_sums=32),
        "small_rectangle": small_rectangle(labels),
        "complete": complete(labels),
        "two_prescribed_matchings": several(labels),
    }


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
