"""Exact finite checks for the row-retention, mixing and projection notes."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random


def check(ok):
    if not ok:
        raise ArithmeticError("identity failed")


def tr(a):
    return list(map(list, zip(*a)))


def mv(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def mul(a, b):
    check(len(a[0]) == len(b))
    return tr([mv(a, v) for v in tr(b)])


def gram(a):
    return mul(tr(a), a)


def det(a):
    a = [list(map(F, r)) for r in a]
    value = F(1)
    for j in range(len(a)):
        k = next((k for k in range(j, len(a)) if a[k][j]), None)
        if k is None:
            return F(0)
        if j != k:
            a[j], a[k] = a[k], a[j]
            value = -value
        value *= a[j][j]
        for i in range(j+1, len(a)):
            t = a[i][j]/a[j][j]
            a[i] = [x-y*t for x, y in zip(a[i], a[j])]
    return value


def retained():
    m, b = 6, 4
    rng = Random(312)
    a = [[rng.randint(-6, 6) for _ in range(m)] for _ in range(4)]
    changed = a[:]
    h = [[1, 1, 1], [1, -1, 1], [1, 1, -1], [1, -1, -1]]
    for _ in range(8):
        z = [[rng.randint(-2, 2) for _ in range(m)] for _ in range(3)]
        block = mul(h, z)
        # Apply the two parallel layers of normalized sum/difference operations.
        # Keep the factors of sqrt(2) until the end.
        x, y, u, v = block
        aa, bb, cc, dd = [[p+sign*q for p, q in zip(left, right)]
                          for left, right in ((x, y), (u, v)) for sign in (1, -1)]
        outputs = [[F(p+sign*q, 2) for p, q in zip(left, right)]
                   for left, right, sign in ((aa, cc, 1), (bb, dd, 1),
                                             (aa, cc, -1), (bb, dd, -1))]
        rows = [[2*q for q in line] for line in z]
        check(outputs == rows+[[0]*m] and gram(rows) == gram(block))
        a += block
        changed += rows
    check(len(a) == 36 and det(gram(a)) > 0 and gram(a) == gram(changed))
    def split(z):
        k = (z+b//2)//b
        return [z-b*k, k]
    y = [sum((split(v) for v in row), []) for row in changed]
    for i in range(m):
        y.append([0]*(2*i)+[b, -1]+[0]*(2*(m-i-1)))
    t = [[int(i//2 == j)*b**(i % 2) for j in range(m)] for i in range(2*m)]
    f = gram(y)
    restored = mul(y, t)
    check(restored == changed+[[0]*m for _ in range(m)] and restored[:4] == a[:4])
    check(gram(a) == gram(restored) == mul(mul(tr(t), f), t))
    height = max(max(row) for row in f)
    check(height <= (2*m)**2 and det(f) > 0 and len(y) <= len(a))
    return dict(A=a, Y=y, T=t, rows=[len(a), len(changed), len(y)],
                protected=4, G=gram(a), new_height=height, new_order=len(f),
                distinct_up_to_sign=len({min(tuple(v), tuple(-x for x in v)) for v in a}))


def ellipsoid():
    # WW^t is rational although W need not be rational.
    t = [[F(1, 2), 0], [0, 2], [1, 1]]
    h, l, q, u = 3, 2, 2, 4
    z = gram(t)
    g = [[x+q*q*(i == j) for j, x in enumerate(row)] for i, row in enumerate(z)]
    inv = [[g[1][1]/det(g), -g[0][1]/det(g)], [-g[1][0]/det(g), g[0][0]/det(g)]]
    w = mul(mul(t, inv), tr(t))
    lam = F(l, u)
    p = [[x+lam*(i == j) for j, x in enumerate(row)] for i, row in enumerate(w)]
    check(det(p) >= lam*det(z)/det(g) > 0)
    columns = [v for v in product(range(-2, 3), repeat=l) if sum(x*x for x in v) <= u]
    count = integer = 0
    worst = F(0)
    for cols in product(columns, repeat=h):
        y = tr(cols)
        out = sum(mul(y, t), [])
        if max(map(abs, out)) > q:
            continue
        count += 1
        integer += int(all(F(x).denominator == 1 for x in out))
        shape = sum(x*v for row in y for x, v in zip(row, mv(p, row)))
        check(shape <= 2*l*h)
        worst = max(worst, shape)
    return dict(candidates=len(columns)**h, cube=count, integral=integer,
                max_quadratic=str(worst), budget=2*l*h, determinant=str(det(p)),
                lower_bound=str(lam*det(z)/det(g)))


def labels():
    cases = 0
    for m in range(1, 6):
        weights = [2**(m-1-i) for i in range(m)]
        def potential(ns):
            return sum(max(n-1, 0)*v for n, v in zip(ns, weights))
        for ns in product(range(8), repeat=m):
            after = [(n+1)//2+(ns[j-1]//2 if j else 0) for j, n in enumerate(ns)]
            check(4*potential(after) <= 3*potential(ns))
            cases += 1
    return cases


def triples():
    # Only the identity from Section 4, without its large-dimension sampling assumptions.
    r = [[1, 1, 1], [1, 1, -1], [1, -1, 1], [1, -1, -1]]
    a = [r[i]+[s*x for x in r[j]]+[t*x for x in r[(i+j) % 4]]
         for i, j in product(range(4), repeat=2) for s, t in product((-1, 1), repeat=2)]
    y = [[0]*(3*i)+[4*x for x in row]+[0]*(6-3*i) for i in range(3) for row in r]
    check(gram(a) == gram(y) and det(gram(a)) > 0)
    check(len(set(map(tuple, a))) == len(a) == 64 and all(v[0] == 1 for v in a))
    return [len(a), len(y)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    path = Path(__file__)
    data = dict(status="PASS", script_sha256=sha256(path.read_bytes()).hexdigest(),
                retained=retained(), ellipsoid=ellipsoid(), labels=labels(), triples=triples())
    raw = (json.dumps(data, sort_keys=True, indent=2)+"\n").encode()
    record = path.with_suffix(".json")
    if args.check:
        check(raw == record.read_bytes())
    else:
        record.write_bytes(raw)
    print("PASS")
