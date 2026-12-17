"""Exact rational Schur losses and partial integral Gram representations."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def tp(a):
    return list(map(list, zip(*a, strict=True)))


def mul(a, b):
    cols = tp(b)
    return [[sum((x*y for x, y in zip(r, c, strict=True)), Q(0)) for c in cols] for r in a]


def add(a, b, k=1):
    return [[x+k*y for x, y in zip(r, s, strict=True)] for r, s in zip(a, b, strict=True)]


def diag(v):
    return [[Q(x if i == j else 0) for j in range(len(v))] for i, x in enumerate(v)]


def eye(n):
    return diag([1]*n)


def trace(a):
    return sum((r[i] for i, r in enumerate(a)), Q(0))


def gram(a):
    return mul(tp(a), a)


def congr(a, t):
    return mul(tp(t), mul(a, t))


def inv(a):
    n = len(a)
    rows = [list(map(Q, r))+e for r, e in zip(a, eye(n), strict=True)]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        d = rows[i][i]
        rows[i] = [x/d for x in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i], strict=True)]
    check([r[:n] for r in rows] == eye(n), "inverse")
    return [r[n:] for r in rows]


def positive(a, strict=False):
    check(a == tp(a), "symmetric")
    while a:
        p = a[0][0]
        check(p > 0 or (not strict and p == 0), "positivity")
        if not p:
            check(not any(a[0]), "zero pivot")
            a = tail(a, 1)
        else:
            a = add(tail(a, 1), gram([a[0][1:]]), -Q(1, p))


def tail(a, b):
    return [r[b:] for r in a[b:]]


def head(a, b):
    return [r[:b] for r in a[:b]]


def cross(a, b):
    return [r[b:] for r in a[:b]]


def schur(a, b):
    # Compute by independent scalar elimination.
    for _ in range(b):
        check(a[0][0] > 0, "Schur pivot")
        a = add(tail(a, 1), gram([a[0][1:]]), -Q(1, a[0][0]))
    return a


def reflection(v):
    return add(eye(len(v)), gram([v]), -Q(2, sum(x*x for x in v)))


def loss(n, b, power):
    u = reflection(list(range(1, n+1)))
    v = reflection([(-1)**i*(n+i+1) for i in range(n)])
    t = mul(u, v)
    check(gram(t) == eye(n), "orthogonal change")
    spectrum = [1-Q(1, 2**power)]+[Q(i, n+1) for i in range(n-2)]+[Q(1, 3)]
    f = congr(diag(spectrum), t)
    remainder = add(eye(n), f, -1)
    positive(f)
    positive(remainder, True)
    positive(add(f, gram(f), -1))
    r = [[Q((-1)**(i+j)*(i+2*j+3), j-i+1) if i <= j else Q(0)
          for j in range(n)] for i in range(n)]
    check(mul(f, r) != mul(r, f), "noncommuting factors")
    c = cross(f, b)
    a = head(f, b)
    h = head(remainder, b)
    positive(add(mul(a, h), mul(c, tp(c)), -1))
    extra = congr(inv(h), c)
    d = add(tail(f, b), extra)
    positive(d)
    positive(add(eye(n-b), d, -1), True)
    check(trace(extra) <= trace(a) and trace(d) <= trace(f), "loss trace")
    check(d == add(eye(n-b), schur(remainder, b), -1), "normalized Schur")
    s, reduced = schur(gram(r), b), schur(congr(remainder, r), b)
    delta = add(s, reduced, -1)
    check(s == gram(tail(r, b)), "upper triangular tail")
    check(d == congr(delta, inv(tail(r, b))), "pullback")
    check(trace(mul(inv(s), delta)) == trace(d), "trace pullback")
    return dict(n=n, b=b, gap_power=power, trace_F=str(trace(f)), trace_D=str(trace(d)),
                extra_trace=str(trace(extra)))


def excess(g, rows, b):
    x, y = [r[:b] for r in rows], [r[b:] for r in rows]
    check(gram(x) == head(g, b) and mul(tp(x), y) == cross(g, b), "partial Gram")
    z = add(y, mul(x, mul(inv(head(g, b)), cross(g, b))), -1)
    check(not any(any(r) for r in mul(tp(x), z)), "orthogonality")
    s = schur(g, b)
    positive(s, True)
    positive(add(s, gram(z), -1))
    return s, z, trace(mul(inv(s), gram(z)))


def partial(rows, b):
    n = len(rows[0])
    g = gram(rows)
    active = [r for r in rows if any(r[:b])]
    s, z, cost = excess(g, active, b)
    check(0 <= cost <= len(active)-b, "support count")
    for k in (1, 2, 3):
        t = eye(n)
        for i in range(n):
            for j in range(i+1, n):
                t[i][j] = Q((i+j+1)*(-1)**(i+k), k)
        for start, end in ((0, b), (b, n)):
            t[start], t[end-1] = t[end-1], t[start]
            t[start] = [x*Q(k+1, k) for x in t[start]]
        inv(t)
        moved = mul(rows, t)
        used = [r for r in moved if any(r[:b])]
        check(used == mul(active, t), "preserved support")
        ss, zz, new_cost = excess(congr(g, t), used, b)
        u = tail(t, b)
        check(ss == congr(s, u) and zz == mul(z, u) and cost == new_cost, "basis invariance")
    return dict(b=b, rows=rows, support=len(active), trace=str(cost), slack=str(len(active)-b-cost))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__)
    tests = [loss(n, b, k) for n in range(2, 7) for b in range(1, n) for k in (3, 70)]
    samples = [
        partial([[1, 0], [1, 1]], 1),
        partial([[2, 7], [0, 3]], 1),
        partial([[1, 2], [-2, 3], [0, 5]], 1),
        partial([[2, 0, 1, 4], [0, 1, 1, -2], [-1, 1, 2, 0], [0, 0, 3, 1], [0, 0, 1, -4]], 2),
        partial([[1, 0, 2, 4], [0, 1, 1, 0], [1, 1, 0, 1], [-1, 1, 2, 0]], 2),
        partial([[1, 0, 1, 3, 5], [0, 1, -4, 1, -2], [0, 0, 2, 1, 1],
                 [1, -3, 2, -4, 3], [2, 1, 0, 1, -1], [0, 0, 0, 3, 1]], 3),
    ]
    report = dict(status="PASS", script_sha256=sha256(path.read_bytes()).hexdigest(),
                  scope="有限有理 Schur 损失、分块换基和整数部分表示的支撑计数。未证明渐近界。",
                  loss=tests, basis_changes=3*len(samples), partial=samples)
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    target = path.with_suffix(".json")
    if args.check:
        check(target.read_bytes() == raw, "report bytes or script hash")
    else:
        target.write_bytes(raw)
    print(report["status"], report["script_sha256"], len(tests), len(samples))


if __name__ == "__main__":
    main()
