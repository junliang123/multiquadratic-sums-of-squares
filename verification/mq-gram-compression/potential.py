"""Exact finite tests of the rounding ledger and upper barrier, Python >=3.10.
No asymptotic inference or shortest-vector computation is made here.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def dot(a, b):
    return sum((x*y for x, y in zip(a, b, strict=True)), Q(0))


def tr(a):
    return sum((row[j] for j, row in enumerate(a)), Q(0))


def tp(a):
    return list(map(list, zip(*a, strict=True)))


def mul(a, b):
    return [[dot(row, col) for col in tp(b)] for row in a]


def add(a, b, scale=1):
    return [[x+scale*y for x, y in zip(r, s, strict=True)] for r, s in zip(a, b, strict=True)]


def diag(entries):
    return [[Q(v if i == j else 0) for j in range(len(entries))] for i, v in enumerate(entries)]


def invpd(a):
    # Symmetry and positivity are checked before the inverse is used.
    check(tp(a) == a, "symmetric")
    n = len(a)
    m = [r+s for r, s in zip(a, diag([1]*n))]
    for j in range(n):
        p = m[j][j]
        check(p > 0, "positive pivot")
        m[j] = [Q(x)/p for x in m[j]]
        for i in range(n):
            if i != j:
                m[i] = [x-m[i][j]*y for x, y in zip(m[i], m[j])]
    return [r[n:] for r in m]


def score(v, w):
    return tr(mul(w, mul(tp(v), v)))


def step(base, x, g, u, heights, w, details=False):
    # x includes the final four padding entries. The power prefix is maximal.
    r = len(x)-4
    d = dot(x, x)
    p = x[r-1]
    check(x[:r] == [base**i for i in range(r)] and
          d < sum(base**(2*i) for i in range(r+1)), "power prefix")
    n, a = len(g), len(x)
    v = [[Q(0)]*n for _ in x]
    path_bound = Q(0)
    changes = 0

    def rounded(target, c):
        nonlocal v, path_bound, changes
        eps = []
        y = []
        for j, val in enumerate(target):
            theta = val+sum(eps[l]*u[l][j] for l in range(j))
            lo = theta.numerator//theta.denominator
            choices = [lo] if lo == theta else [lo, lo+1]

            def trial(z):
                delta = (z-theta)/heights[j]
                temp = [row[:] for row in v]
                for i in range(a):
                    temp[i][j] += delta*c[i]
                return score(temp, w), z, temp

            old = score(v, w)
            value, chosen, v = min(map(trial, choices))
            if abs(chosen-theta) > Q(1, 2):
                changes += 1
            charge = dot(c, c)*w[j][j]/(4*heights[j]**2)
            check(value <= old+charge, "conditional score")
            path_bound += charge
            y.append(chosen)
            eps.append(chosen-theta)
        return y

    Y = []
    for i in range(a):
        c = [Q(j == i) for j in range(a)]
        c[r-1] -= Q(x[i], p)
        Y.append(rounded([x[i]*z/d for z in g], c))
    need = [z-dot(x, col) for z, col in zip(g, tp(Y))]
    for j in range(r-1, 0, -1):
        c = [Q(int(i == j)-base*int(i == j-1)) for i in range(a)]
        q = rounded([z/x[j] for z in need], c)
        need = [z-x[j]*b for z, b in zip(need, q)]
        Y[j] = [y+b for y, b in zip(Y[j], q)]
    Y[0] = [y+z for y, z in zip(Y[0], need)]
    check(all(z.denominator == 1 for row in Y for z in row), "integral")
    check([dot(x, col) for col in tp(Y)] == g, "cross terms")
    Z = [[y-vv*t/d for y, t in zip(row, g)] for row, vv in zip(Y, x)]
    check(mul(mul(v, diag(heights)), u) == Z, "reconstructed error")
    gram_cost = add(mul(tp(Y), Y), [[x*y/d for y in g] for x in g], -1)
    check(gram_cost == mul(tp(Z), Z), "excess")
    cost = a-2+d/(p*p)+(r-1)*(1+base**2)
    check(cost <= 4*a*base**2, "coefficient bound")
    check(path_bound == cost*sum(Q(w[j][j], 4*heights[j]**2) for j in range(n)), "ledger")
    check(score(v, w) <= path_bound, "total cost")
    if details:
        return changes, Y, v, path_bound
    return changes


def ledger():
    u = [[1, Q(7, 4), Q(-8, 3)], [0, 1, Q(1, 7)], [0, 0, 1]]
    w = [[5, 3, -1], [3, 6, 1], [-1, 1, 4]]
    invpd(w)
    # r=1, ordinary carries, exact square, near a change of base, and long chains.
    rows = [(2, [1, 1, 1, 1, 0]), (2, [1, 2, 3, 2, 1, 1]),
            (2, [1, 2, 4, 2, 1, 0, 0]), (3, [1, 3, 9, 5, 2, 3, 0]),
            (2, [1, 2, 4, 8, 16, 24, 4, 2, 1])]
    run = 0
    changes = 0
    for base, x in rows:
        for sign, k in product((-1, 1), range(1, 6)):
            g = [sign*17*k+2, -k**3+10, sign*10009+3*k]
            changes += step(base, x, g, u, [41, 77, 113], w)
            run += 1
    check(changes > 0, "exercise weighted rounding away from the closest integer")
    return {"cases": run, "non_nearest_choices": changes, "prefix_lengths": [len(x)-4 for _,x in rows]}


def barrier():
    # Start with PSD F. Rescale each candidate update to exhaust the score exactly.
    m = 4
    b = Q(1, 4)
    delta = b/m
    f = diag([0]*m)
    log = []
    for rows in ([[1, 1, 0, 0], [0, 1, 1, 2]], [[2, 0, 1, 3]],
                 [[1, -1, 1, -1], [1, 2, 0, -1]], [[0, 0, 0, 0]]):
        old = tr(invpd(add(diag([b]*m), f, -1)))
        c = add(diag([b+delta]*m), f, -1)
        u = invpd(c)
        diff = old-tr(u)
        square = mul(u, u)
        check(diff >= delta*tr(square) > 0, "barrier gap")
        w = add(u, square, 1/diff)
        check(tr(w) <= 8*m, "weight")
        raw = mul(tp(rows), rows)
        scale = tr(mul(w, raw))
        h = [[v/scale for v in row] for row in raw] if scale else raw
        check(tr(mul(w, h)) == int(bool(scale)), "score boundary")
        q = tr(mul(u, h))
        bound = tr(u)+tr(mul(square, h))/(1-q)
        check(q < 1 and tr(invpd(add(c, h, -1))) <= bound <= old, "resolvent")
        log.append({"rows": len(rows), "commutes": mul(c, h) == mul(h, c),
                    "tight": tr(invpd(add(c, h, -1))) == old})
        f = add(f, h)
        b += delta
    check(b == Q(1, 2) and any(not a['commutes'] for a in log), "noncommuting case")
    return log


def square_padding(d, base):
    from math import isqrt
    r = []
    p = 1
    while p*p <= d:
        r.append(p)
        d -= p*p
        p *= base
    for a in range(isqrt(d), -1, -1):
        e = d-a*a
        for b in range(isqrt(e), -1, -1):
            f = e-b*b
            for c in range(isqrt(f), -1, -1):
                z = isqrt(f-c*c)
                if c*c+z*z == f:
                    return r+[a, b, c, z]
    raise ArithmeticError("padding")


def integrated(R):
    # Verify the weighted trajectory in the *same* upper triangular coordinates.
    # The given triangular R certifies the minimum by the last nonzero coordinate.
    m = len(R)
    L = (2*m-1).bit_length()
    s = 8*L*L
    T = 4096*(s+4)*m**3
    h = [R[j][j] for j in range(m)]
    check(min(h)**2 >= T and max(h) <= 2*min(h), "frame bounds")
    U = [[Q(v, h[i]) for v in row] for i, row in enumerate(R)]
    G = mul(tp(R), R)
    A = G
    f = diag([0]*m)
    outputs = []
    costs = []
    b = Q(1,4)
    delta = b/m
    noncommuting = 0
    for i in range(m):
        old = tr(invpd(add(diag([b]*m), f, -1)))
        c = add(diag([b+delta]*m), f, -1)
        u = invpd(c)
        gap = old-tr(u)
        w = add(u, mul(u,u), 1/gap)
        check(tr(w) <= 8*m and old <= 4*m, "admissible weight")
        d = A[0][0]
        check(d.denominator == 1 and Q(h[i]**2, 2) <= d <= h[i]**2, "pivot interval")
        base = 2
        while base**(2*s) < d:
            base += 1
        x = square_padding(int(d), base)
        check(len(x) <= s+4, "row count")
        def tail(M):
            return [row[i+1:] for row in M[i+1:]]
        if i+1 < m:
            changes, Y, v, charge = step(base, x, A[0][1:], tail(U), h[i+1:], tail(w), True)
            e = [[Q(0)]*(i+1)+row for row in v]
            A = add([row[1:] for row in A[1:]], mul(tp(Y), Y), -1)
            invpd(A)
        else:
            Y, e = [[] for _ in x], [[Q(0)]*m for _ in x]
            changes, charge = 0, Q(0)
        outputs += [[0]*i+[x[k]]+row for k, row in enumerate(Y)]
        H = mul(tp(e), e)
        noncommuting += mul(c,H) != mul(H,c)
        cost = tr(mul(w,H))
        check(cost <= charge <= tr(w)/(128*m), "exact adaptive score")
        f = add(f,H)
        b += delta
        new = tr(invpd(add(diag([b]*m), f, -1)))
        check(new <= old, "adaptive barrier")
        if i+1 < m:
            # Recompute the Schur complement by a separate block inverse.
            S = add(G, mul(mul(tp(R), f), R), -1)
            X = [row[:i+1] for row in S[:i+1]]
            J = [row[i+1:] for row in S[:i+1]]
            check(A == add(tail(S), mul(tp(J), mul(invpd(X), J)), -1), "cumulative Schur")
        costs.append([int(d), len(x), changes, cost > 0, new < old])
    check(mul(tp(outputs), outputs) == G and b == Q(1, 2), "full reconstruction")
    check(noncommuting >= 1, "noncommuting adaptive path")
    return {"dimension":m, "threshold":T, "gram":[list(map(int, row)) for row in G],
            "pivots_rows_notnearest_positive_decreases":costs, "noncommuting":noncommuting,
            "integer_rows":[list(map(int, row)) for row in outputs]}


def constants():
    for m in list(range(1, 2001))+[2**j+1 for j in range(12, 85, 4)]:
        L = (2*m-1).bit_length()
        s = 8*L**2
        T = 4096*(s+4)*m**3
        check(T//(m*m)*2**(2*L**2) <= 2**(3*s), "dyadic margin")
        check(32*(s+4)*m*m*(128*m) <= T, "threshold")
    return 2000+len(range(12, 85, 4))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__)
    record = dict(status="PASS", script_sha256=sha256(path.read_bytes()).hexdigest(),
                  scope="Finite exact arithmetic; no proof of the asymptotic bounds.",
                  ledger=ledger(), barrier=barrier(), parameter_tests=constants(),
                  adaptive=[integrated(matrix) for matrix in [
                      [[5491, 201, -613], [0, 5617, 311], [0, 0, 5999]],
                      [[17389, -20436, 9764, 123457], [0, 15971, -75641, 53],
                       [0, 0, 20011, 11083], [0, 0, 0, 16267]]]])
    output = (json.dumps(record, indent=2)+"\n").encode()
    if args.check:
        check(output == path.with_suffix(".json").read_bytes(), "archived JSON")
    else:
        path.with_suffix(".json").write_bytes(output)
    print("PASS", record["ledger"], record["barrier"])
