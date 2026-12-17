"""Exact finite checks of pairing, signed merges, and quotient determinants."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def tp(A):
    return list(map(list, zip(*A, strict=True)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mul(A, B):
    cols = tp(B)
    return [[dot(a, b) for b in cols] for a in A]


def gram(A):
    return mul(tp(A), A)


def add(A, B, scale=1):
    return [[x+scale*y for x, y in zip(a, b, strict=True)] for a, b in zip(A, B, strict=True)]


def diag(d):
    return [[x if i == j else 0 for j in range(len(d))] for i, x in enumerate(d)]


def eye(n):
    return diag([1]*n)


def trace(A):
    return sum(r[j] for j, r in enumerate(A))


def inverse(A):
    n = len(A)
    Z = [list(map(F, r))+list(map(F, e)) for r, e in zip(A, eye(n), strict=True)]
    det = F(1)
    for j in range(n):
        i = next(i for i in range(j, n) if Z[i][j])
        if i != j:
            Z[i], Z[j] = Z[j], Z[i]
            det = -det
        v = Z[j][j]
        det *= v
        Z[j] = [t/v for t in Z[j]]
        for i in range(n):
            if i != j:
                Z[i] = [a-Z[i][j]*b for a, b in zip(Z[i], Z[j], strict=True)]
    B = [row[n:] for row in Z]
    check(mul(A, B) == eye(n), "inverse")
    return B, det


def ldl(G):
    U, H = eye(len(G)), []
    for j, row in enumerate(G):
        h = F(row[j])-sum(H[i]*U[i][j]**2 for i in range(j))
        check(h > 0, "positive definite")
        H.append(h)
        for k in range(j+1, len(G)):
            U[j][k] = (row[k]-sum(H[i]*U[i][j]*U[i][k] for i in range(j)))/h
    check(mul(tp(U), mul(diag(H), U)) == G, "LDL")
    return U, H


def cross(x, y):
    z = mul([[a] for a in x], [y])
    return add(z, tp(z))


def all_pairings(ids):
    if not ids:
        yield ()
    elif len(ids) % 2:
        for j in ids:
            yield from all_pairings(tuple(i for i in ids if i != j))
    else:
        for j in ids[1:]:
            for rest in all_pairings(tuple(i for i in ids[1:] if i != j)):
                yield ((ids[0], j),)+rest


def pair_data(rows, metric):
    # metric = G^{-1}. Never replace it by the inverse of the current active Gram.
    S = mul(gram(rows), metric)
    E = trace(S)**2+trace(mul(S, S))
    dual = mul(rows, metric)
    w = [dot(x, y) for x, y in zip(rows, dual, strict=True)]
    return E, dual, w


def matching_tests():
    rows = [[1, 2, -2], [2, 1, 4], [3, -1, 1], [1, -1, 2], [0, 0, 0],
            [1, 2, -2], [-4, 1, 0], [-3, 1, -1], [2, 3, 1], [1, 0, 1]]
    G = gram(rows)
    metric = inverse(G)[0]
    U, H = ldl(G)
    V = inverse(U)[0]
    check(any(v.denominator > 1 for row in V for v in row), "nonintegral upper basis")
    E0, dual, w = pair_data(rows, metric)
    check(E0 == 12, "unprotected moment")
    norm = {}
    for i, j in combinations(range(len(rows)), 2):
        c = cross(rows[i], rows[j])
        z = mul(tp(V), mul(c, V))
        actual = sum(t**2/(H[k]*H[l]) for k, row in enumerate(z) for l, t in enumerate(row))
        norm[i, j] = 2*(w[i]*w[j]+dot(dual[i], rows[j])**2)
        check(actual == norm[i, j], "normalization")
    tests = []
    for n in range(2, len(rows)+1):
        E, _, _ = pair_data(rows[:n], metric)
        total = E-2*dot(w[:n], w[:n])
        check(total == sum(norm[p] for p in combinations(range(n), 2)), "all unordered pairs")
        vals = [sum(norm[p] for p in pairs) for pairs in all_pairings(tuple(range(n)))]
        mean = sum(vals)/len(vals)
        check(mean == total/(n if n % 2 else n-1) and min(vals) <= mean <= E/n, "pair average")
        tests.append(dict(active=n, protected=len(rows)-n, pairings=len(vals),
                          minimum=str(min(vals)), mean=str(mean), limit=str(E/n)))
    # The conditional one-coordinate lattice is shifted, with step 2 on the diagonal.
    pairs = [(0, 1), (2, 3), (5, 6), (7, 9)]
    terms = [cross(rows[i], rows[j]) for i, j in pairs]
    order = sorted(((i, j) for i in range(3) for j in range(i, 3)), key=sum)
    prefixes, vectors = {}, []
    moment = F(0)
    for signs in product((-1, 1), repeat=len(pairs)):
        M = diag([0]*3)
        for term, sign in zip(terms, signs, strict=True):
            M = add(M, term, F(sign, 2))
        Z = mul(tp(V), mul(M, V))
        moment += sum(t*t/(H[k]*H[l]) for k, row in enumerate(Z) for l, t in enumerate(row))
        previous = ()
        for i, j in order:
            step = 2 if i == j else 1
            val = Z[i][j]
            ref = prefixes.setdefault(previous, val)
            check((val-ref) % step == 0, "shifted coordinate lattice")
            previous += (val,)
        vectors.append(previous)
    check(len(set(vectors)) == len(vectors), "distinct subset sums in sample")
    moment /= len(vectors)
    check(4*moment == sum(norm[p] for p in pairs), "centered second moment")
    return dict(gram=G, squared_heights=list(map(str, H)), trials=tests,
                distinct_sums=len(vectors), prefixes=len(prefixes), centered_moment=str(moment))


def totals(A, groups):
    return [[sum((1 if i > 0 else -1)*A[abs(i)-1][j] for i in group)
             for j in range(len(A[0]))] for group in groups]


def verify_certificate(A, protected, groups):
    check(sorted(abs(j) for z in groups for j in z) == list(range(1, len(A)+1)), "partition")
    check(all([i] in groups for i in protected), "protected signs")
    B = totals(A, groups)
    check(gram(B) == gram(A), "full signed Gram")
    # The supports partition the indices, so TT^t is diagonal. Also multiply directly.
    T = [[0]*len(A) for _ in groups]
    for row, group in zip(T, groups, strict=True):
        for i in group:
            row[abs(i)-1] = 1 if i > 0 else -1
    check(mul(T, A) == B and mul(T, tp(T)) == diag(list(map(len, groups))), "operator norm")
    return dict(output=len(B), norm_squared=max(map(len, groups)), gram=gram(B), groups=groups)


def compress(A, protected, cap=None):
    # Inputs are ordered copies of two different rows. Every pair in one round
    # has the same cross term. Opposite signs cancel successive copies.
    fixed = [[j] for j in protected]
    groups = [[i] for i in range(1, len(A)+1) if i not in protected]
    G = gram(A)
    metric = inverse(G)[0]
    U, H = ldl(G)
    rounds = []
    while len(groups) >= 4:
        rows = totals(A, groups)
        n = len(rows)
        check(n % 4 == 0 and rows == rows[:2]*(n//2), "paired input")
        E, dual, w = pair_data(rows, metric)
        cost = sum(2*(w[i]*w[i+1]+dot(dual[i], rows[i+1])**2) for i in range(0, n, 2))
        check(cost <= E/n, "chosen pairing satisfies (7)")
        groups = [groups[i]+[(-1 if i % 4 else 1)*j for j in groups[i+1]] for i in range(0, n, 2)]
        check(gram(totals(A, fixed+groups)) == G and ldl(G) == (U, H), "fixed normalization")
        rounds.append(dict(start=n, cost=str(cost), bound=str(E/n)))
        if cap and len(groups[0]) >= cap:
            break
    record = verify_certificate(A, protected, fixed+groups)
    if cap:
        check(record["norm_squared"] <= 2*cap-2, "capped groups")
    record.update(protected=protected, cap=cap, rounds=rounds)
    return record


def merge_tests():
    trials = []
    for protected, cap in (([], None), ([1], None), ([5, 51, 109], None),
                           ([4, 9, 21, 60, 257], 7)):
        A = [[1, 2], [2, 5]]*128
        for j in protected:
            A.insert(j-1, [j % 4-1, 2-j % 5])
        trial = compress(A, protected, cap)
        trial["protected_values"] = [A[j-1] for j in protected]
        trials.append(trial)
    # Three unequal cross terms C(x,y)+C(2x,y)-C(3x,y) vanish.
    A = [[1, 2], [2, 5], [2, 4], [2, 5], [3, 6], [2, 5]]
    E, dual, w = pair_data(A, inverse(gram(A))[0])
    cost = sum(2*(w[i]*w[i+1]+dot(dual[i], A[i+1])**2) for i in range(0, 6, 2))
    check(cost <= E/6, "unequal cross terms")
    other = verify_certificate(A, [], [[1, 2], [3, 4], [5, -6]])
    other.update(input=A, cost=str(cost), bound=str(E/6))
    return dict(repeated_pair=[[1, 2], [2, 5]], copies=128, trials=trials, unequal=other)


def quotient(m, count):
    P = eye(m)
    for i in range(m-1):
        P[i][i+1] = (-1)**i*(i+2)
    check(inverse(P)[1] == 1, "integer shear")
    B = [[2*t for t in P[0]], [3*t for t in P[1]]]
    heavy = B*count
    light = [P[2], [a+b for a, b in zip(P[2], P[0], strict=True)],
             P[3], [a+b for a, b in zip(P[3], P[1], strict=True)]]+P[4:]
    A = heavy+light
    G = gram(A)
    metric = inverse(G)[0]
    # First two dual basis vectors in order P[1], P[0]. Their complement has
    # metric diag(1/2,1/2,1,...,1) on the remaining integral coordinates.
    dual = mul(P, mul(metric, tp(P)))
    top = [row[:2] for row in dual[:2]]
    sides = [row[2:] for row in dual[:2]]
    low = [row[2:] for row in dual[2:]]
    V = inverse(top)[0]
    check(V == diag([4*count+F(1, 2), 9*count+F(1, 2)]), "dual head")
    projected = add(low, mul(tp(sides), mul(V, sides)), -1)
    check(projected == diag([F(1, 2)]*2+[1]*(m-4)), "projected metric")
    check(top[1][1] <= top[0][0] <= F(1, m) < F(1, 2), "first trigger i=3")
    raw = mul(A, inverse(P)[0])
    values = [dot(mul([v[2:]], projected)[0], v[2:]) for v in raw]
    check(sum(values) == m-2 and [a for a, v in zip(A, values, strict=True) if v] == light,
          "projection and kept rows")
    check(len(light) < m*(m-2), "dimension bill")
    # The two unscaled P rows lie in the full row lattice by subtraction.
    # The residual integral row basis B has saturation index six.
    H = gram(eye(2)*count)
    S, determinant = inverse(mul(B, mul(metric, tp(B))))
    check(S == diag([count+F(1, 8), count+F(1, 18)]), "own lattice quotient")
    check(count >= 2 and inverse(H)[1] <= 1/determinant and
          1/determinant == inverse(V)[1]/36, "determinant loss from nonsaturation")
    small = compress(eye(2)*count, [])
    kept = [[j] for j in range(len(heavy)+1, len(A)+1)]
    cert = verify_certificate(A, [g[0] for g in kept], kept+small["groups"])
    return dict(m=m, copies=count, shear=P, kept=len(light), trace=str(sum(values)), rank=2,
                initial_rows=len(A), terminal_determinant=count**2,
                quotient_determinant=str(1/determinant), **cert)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    z = F(7, 19)**2
    check(1+2*z/(1-z**3) < F(637, 500) and F(637, 500)**20 < 128, "theta constants")
    check(F(7, 40)**2+F(81, 112) < F(7, 8)**2, "quadratic constant")
    pairs = matching_tests()
    report = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="有限二阶矩、三角平移格、保护行、带号相消及商格降秩。未证明高斯和与一般上界。",
                  pairings=sum(t["pairings"] for t in pairs["trials"]), moments=pairs,
                  merges=merge_tests(), quotients=[quotient(m, 2**m) for m in (4, 5, 6)])
    raw = (json.dumps(report, indent=2, ensure_ascii=False)+"\n").encode("utf-8")
    target = src.with_suffix(".json")
    if args.check:
        check(target.read_bytes() == raw, "report bytes or script hash")
    else:
        target.write_bytes(raw)
    print(report["status"], report["script_sha256"], report["pairings"])


if __name__ == "__main__":
    main()
