"""紧格、尾关系和锥截面的独立精确样例。Python 3.10+ 标准库。"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path


def require(test, label):
    if not test:
        raise AssertionError(label)


def prime(x):
    return x >= 2 and all(x % a for a in range(2, isqrt(x)+1))


# a + b sqrt(w) 用整数对存储。下列格内积整体乘 q，避免分母。
def sign(value, w):
    a, b = value
    if a*b >= 0:
        return (a+b > 0)-(a+b < 0)
    delta = a*a-b*b*w
    return ((a > 0)-(a < 0))*((delta > 0)-(delta < 0))


def plus(v, u, n=1):
    return tuple(a+n*b for a, b in zip(v, u))


def det(v, u):
    return v[0]*u[1]-v[1]*u[0]


def lattice(p, q, n):
    w = p*q

    def dot(v, u):
        a, b = v
        c, d = u
        return (1+w)*a*c+q*q*b*d, -q*(a*d+b*c)

    def norm(v):
        return dot(v, v)

    def gram_area(v, u):
        a, b = norm(v)
        c, d = norm(u)
        e, f = dot(v, u)
        return (a*c+b*d*w-e*e-f*f*w, a*d+b*c-2*e*f)

    # 先检查论文所用的特定基，再从标准整数基独立进行二维约化。
    x, y = (1, 1), (-n-1, -n)
    require(det(x, y) == 1 and gram_area(x, y) == (q*q, 0), "chosen basis")
    require(sign(plus(plus(norm(x), norm(y)), (7*q, 0), -1), w) < 0, "trace")
    v, u = (1, 0), (0, 1)
    steps = 0
    while True:
        if sign(plus(norm(v), norm(u), -1), w) > 0:
            v, u = u, (-v[0], -v[1])
        z = dot(v, u)
        direction = sign(z, w)
        if sign(plus(norm(v), z, -2*direction), w) >= 0:
            break
        before = norm(u)
        u = plus(u, v, -direction)
        require(sign(plus(before, norm(u), -1), w) > 0, "descent")
        steps += 1
    require(det(v, u) == 1 and gram_area(v, u) == (q*q, 0), "reduction")
    require(sign(plus((-q, 0), norm(v), 7), w) > 0, "shortest length squared")
    # 对邻近整数坐标再直接核对有限个长度。
    for a in range(-5, 6):
        for b in range(-5, 6):
            if a or b:
                z = plus((a*v[0], a*v[1]), u, b)
                require(sign(plus(norm(z), norm(v), -1), w) >= 0, "neighbors")
    return dict(first=v, second=u, subtractions=steps, shortest_times_q=norm(v))


def cross(r, s):
    return (r[0]*s[0], r[0]*s[1]+r[1]*s[0], r[1]*s[1])


def relations(p, q, m, D, r, s):
    # (A,B,E,C11,C12,C22)
    rs, rr, ss = cross(r, s), cross(r, r), cross(s, s)
    second = tuple(2*m*a-p*b-q*c for a, b, c in zip(rs, rr, ss))
    return ((m, 2, 0, *(-4*a for a in rs)), (-D, 0, 1, *second))


def inner(v, u):
    return sum(x*y for x, y in zip(v, u))


def rank(rows):
    pivots = {}
    for row in rows:
        v = tuple(map(Q, row))
        for k in sorted(pivots):
            v = plus(v, pivots[k], -v[k])
        if any(v):
            k = next(j for j, x in enumerate(v) if x)
            pivots[k] = tuple(x/v[k] for x in v)
    return len(pivots)


def example(n, c):
    p, q = 4*n*n+c, 4*(n+1)**2+c
    require(prime(p) and prime(q) and p % 4 == q % 4, "prime pair")
    m = isqrt(p*q)
    m -= 1-m % 2
    require(m*m < p*q < (m+2)**2 and m == 4*n*(n+1)+c, "odd floor")
    require(m*m-p*q == -4*c, "D")
    r, s = (1, -n-1), (1, -n)
    eq = relations(p, q, m, -c, r, s)
    # 1,θ 坐标，θ²=mθ+c。核查两份实际整表示及非零差。
    left = (1+c+4, m+2)
    right = (1+c+p+q-2*m, m-2+4)
    require(left == right and p+q-2*m == 4, "different representations")
    return dict(n=n, p=p, q=q, m=m, reduced=lattice(p, q, n),
                equality=left), eq


def family(c):
    indices = [n for n in range(1, 251)
               if prime(4*n*n+c) and prime(4*(n+1)**2+c)][:8]
    require(len(indices) == 8, "sample size")
    records, eqs = zip(*(example(n, c) for n in indices))
    rows = sum(eqs, ())
    # 两条候选射线的迹归一，逐式检查而非仅用秩。
    u = (0, 2, 4, 1, 0, 0)
    v = (1, Q(-c, 2), 0, 0, 0, 1)
    require(rank((u, v)) == 2 and all(inner(a, r) == 0 for r in (u, v)
                                      for a in rows), "kernel rays")
    triples = 0
    for sample in combinations(eqs, 3):
        require(rank(sum(sample, ())) == 4, "every triple has common kernel")
        triples += 1
    # C=diag((j+sqrt(2))²,1)。把实共轭行拆成有理部分和根号二系数。
    # 同步共轭只是第二行变号。此处是抽象关系样本，不宣称均有实际表示。
    for j in range(2, 10):
        a, b = plus(v, u, j*j+2), tuple(2*j*x for x in u)
        require(rank((a, b)) == 2 and rank((u, v, a, b)) == 2, "common span")
        require(all((16*Q(x)).denominator == 1 for x in (*a, *b)), "denominator")
        require(all(inner(row, a) == inner(row, b) == 0 for row in rows),
                "both conjugates")
        require(sign((j*j+2, -2*j), 2) > 0, "conjugate positivity")
    tests = 0
    for K in range(1, 65):
        functional = (K*K, 2*K, 1, 0, 0, 0)
        eu, ev = inner(functional, u), inner(functional, v)
        require((eu, ev) == (4*(K+1), K*(K-c)), "endpoint values")
        if K >= 32:
            require(min(eu, ev) > 16*8, "uniform lower bound")
        for j in range(17):
            t = Q(j, 16)
            z = tuple(t*x+(1-t)*y for x, y in zip(u, v))
            require(z[3]+z[5] == 1 and z[4] == 0, "trace section")
            require(inner(functional, z) == t*eu+(1-t)*ev, "affine section")
            tests += 1
    return dict(c=c, examples=records, triples=triples, joint_rank=rank(rows),
                trace_endpoints=[list(map(str, z)) for z in (u, v)],
                conjugate_pairs=8, section_tests=tests)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限素数对的格约化、线性关系、共轭行及锥截面。未检验无限取素或枚举全部见证。",
                  convention="shortest_times_q 是 q 乘最短长度平方的有理部分及 sqrt(pq) 系数。",
                  families=[family(c) for c in (1, 3)])
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    target = script.with_suffix(".json")
    if args.check:
        require(target.read_bytes() == raw, "record or script hash mismatch")
    else:
        target.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
