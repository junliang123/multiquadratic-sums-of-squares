"""分列门槛的有理数测试。基础矩阵运算及进位沿用 mq-gram-compression/adaptive.py。"""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), F(0))


def trans(A):
    return list(map(list, zip(*A, strict=True)))


def mul(A, B):
    cols = trans(B)
    return [[dot(row, c) for c in cols] for row in A]


def diagonal(d):
    return [[F(x) if i == j else F(0) for j in range(len(d))] for i, x in enumerate(d)]


def scale(c, A):
    return [[c*x for x in r] for r in A]


def plus(A, B, c=1):
    return [[u+c*v for u, v in zip(x, y, strict=True)] for x, y in zip(A, B, strict=True)]


def gram(A):
    return mul(trans(A), A)


def tail(A, i):
    return [r[i:] for r in A[i:]]


def trace(A):
    return sum((row[i] for i, row in enumerate(A)), F(0))


def ldl(A, strict=True):
    check(A == trans(A), "非对称")
    U = diagonal([1]*len(A))
    H = []
    for i, row in enumerate(A):
        d = F(row[i])-sum(H[j]*U[j][i]**2 for j in range(i))
        check(d > 0 or (not strict and d == 0), "正定或半正定检查")
        for k in range(i+1, len(A)):
            a = row[k]-sum(H[j]*U[j][i]*U[j][k] for j in range(i))
            if d == 0:
                check(a == 0, "零主元所在行有非零项")
            else:
                U[i][k] = a/d
        H.append(d)
    return U, H


def inverse(A):
    n = len(A)
    I = diagonal([1]*n)
    rows = [list(map(F, row))+e for row, e in zip(A, I, strict=True)]
    for i in range(n):
        d = rows[i][i]
        check(d > 0, "逆矩阵的前导主元")
        rows[i] = [v/d for v in rows[i]]
        for j in range(n):
            if i != j:
                a = rows[j][i]
                rows[j] = [v-a*u for v, u in zip(rows[j], rows[i], strict=True)]
    check([r[:n] for r in rows] == I, "消元求逆")
    return [r[n:] for r in rows]


def schur(A, i):
    if not i:
        return A
    top, rhs = [r[:i] for r in A[:i]], [r[i:] for r in A[:i]]
    return plus(tail(A, i), mul(trans(rhs), mul(inverse(top), rhs)), -1)


def four(n):
    # 从大到小枚举，跳过不能是三平方及二平方的余数。
    factor = 1
    while n and n % 4 == 0:
        factor *= 2
        n //= 4
    for a in range(isqrt(n), -1, -1):
        u = n-a*a
        v = u
        while v and v % 4 == 0:
            v //= 4
        if v % 8 == 7:
            continue
        for b in range(isqrt(u), -1, -1):
            w = u-b*b
            if w % 8 in (3, 6, 7):
                continue
            for c in range(isqrt(w), -1, -1):
                d = isqrt(w-c*c)
                if d*d+c*c == w:
                    return [factor*t for t in (a, b, c, d)]
    raise ArithmeticError("四平方")


def ceil_log2(value):
    k = 0
    while 2**k < value:
        k += 1
    return k


def prefix(d, s):
    B = 2
    while B**(2*s) < d:
        B += 1
    check((B-1)**(2*s) < d <= B**(2*s), "进位基")
    x, p, left = [], 1, d
    while p*p <= left:
        x.append(p)
        left -= p*p
        p *= B
    r = len(x)
    x += four(left)
    check(dot(x, x) == d and 1 <= r <= s and 3*d < 4*p*p, "首列")
    return x, r, B


class Tail:
    # 所有增量及余量按 Gamma 左右同乘存储。第一个坐标没有误差，删去。
    def __init__(self, h2, p):
        self.n = len(p)
        self.scale2 = [h/u for h, u in zip(h2, p, strict=True)]
        self.gamma2 = diagonal(self.scale2[1:])
        self.J = diagonal([0]*(self.n-1))
        self.margin = diagonal([v/4 for v in h2[1:]])
        self.cap = [0]*(self.n-1)
        self.phi = trace(mul(inverse(self.margin), self.gamma2))
        check(self.phi <= F(1, 256), "初始势")
        self.noncommuting = self.updates = self.active = self.different = 0
        self.worst = F(0)

    def rounded(self, target, V, B):
        n = self.n
        start = n-len(target)
        mask = [int(j >= start) for j in range(1, n)]
        P = diagonal(mask)
        if mul(P, self.margin) != mul(self.margin, P):
            self.noncommuting += 1
        self.cap = [x+128*y for x, y in zip(self.cap, mask, strict=True)]
        G = self.gamma2
        GP = mul(G, P)
        C = plus(self.margin, scale(128, GP))
        A = inverse(C)
        AGA = mul(mul(A, G), A)
        gap = self.phi-trace(mul(A, G))
        check(gap >= 128*trace(mul(AGA, GP)) > 0, "非交换差分")
        W = plus(A, AGA, 1/gap)
        trPW = trace(mul(W, GP))
        check(0 < trPW <= F(3, 256), "支撑权迹")
        e = [F(0)]*(n-1)
        y = []
        score = F(0)
        for j, v in enumerate(target):
            index = start-1+j
            theta = v+sum(e[start-1+i]*V[i][j] for i in range(j))
            trials = []
            for a in (theta//1, -((-theta)//1)):
                e[index] = a-theta
                trials.append((dot(mul([e], W)[0], e), a))
            cost, a = min(trials)
            check(cost <= score+W[index][index]/4, "单坐标")
            e[index] = a-theta
            score = cost
            self.different += int(abs(e[index]) > F(1, 2))
            y.append(a)
        J = scale(16*B*B, gram([e]))
        q = trace(mul(A, J))
        term = trace(mul(AGA, J))
        cost = trace(mul(W, J))
        check(cost == q+term/gap and cost <= 32*trPW <= F(3, 8), "加权代价")
        self.worst = max(cost, self.worst)
        self.margin = plus(C, J, -1)
        ldl(self.margin)
        phi = trace(mul(inverse(self.margin), G))
        check(phi == trace(mul(A, G))+term/(1-q) <= self.phi, "势递减")
        self.phi = phi
        self.J = plus(self.J, J)
        self.updates += 1
        self.active += int(any(e))
        return y, [F(0)]+e


def eliminate_column(d, g, s, V, barrier):
    x, r, B = prefix(d, s)
    a, p = len(x), x[r-1]
    n = barrier.n
    for j in range(n-len(g), n):
        check(B*B <= 8*barrier.scale2[j], "自适应位数")
    cols, eps, Y = [], [], []
    target = [[F(v*z, d) for z in g] for v in x]
    for i in range(a):
        c = [F(int(j == i)) for j in range(a)]
        c[r-1] -= F(x[i], p)
        cols.append(c)
        row, e = barrier.rounded(target[i], V, B)
        eps.append(e)
        Y.append(row)
    z = [w-dot(x, col) for w, col in zip(g, trans(Y), strict=True)]
    for j in range(r-1, 0, -1):
        cols.append([int(j == u)-B*int(j-1 == u) for u in range(a)])
        row, e = barrier.rounded([w/x[j] for w in z], V, B)
        eps.append(e)
        Y[j] = [w+y for w, y in zip(Y[j], row, strict=True)]
        z = [w-x[j]*y for w, y in zip(z, row, strict=True)]
    Y[0] = [w+y for w, y in zip(Y[0], z, strict=True)]
    check(all(v.denominator == 1 for row in Y for v in row), "表示整性")
    check([dot(x, col) for col in trans(Y)] == g, "交叉内积")
    # 选择进位时从高到低，核算分块矩阵时再按主稿从低到高重排。
    cols[a:] = reversed(cols[a:])
    eps[a:] = reversed(eps[a:])
    P = trans(cols)
    check(len(eps) == 2*r+3, "行预算")
    # 用精确 LDL 检查算子范数上界，不用 Frobenius 范数代替。
    ldl(plus(diagonal([16*B*B]*a), gram(cols), -1), strict=False)
    Z = plus(Y, target, -1)
    Zbar = mul(P, eps)
    check(all(not any(row[:n-len(g)]) for row in Zbar), "前置零")
    check(mul([row[n-len(g):] for row in Zbar], V) == Z, "进位误差分解")
    check(gram(Z) == plus(gram(Y), scale(F(1, d), gram([g])), -1), "尾项超额")
    J = scale(16*B*B, gram(eps))
    ldl(plus(J, gram(Zbar), -1), strict=False)
    return [[x[i]]+list(map(int, Y[i])) for i in range(a)], Z, Zbar, J, r, B



def run(h):
    n = len(h)
    L = ceil_log2(2*n)
    M = 65536*n*L
    V = diagonal([1]*n)
    for i in range(n):
        for j in range(i+1, n):
            V[i][j] = F((17*j-11*i+2)%9-4, 1 if h[i] == 1 else 4) + (-1)**j*1009
    G = mul(trans(V), mul(diagonal(h), V))
    check(all(v.denominator == 1 for row in G for v in row), "整输入")
    U, H = ldl(G)
    check(U == V and H == h and h == sorted(h), "逐投影最短的逆序对偶基")
    check(all(v >= 65536*(j+1)*L for j, v in enumerate(H) if j), "门槛")
    p = [min(v, M) for v in H]
    s = [min(ceil_log2(max(2, v)), ceil_log2(M*v/min(H[i:]))) for i, v in enumerate(H)]
    check(sum(s) <= 20*n*L, "总位数")
    check(all(512*sum(2*a+4 for a in s[:j]) <= p[j] for j in range(1, n)), "前缀计费")
    barrier = Tail(H, p)
    R = G
    rows = []
    real = diagonal([0]*n)
    log = []
    for i in range(n):
        d = int(R[0][0])
        check(R[0][0] == d and H[i]/2 <= d <= H[i], "主元夹逼")
        base = None
        if d == 1:
            block = [list(map(int, R[0]))]
        elif i == n-1:
            block = [[x] for x in four(d)]
        else:
            old = barrier.J
            block, Z, Zbar, J, r, base = eliminate_column(d, R[0][1:], s[i], tail(U, i+1), barrier)
            check(barrier.J == plus(old, tail(J, 1)), "实际行费之和")
            real = plus(real, gram(Zbar))
            check(mul(Zbar, U) == [[0]*(i+1)+v for v in Z], "归一化还原")
        ldl(plus(barrier.J, tail(real, 1), -1), strict=False)
        ldl(plus(scale(F(1, 2), diagonal(H)), real, -1))
        check(all(4*x <= v for x, v in zip(barrier.cap, p[1:], strict=True)), "各列预算")
        reduced = plus(R, gram(block), -1)
        check(not any(reduced[0]), "首列消尽")
        R = tail(reduced, 1)
        adjusted = plus(G, mul(trans(U), mul(real, U)), -1)
        check(schur(adjusted, i+1) == R, "Schur 补")
        rows.extend([[0]*i+v for v in block if any(v)])
        log.append(dict(pivot=d, base=base, cap=barrier.cap[:], potential=str(barrier.phi)))
    check(gram(rows) == G and len(rows) <= 24*n*L, "恢复 Gram")
    return dict(n=n, M=M, h2=h, digits=s, G=[list(map(int, v)) for v in G],
                updates=barrier.updates, active=barrier.active, noncommuting=barrier.noncommuting,
                non_nearest=barrier.different, max_charge=str(barrier.worst), steps=log, rows=rows)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    cases = [run([32]+[65536*(i+1)*ceil_log2(2*n) for i in range(1,n)]) for n in (3, 4, 5)]
    cases += [run([1, 393216, 2**44, 2**45]), run([16, 524288, 786432, 1048576, 2**44, 2**47])]
    check(any(c["noncommuting"] for c in cases), "需要触发不交换")
    check(any(a["base"] == 3 for c in cases for a in c["steps"]), "需要触发高位进位")
    report = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="只核验五个已给基下的分列门槛、逐行权、非交换逆迹更新及精确恢复。", cases=cases)
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode()
    target = src.with_suffix(".json")
    if args.check:
        check(target.read_bytes() == raw, "结果或脚本摘要不同")
    else:
        target.write_bytes(raw)
    print(report["status"], report["script_sha256"])
    for c in cases:
        print(c["n"], c["updates"], c["active"], c["noncommuting"], c["non_nearest"],
              len(c["rows"]), [a["base"] for a in c["steps"]])


if __name__ == "__main__":
    main()
