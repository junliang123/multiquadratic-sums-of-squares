"""四维自适应整数消元与逐行逆迹势。Python 3.10+，仅用标准库。"""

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


class Barrier:
    # H=diag(h_j²)。若 D=diag(h_j)，则 C 存储 D F_tilde D，权存储 D^{-1} W D^{-1}。
    def __init__(self, h2, N, D0):
        self.n, self.N, self.D0 = len(h2), N, D0
        self.H = diagonal(h2)
        self.C = diagonal([0]*self.n)
        self.t = 0
        self.b = F(1, 4)
        self.delta = F(1, 4*N)
        self.phi = F(4*self.n)
        self.changes = 0
        self.nonzero = 0
        self.max_ratio = F(0)

    def rounded(self, target, V, B):
        # 同一条行的全部坐标使用一次确定的 W。
        n, H = self.n, self.H
        start = n-len(target)
        b = self.b+self.delta
        A = inverse(plus(scale(b, H), self.C, -1))
        AH = mul(A, H)
        gap = self.phi-trace(AH)
        check(gap >= self.delta*trace(mul(AH, AH)) > 0, "势间隔")
        W = plus(A, mul(AH, A), 1/gap)
        ldl(W)
        trW = trace(mul(W, H))
        check(0 < trW <= 4*n+4*self.N, "权迹")
        e, rounded = [F(0)]*n, []
        score = F(0)
        for j, v in enumerate(target):
            index = start+j
            theta = v+sum(e[start+i]*V[i][j] for i in range(j))
            lo = theta//1
            upper = -((-theta)//1)
            trials = []
            for a in (lo, upper):
                e[index] = a-theta
                cost = dot(mul([e], W)[0], e)
                trials.append((cost, a))
            value, a = min(trials)
            check(value <= score+W[index][index]/4, "逐坐标费用")
            score = value
            e[index] = a-theta
            self.changes += int(abs(a-theta) > F(1, 2))
            rounded.append(a)
        check(mul([e[start:]], V)[0] == [a-t for a, t in zip(rounded, target, strict=True)],
              "三角误差")
        J = scale(16*B*B, gram([e]))
        charge = trace(mul(W, J))
        check(charge == 16*B*B*score <= 32*trW/self.D0 <= F(1, 4), "单行代理费用")
        self.max_ratio = max(self.max_ratio, charge*self.D0/(32*trW))
        self.nonzero += int(any(e))
        q = trace(mul(A, J))
        extra = trace(mul(mul(AH, A), J))
        check(q < 1 and charge == q+extra/gap and extra <= (1-q)*gap, "逆迹更新预算")
        self.C = plus(self.C, J)
        new_margin = plus(scale(b, H), self.C, -1)
        ldl(new_margin)
        new_phi = trace(mul(inverse(new_margin), H))
        check(new_phi == trace(AH)+extra/(1-q) <= self.phi <= 4*n, "秩一更新和势函数递减")
        self.t += 1
        check(self.t <= self.N and b <= F(1, 2), "总步数")
        self.b, self.phi = b, new_phi
        return rounded, e


def eliminate_column(d, g, s, V, barrier):
    x, r, B = prefix(d, s)
    a, p = len(x), x[r-1]
    n = barrier.n
    for j in range(n-len(g), n):
        check(B*B*barrier.D0 <= 8*barrier.H[j][j], "自适应位数")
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


def sample(factor):
    n = m = 4
    L = ceil_log2(2*m)
    D0, N = 65536*m*L, 64*m*L
    q = factor*5*((2*D0+4)//5)
    G = [[q*int(i == j)-q//5 for j in range(n)] for i in range(n)]
    dual = inverse(G)
    for k in range(n):
        projected = schur(dual, k)
        check(projected == [[(int(i == j)+F(1, k+1))/q for j in range(n-k)]
                            for i in range(n-k)], "投影最短基的度量")
    U, H = ldl(G)
    check(H == [F(q*j, j+1) for j in range(n, 0, -1)] and min(H) >= D0, "正交化长度")
    beta2 = [h/min(H[i:]) for i, h in enumerate(H)]
    s = [ceil_log2(D0*t) for t in beta2]
    check(s == [21, 21, 20, 20] and sum(s) <= 20*n*L and sum(2*v+4 for v in s) <= N,
          "自适应预算")
    barrier = Barrier(H, N, D0)
    real, total = diagonal([0]*n), diagonal([0]*n)
    R = G
    all_rows, records = [], []
    for i in range(n):
        ldl(R)
        d = int(R[0][0])
        check(H[i]/2 <= d <= H[i] and d >= 2, "主元")
        before = barrier.t
        if i == n-1:
            rows = [[v] for v in four(d)]
            power_count, B = 0, None
        else:
            g = R[0][1:]
            old = barrier.C
            rows, Z, Zbar, J, power_count, B = eliminate_column(
                d, g, s[i], tail(U, i+1), barrier)
            check(barrier.C == plus(old, J), "逐行代理累计")
            pad = [[0]*(i+1)+v for v in Z]
            check(mul(Zbar, U) == pad, "嵌入完整误差")
            real = plus(real, gram(Zbar))
            total = plus(total, gram(pad))
        ldl(plus(barrier.C, real, -1), strict=False)
        check(mul(mul(trans(U), real), U) == total, "原基误差")
        corrected = plus(G, total, -1)
        ldl(plus(corrected, G, F(-1, 2)), strict=False)
        remaining = plus(R, gram(rows), -1)
        check(not any(remaining[0]) and not any(row[0] for row in remaining), "首行列未消尽")
        R = tail(remaining, 1)
        check(all(t.denominator == 1 for row in R for t in row), "余阵非整")
        check(schur(corrected, i+1) == R, "全局 Schur")
        all_rows.extend([[0]*i+row for row in rows])
        records.append(dict(pivot=d, base=B, powers=power_count, updates=barrier.t-before,
                            b=str(barrier.b), potential=str(barrier.phi)))
    check(gram(all_rows) == G and len(all_rows) <= sum(v+4 for v in s) <= 24*n*L, "完整恢复")
    nonzero = [row for row in all_rows if any(row)]
    check(gram(nonzero) == G, "去零行后的 Gram")
    return dict(m=m, L=L, D0=D0, N=N, q=q, G=G, h_squared=list(map(str, H)),
                beta_squared=list(map(str, beta2)), s=s, steps=records,
                updates=barrier.t, nonzero_updates=barrier.nonzero,
                non_nearest_choices=barrier.changes, max_charge_ratio=str(barrier.max_ratio),
                true_trace=str(trace(mul(real, diagonal([1/h for h in H])))),
                proxy_trace=str(trace(mul(barrier.C, diagonal([1/h for h in H])))),
                row_count=len(nonzero), rows=nonzero)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    cases = [sample(1), sample(2**21), sample(2**24)]
    check(cases[0]["non_nearest_choices"] > 0, "未覆盖偏离最近整数的权取整")
    check([row["base"] for row in cases[1]["steps"][:3]] == [2, 2, 3], "未覆盖进位基变化")
    report = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="固定四维输入的逐行取整、代理势和整表示回代。未核验一般维数的自适应预算证明。",
                  cases=cases)
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    target = src.with_suffix(".json")
    if args.check:
        check(raw == target.read_bytes(), "脚本散列或记录字节不一致")
    else:
        target.write_bytes(raw)
    print(report["status"], report["script_sha256"], [(e["updates"], e["row_count"]) for e in cases])


if __name__ == "__main__":
    main()
