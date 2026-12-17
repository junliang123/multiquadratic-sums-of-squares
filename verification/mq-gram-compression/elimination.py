"""复算固定 LDL 尾度量上的整数消元。Python 3.10+，仅用标准库。"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), 0)


def sub(x, y):
    return [a-b for a, b in zip(x, y, strict=True)]


def minus(A, B):
    return [sub(a, b) for a, b in zip(A, B, strict=True)]


def trans(A):
    return [list(col) for col in zip(*A, strict=True)]


def mul(A, B):
    cols = trans(B)
    return [[dot(a, col) for col in cols] for a in A]


def gram(A):
    return mul(trans(A), A)


def tail(A, i):
    return [row[i:] for row in A[i:]]


def integers(A):
    check(all(x.denominator == 1 for row in A for x in row), "条目不整")
    return [[int(x) for x in row] for row in A]


def inverse(A):
    # 独立的有理 Gauss-Jordan 求逆，不调用 LDL 例程。
    n = len(A)
    rows = [list(map(F, A[i]))+eye(n)[i] for i in range(n)]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        scale = rows[i][i]
        rows[i] = [x/scale for x in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = sub(rows[j], [rows[j][i]*x for x in rows[i]])
    result = [row[n:] for row in rows]
    check(mul(A, result) == eye(n), "求逆")
    return result


def schur(A, i):
    if i == 0:
        return [row[:] for row in A]
    top = [row[:i] for row in A[:i]]
    cross = [row[i:] for row in A[:i]]
    return minus(tail(A, i), mul(trans(cross), mul(inverse(top), cross)))


def weighted(U, h2):
    return mul(trans(U), [[v*h for v in row] for h, row in zip(h2, U, strict=True)])


def ldl(A):
    n = len(A)
    U, h2 = eye(n), []
    check(A == trans(A), "矩阵不对称")
    for i in range(n):
        h = F(A[i][i])-sum(h2[r]*U[r][i]**2 for r in range(i))
        check(h > 0, "非正的 LDL 主元")
        h2.append(h)
        for j in range(i+1, n):
            U[i][j] = (F(A[i][j])-sum(h2[r]*U[r][i]*U[r][j] for r in range(i)))/h
    check(weighted(U, h2) == A, "LDL 回代")
    return U, h2


def parameters(m):
    L = (2*m-1).bit_length()
    s = 8*L**2
    return L, s, 4096*(s+4)*m**3


def forbidden(n):
    while n and n % 4 == 0:
        n //= 4
    return n % 8 == 7


def four(n):
    # 固定顺序找补足向量。仅用于这里的有限实例，不作复杂度主张。
    check(n >= 0, "四平方余数为负")
    factor = 1
    while n and n % 4 == 0:
        n //= 4
        factor *= 2
    for a in range(isqrt(n), -1, -1):
        r = n-a*a
        if forbidden(r):
            continue
        for b in range(isqrt(r), -1, -1):
            v = r-b*b
            if v % 8 in (3, 6, 7):
                continue
            for c in range(isqrt(v), -1, -1):
                d = isqrt(v-c*c)
                if d*d+c*c == v:
                    return [factor*t for t in (a, b, c, d)]
    raise ArithmeticError("未能补足四平方")


def powers(d, s):
    check(d >= 2, "主元太小")
    low, high = 1, 2
    while high**(2*s) < d:
        high *= 2
    while high-low > 1:
        mid = (low+high)//2
        if mid**(2*s) < d:
            low = mid
        else:
            high = mid
    B = high
    check((B-1)**(2*s) < d <= B**(2*s), "幂基向上取整")
    x, p, left = [], 1, d
    while p*p <= left:
        x.append(p)
        left -= p*p
        p *= B
    r = len(x)
    check(1 <= r <= s and left < p*p and 3*d < 4*p*p, "幂向量长度或端点")
    x += four(left)
    check(dot(x, x) == d, "主元四平方补足")
    return x, r, B


def closest(t, V):
    # 只取三角近整。半整数向正无穷取整。未在所有取整方案中极小化势。
    a, eps = [], []
    for j, v in enumerate(t):
        center = F(v)+sum(V[i][j]*eps[i] for i in range(j))
        rounded = (center+F(1, 2))//1
        a.append(rounded)
        eps.append(rounded-center)
    check(all(abs(e) <= F(1, 2) for e in eps), "近整半径")
    check(sub(a, t) == [dot(eps, col) for col in trans(V)], "近整三角方向")
    return a


def norm(v, dual):
    return dot([dot(row, v) for row in dual], v)


def column(R, V, h2, s):
    d, g = R[0][0], R[0][1:]
    x, r, B = powers(d, s)
    W = weighted(V, h2)
    dual = inverse(W)
    rho2 = sum((1/(4*h) for h in h2), F(0))
    target = [[F(a*t, d) for t in g] for a in x]
    Y = [closest(t, V) for t in target]
    initial = minus(Y, target)
    for v in initial:
        check(norm(v, dual) <= rho2, "初近整误差")
    error = sub(g, [dot(x, col) for col in trans(Y)])
    before = error[:]
    check(before == [-dot(x, v) for v in trans(initial)], "交叉差符号")
    check(norm(error, dual) <= len(x)*d*rho2, "初始交叉差")
    changes = 0
    predicted = [row[:] for row in initial]
    predicted[r-1] = sub(predicted[r-1], [F(-a, x[r-1]) for a in before])
    frobenius2 = sum((int(i == j)-(F(x[j], x[r-1]) if i == r-1 else 0))**2
                     for i in range(len(x)) for j in range(len(x)))
    for j in range(r-1, -1, -1):
        value = [F(a, x[j]) for a in error]
        change = closest(value, V)
        if j == 0:
            check(change == error, "个位精确修正")
        else:
            digit_error = sub(change, value)
            predicted[j] = sub(predicted[j], [-v for v in digit_error])
            predicted[j-1] = sub(predicted[j-1], [B*v for v in digit_error])
            frobenius2 += 1+B*B
        if j+1 == r:
            check(norm(change, dual) <= 2*(1+F(len(x)*d, x[j]**2))*rho2, "首位费用")
        else:
            check(norm(change, dual) <= (1+B)**2*rho2, "后续位费用")
        changes += int(any(change))
        Y[j] = [a+b for a, b in zip(Y[j], change, strict=True)]
        error = sub(error, [x[j]*a for a in change])
        check(norm(error, dual) <= x[j]**2*rho2, "修正余量")
    check(not any(error) and [dot(x, col) for col in trans(Y)] == g, "交叉项未恢复")
    rows = integers([[a]+y for a, y in zip(x, Y, strict=True)])
    Z = minus(Y, target)
    check(Z == predicted, "误差的逐位展开")
    check(frobenius2 == len(x)-2+F(d, x[r-1]**2)+(r-1)*(1+B*B)
          <= 4*(s+4)*B**2, "系数平方和")
    check(not any(dot(x, col) for col in trans(Z)), "误差与首列不垂直")
    excess = gram(Z)
    check(excess == minus(gram(Y), [[F(a*b, d) for b in g] for a in g]), "超额恒等式")
    cost = sum((norm(v, dual) for v in Z), F(0))
    check(cost == sum(dot(a, b) for a, b in zip(excess, dual, strict=True)), "误差迹")
    check(cost <= 16*(s+4)*B**2*rho2, "确定性误差界")
    diff = integers(minus(R, gram(rows)))
    check(not any(diff[0]) and not any(row[0] for row in diff), "主元行列未清零")
    check(tail(diff, 1) == minus(schur(R, 1), excess), "单步 Schur 恒等式")
    return rows, Z, tail(diff, 1), dict(
        pivot=d, base=B, powers=r, supplement=x[r:],
        initial_cross_error=before, nonzero_corrections=changes,
        radius_squared=str(rho2), excess_trace=str(cost))


def encode(rows):
    return [" ".join(map(str, row)) for row in rows if any(row)]


def run_case(name, G, *, high=True, ambient=None):
    G = integers(G)
    n = len(G)
    m = ambient if ambient is not None else n
    check(1 <= n <= m, "环境维数")
    L, s, threshold = parameters(m)
    U, h2 = ldl(G)
    if high:
        check(min(h2) >= threshold, "手工最小值下界不足")
        check(all(h2[i] <= m**2*h2[j] for i in range(n) for j in range(i, n)), "基长比")
    R = G
    corrected = G
    full = []
    records = []
    total = F(0)
    for i in range(n):
        check(R == schur(corrected, i), "步前全局 Schur")
        ldl(R)
        V = tail(U, i+1)
        check(weighted(V, h2[i+1:]) == schur(G, i+1), "原矩阵的 LDL 尾块")
        rows, Z, R, info = column(R, V, h2[i+1:], s)
        if high:
            check(h2[i]/2 <= info["pivot"] <= h2[i], "当前主元界")
            check(all(info["base"]**2*threshold <= 32*m**2*h for h in h2[i+1:]),
                  "进位幂基与后续正交化长度")
        full.extend([[0]*i+row for row in rows])
        embedded = [[0]*(i+1)+v for v in Z]
        corrected = minus(corrected, gram(embedded))
        total += F(info["excess_trace"])
        check(R == schur(corrected, i+1), "累计误差嵌入后的 Schur")
        loss = minus(G, corrected)
        trace = sum(dot(a, b) for a, b in zip(loss, inverse(G), strict=True))
        check(total == trace, "尾部超额迹与嵌入全矩阵迹不符")
        left = minus(G, gram(full))
        check(left == [[0 if min(j, k) <= i else R[j-i-1][k-i-1]
                        for k in range(n)] for j in range(n)], "原整矩阵的残阵")
        records.append(info)
        if not high:
            check(len(R) == 1 and R[0][0] <= 0 and total >= 1, "反例未触及边界")
            info["failed_tail"] = R[0][0]
            break
        ldl(corrected)
        check(total < F(1, 2), "本组正例未保留一半余量")
        if R:
            check(R[0][0] >= h2[i+1]/2 and R[0][0] <= h2[i+1], "下一主元界")
    check(len(full) <= n*(s+4), "总行数")
    result = dict(name=name, matrix=G, L=L, s=s, T=threshold,
                  squared_GS=list(map(str, h2)), steps=records,
                  embedded_excess_trace=str(total), nonzero_rows=encode(full))
    if high:
        check(not R and gram(full) == G, "整表示未恢复全部 Gram")
        check(gram([list(map(int, row.split())) for row in result["nonzero_rows"]]) == G,
              "公开行证书")
    return result, full


def shear(m, unit, amp):
    # 可逆整数剪切之后仍有非整数的三角系数。各支撑间同时有正负内积。
    U = eye(m)
    for i in range(m):
        for j in range(i+1, m):
            U[i][j] = (-1)**(i+j)*(amp*(i+j+1)+F((3*i+j)%7+1, 8))
    return integers(weighted(U, [unit*(i+2) for i in range(m)]))


def high_cases():
    T1, T2, T3 = [parameters(i)[2] for i in range(1, 4)]
    examples = [
        ("unary_threshold", [[T1]]),
        ("unary_power_endpoint", [[7**16]]),
        ("binary_threshold", [[T2, T2//2], [T2//2, 2*T2]]),
        ("binary_above_power", [[2**64+1, -(2**63+17)], [-(2**63+17), 2**66+53]]),
        ("binary_exact_power", [[5**64, 7**18+1], [7**18+1, 5**64+57]]),
        ("ternary_threshold", shear(3, T3, 0)),
        ("quaternary_long_shear", shear(4, 2**48, 10**12+1)),
        ("six_long_shear", shear(6, 2**56, 10**30+3)),
        ("eight_fractional_shear", shear(8, 2**40, 0)),
    ]
    # 无特殊三角形状的严格对角占优正定整矩阵，原 LDL 一般带分母。
    for m in (3, 4, 5, 7, 9):
        base = 2**(30+3*m)
        A = [[0]*m for _ in range(m)]
        for i in range(m):
            for j in range(i):
                v = (base*(3*i+2*j+1))//(5*m+1)+i+j+1
                A[i][j] = A[j][i] = (-1)**(i*j+j+1)*v
        for i in range(m):
            A[i][i] = base+sum(map(abs, A[i]))+i
        examples.append((f"dense_{m}", A))
    return [run_case(name, G)[0] for name, G in examples]


def small_cases():
    results = []
    for m, singular in ((3, False), (4, False), (6, False), (5, True)):
        # 在适配的整基中首向量为 e_1，原基为下方的整数剪切。
        C = eye(m)
        for j in range(1, m):
            C[j][0] = j*(-1)**j
        W = integers(inverse(C))
        held = [] if singular else [[1]+[j*(-1)**j for j in range(1, m)],
                                    [-1]+[2-j for j in range(1, m)]]
        minimum = len(held)
        rest = [[0]+[2**17 if i == j else 0 for j in range(m-1)] for i in range(m-1)]
        raw = mul(held+rest, C)
        G = gram(raw)
        short = [row[0] for row in W]
        check(dot([dot(row, short) for row in G], short) == minimum, "最短向量")
        adapted = mul(raw, W)
        kept = [row for row in adapted if row[0]]
        dropped = [row[1:] for row in adapted if not row[0]]
        check(kept == held and len(kept) <= minimum and gram(dropped) == weighted(eye(m-1), [2**34]*(m-1)),
              "小最小值拆分")
        case, rebuilt = run_case("small_tail", gram(dropped), ambient=m)
        rows = mul(kept+[[0]+row for row in rebuilt], C)
        check(gram(rows) == G, "低最小值恢复")
        results.append(dict(dimension=m, shortest_vector=short, minimum=minimum, matrix=G,
                            retained_rows=len(kept), tail_threshold=case["T"],
                            recovered_rows=encode(rows)))
    return results


def boundary_cases():
    result = []
    for name, witness in (("zero_tail", [[1, 1], [1, 0]]),
                          ("negative_tail", [[3, 1], [1, 0]])):
        entry, _ = run_case(name, gram(witness), high=False)
        check(entry["steps"][0]["failed_tail"] == (0 if name == "zero_tail" else -2),
              "反例数值")
        entry["initial_witness"] = witness
        result.append(entry)
    return result


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__)
    high = high_cases()
    records = [step for example in high for step in example["steps"]]
    data = dict(status="PASS", script_sha256=sha256(path.read_bytes()).hexdigest(),
                scope="精确有限消元、正负余量、低最小值拆分。未搜索 KZ 基，未按逆迹势选择舍入。",
                summary=dict(high_minimum_cases=len(high), high_minimum_steps=len(records),
                             nonzero_rows=sum(len(case["nonzero_rows"]) for case in high),
                             nonzero_corrections=sum(s["nonzero_corrections"] for s in records),
                             bases=sorted({step["base"] for step in records})),
                high_minimum=high, low_minimum=small_cases(), boundary=boundary_cases())
    encoded = (json.dumps(data, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    out = path.with_suffix(".json")
    if args.check:
        check(out.read_bytes() == encoded, "报告字节或脚本摘要不一致")
    else:
        out.write_bytes(encoded)
    print(data["status"], data["script_sha256"], data["summary"])


if __name__ == "__main__":
    main()
