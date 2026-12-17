"""固定环境维数时的格投影和整行格回乘。Python 3.10+，只用标准库。"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def diag(entries):
    return [[a*e for e in row] for a, row in zip(entries, identity(len(entries)), strict=True)]


def tr(M):
    return list(map(list, zip(*M, strict=True)))


def dot(u, v):
    return sum((x*y for x, y in zip(u, v, strict=True)), 0)


def scale(k, v):
    return [k*t for t in v]


def add(u, v):
    return [x+y for x, y in zip(u, v, strict=True)]


def apply(v, M):
    return [dot(v, col) for col in tr(M)]


def matmul(A, B):
    return [apply(row, B) for row in A]


def integral(v):
    check(all(a.denominator == 1 for a in v), "非整数坐标")
    return list(map(int, v))


def gram(rows, n):
    return [[sum(c*v[i]*v[j] for c, v in rows) for j in range(n)] for i in range(n)]


def inverse(M):
    n = len(M)
    R = [list(map(F, row))+unit for row, unit in zip(M, identity(n), strict=True)]
    for j in range(n):
        i = next(i for i in range(j, n) if R[i][j])
        R[i], R[j] = R[j], R[i]
        R[j] = scale(1/R[j][j], R[j])
        for k in range(n):
            if k != j:
                R[k] = add(R[k], scale(-R[k][j], R[j]))
    result = [v[n:] for v in R]
    check(matmul(M, result) == identity(n), "求逆")
    return result


def determinant(M):
    R = [list(map(F, v)) for v in M]
    det = F(1)
    for j in range(len(M)):
        i = next((i for i in range(j, len(M)) if R[i][j]), None)
        if i is None:
            return 0
        if i != j:
            R[j], R[i] = R[i], R[j]
            det = -det
        det *= R[j][j]
        for k in range(j+1, len(M)):
            R[k] = add(R[k], scale(-R[k][j]/R[j][j], R[j]))
    return integral([det])[0]


def saturation_index(B, n):
    minors = (determinant([[row[j] for j in cols] for row in B])
              for cols in combinations(range(n), len(B)))
    return gcd(*minors)


def perpendicular(v, basis, metric):
    p = v[:]
    for u in basis:
        ustar = apply(u, metric)
        p = add(p, scale(-F(dot(p, ustar), dot(u, ustar)), u))
    return p


def gs(basis, metric):
    vectors, lengths = [], []
    for v in basis:
        p = perpendicular(v, vectors, metric)
        dual = apply(p, metric)
        check(all(dot(dual, u) == 0 for u in vectors), "正交化")
        vectors.append(p)
        lengths.append(dot(dual, p))
    check(min(lengths) > 0, "秩不满")
    return vectors, lengths


def parameters(m):
    L = (2*m-1).bit_length()
    s = 8*L**2
    Q = 4096*(s+4)*m
    return s, Q


def source(n, Q, cut, mode):
    # cut 是已经选取的基向量个数。cut=n 表示全部平方长均通过。
    # 行用 (重数, 行向量) 给出。原整坐标中对偶格的基由 P 的各行给出。
    P = identity(n)
    for i in range(n-1):
        P[i][i+1] = (-1)**i*(i+2)
    if n >= 3:
        P[0] = add(P[0], scale(-3, P[-1]))
        P[-1] = add(P[-1], scale(2, P[1]))
    check(abs(determinant(P)) == 1, "基变换非幺模")
    D = identity(n)
    rows = []
    weights = [F(0)]*n

    def put(c, v):
        check(c > 0, "重数")
        rows.append((c, integral(apply(v, P))))

    if cut == n:
        for j in range(n):
            if j:
                D[j][j-1] = F(-1, 2)
            put(Q//4, scale(2, D[j]))
            weights[j] = F(Q)
    elif cut == 0:
        for j in range(n):
            if j:
                D[j][j-1] = (-1)**j
            put(Q-1, D[j])
            weights[j] = F(Q-1)
    else:
        # 2B_j 和 3B_j 都在，B_j 自己不列为输入。残行格由它们的差生成。
        for j in range(cut):
            if j:
                D[j][j-1] = F(1, 3)
            if j == 0 and mode == "drop":
                continue
            b = scale(6, D[j])
            put((2**20-36)//4, scale(2, b))
            put(4, scale(3, b))
            weights[j] = F(36*2**20)
        D[cut][0] = F(1, 2)
        offset = F(15 if mode == "drop" else 1, 2)
        count = 2 if mode == "heavy" else Q-2
        for sign in (-1, 1):
            v = D[cut][:]
            v[0] += sign*offset
            put(count//2, v)
        if mode == "heavy":
            put((Q-4)//4, scale(2, D[cut]))
        weights[cut] = F(Q-2)
        weights[0] += count*offset**2
        for j in range(cut+1, n):
            D[j][j-1] = (-1)**j
            put(Q-2, D[j])
            weights[j] = F(Q-2)
    check(all(weights[j-1] >= weights[j] > 0 for j in range(1, n)), "长度顺序")
    return rows, P, D, weights


def certify_basis(n, G, P, D, weights):
    # V=DP 为正交行基。qP 在 V 中有坐标 q D^{-1}，末非零项不变。
    V = matmul(D, P)
    metric = inverse(G)
    check(gram(list(zip(weights, V, strict=True)), n) == G, "原表示的加权正交展开")
    check(matmul(matmul(V, metric), tr(V)) == diag([1/w for w in weights]), "正交分解")
    ortho, lengths = gs(P, metric)
    check(ortho == V and lengths == [1/w for w in weights], "逐投影最短基")
    primal = tr(inverse(P))[::-1]
    _, h2 = gs(primal, G)
    check(h2 == weights[::-1], "逆序对偶基")
    Dinv = inverse(D)
    check(all(Dinv[j][j] == 1 and not any(Dinv[j][j+1:]) for j in range(n)),
          "下单位三角")
    # 一般最短性由三角形状及正交长度顺序给出。另抽查一个有限盒。
    tested = 0
    for v in product((-1, 0, 1), repeat=n):
        if not any(v):
            continue
        q = apply(v, Dinv)
        last = max(j for j, x in enumerate(v) if x)
        check(q[last] == v[last] and not any(q[last+1:]), "末非零坐标")
        value = F(0)
        for j in range(last, -1, -1):
            value += q[j]**2*lengths[j]
            check(value >= lengths[j], "投影后的最短长下界")
            tested += 1
    return V, metric, lengths, tested


def rebuild(rest, V, n, cut, mode):
    active = list(range(int(mode == "drop"), cut))
    basis = [integral(scale(6, V[j])) for j in active]
    rank = len(basis)
    coords = []
    Vinv = inverse(V)
    for count, row in rest:
        q = apply(row, Vinv)
        u = integral([q[j]/6 for j in active])
        check(apply(u, basis) == row, "整行格坐标还原")
        coords.append((count, u))
    available = [v for _, v in rest]
    for b in basis:
        check(scale(2, b) in available and scale(3, b) in available and b not in available,
              "行格基由 3B−2B 生成")
    index = saturation_index(basis, n)
    check(index >= 2**rank and rank <= cut, "非饱和格指数或剩余秩")
    small_gram = gram(coords, rank)
    check(small_gram == diag([2**20]*rank), "自身基的 Gram")
    compressed = [(1, scale(2**10, b)) for b in basis]
    check(gram(compressed, n) == gram(rest, n), "整行格回乘")
    return compressed, basis, index


def experiment(n, m, cut, mode):
    check(1 <= n <= m and 0 <= cut <= n, "维数")
    s, Q = parameters(m)
    tau = F(1, Q)
    rows, P, D, weights = source(n, Q, cut, mode)
    G = gram(rows, n)
    V, metric, lengths, tested = certify_basis(n, G, P, D, weights)
    first = next((j for j, length in enumerate(lengths) if length > tau), n)
    check(first == cut, "首次超出阈值的投影层")
    Vinv = inverse(V)
    transformed = [(c, apply(row, Vinv)) for c, row in rows]
    # 欧氏坐标还需逐列除以 sqrt(weights[j])。此处清去根号验证 Parseval。
    check(gram(transformed, n) == diag(weights), "全空间 Parseval")
    result = dict(n=n, m=m, s=s, Q=Q, mode=mode, first_large=first+1 if first < n else None,
                  gram=G, input=rows, input_rows=sum(c for c, _ in rows),
                  dual_basis=P, a_squared=list(map(str, lengths)), box_tests=tested)
    if first == n:
        check(all(a == tau for a in lengths) and min(weights) >= Q, "阈值等号")
        check((s+4)*n <= n*Q, "短基分支行数")
        result["reversed_squared_GS"] = list(map(str, weights[::-1]))
        return result

    kept, rest = [], []
    projected = []
    energy, wrong_energy = F(0), F(0)
    mixed, fractional = 0, 0
    Pinv = inverse(P)
    for c, row in rows:
        proj = perpendicular(row, V[:cut], metric)
        check(all(dot(apply(proj, metric), p) == 0 for p in P[:cut]), "投影正交性")
        a = apply(row, Vinv)
        check(proj == apply([0]*cut+a[cut:], V), "投影坐标")
        value = dot(apply(proj, metric), proj)
        energy += c*value
        projected.append((c, a[cut:]))
        # 负对照，直接在非正交 P 基中截去前几项一般不保迹。
        wrong = apply([0]*cut+apply(row, Pinv)[cut:], P)
        wrong_energy += c*dot(apply(wrong, metric), wrong)
        if any(proj):
            check(value >= lengths[cut] > tau, "单行计费")
            kept.append((c, row))
            if proj != row:
                mixed += c
            if any(v.denominator > 1 for v in proj):
                fractional += c
        else:
            rest.append((c, row))
    check(energy == n-cut and gram(projected, n-cut) == diag(weights[cut:]),
          "投影 Parseval 及其迹")
    count = sum(c for c, _ in kept)
    check(count*lengths[cut] <= n-cut and count < (n-cut)*Q, "计数")
    if cut:
        check(mixed >= fractional > 0 and wrong_energy > energy, "非正交截取的反差")
    if mode != "heavy":
        check(count*lengths[cut] == n-cut, "按实际最短长计数取等")
    else:
        check(count*lengths[cut] < n-cut, "严格计数上界")
    compressed, basis, index = rebuild(rest, V, n, cut, mode)
    rank = len(basis)
    check(rank == cut-int(mode == "drop"), "剩余秩")
    check(count+rank*Q <= n*Q and gram(kept+compressed, n) == G, "总计费与原 Gram 恢复")
    result.update(projection_trace=str(energy), coordinate_cut_trace=str(wrong_energy),
                  kept_rows=count, mixed_rows=mixed, fractional_projected_rows=fractional,
                  strict_count_bound=(n-cut)*Q, remaining_rank=rank, own_basis=basis,
                  saturation_index=index, replaced_rows=compressed, dimension_budget=count+rank*Q)
    return result


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    records = [experiment(n, n, cut, "boundary" if cut == n else "tight")
               for n in range(1, 7) for cut in range(n+1)]
    records += [experiment(n, m, cut, mode) for n, m, cut, mode in (
        (3, 5, 1, "heavy"), (5, 7, 3, "heavy"), (6, 6, 5, "heavy"),
        (4, 4, 2, "drop"), (5, 6, 3, "drop"), (7, 8, 5, "drop"))]
    charged = [case for case in records if case["first_large"] is not None]
    summary = dict(cases=len(records), charged=len(charged),
                   late_trigger=sum(case["first_large"] > 1 for case in charged),
                   nonsaturated=sum(case["saturation_index"] > 1 for case in charged),
                   rank_drop=sum(case["remaining_rank"] < case["first_large"]-1 for case in charged),
                   box_tests=sum(case["box_tests"] for case in records))
    src = Path(__file__)
    data = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                scope="有理正交投影、整数行格回乘和维数计费的有限记录。阈值等号分支只核验基长。行以重数表示。",
                summary=summary, cases=records)
    raw = (json.dumps(data, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    output = src.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == raw, "脚本散列或报告字节不一致")
    else:
        output.write_bytes(raw)
    print(data["status"], data["script_sha256"], summary)


if __name__ == "__main__":
    main()
