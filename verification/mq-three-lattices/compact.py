"""固定多个二维格的有限核验。仅使用 Python 3.10 标准库。"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import json


def check(ok, reason):
    if not ok:
        raise AssertionError(reason)


def poly_mul(a, b):
    c = Counter()
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            c[i+k, j+l] += x*y
    return {k: x for k, x in c.items() if x}


def elimination(a, b, d, sign):
    # F=((ax+b)^2-d)^2。字典下标为 (t 次数, 目标坐标次数)。
    coeff = [b*b-d, 2*a*b, a*a]
    F = poly_mul({(0, i): x for i, x in enumerate(coeff)},
                 {(0, i): x for i, x in enumerate(coeff)})
    derivative = [i*F.get((0, i), 0) for i in range(1, 5)]
    matrix = [[Counter() for _ in range(5)] for _ in range(5)]
    for i in range(5):
        matrix[i][i][10, 1] += 6**5
    for i in range(4):
        matrix[i][i+1][10, 0] -= 6**5
    # 末行代入一次 (5)，再乘四次 6t² 补齐轮数。
    for j, value in enumerate(derivative):
        matrix[4][j][8, 0] += value*6**4
    matrix[4][0][9, 0] += sign*6**4
    det = Counter()
    for perm in permutations(range(5)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(5), 2))
        term = {(0, 0): (-1)**inversions}
        for i, j in enumerate(perm):
            term = poly_mul(term, matrix[i][j])
        det.update(term)
    det = {k: x for k, x in det.items() if x}
    degree = min(i for i, j in det)
    low = [det.get((degree, j), 0) for j in range(6)]
    check(degree == 48 and low[:4] == [6**24*x for x in derivative] and
          not any(low[4:]), "最低扰动次数及导数")
    # 以 (ay+b)^2=d 精确约化，同时覆盖两个极值。
    remainder = list(map(Fraction, low))
    for k in range(5, 1, -1):
        factor = remainder[k]/coeff[2]
        for j in range(3):
            remainder[k-2+j] -= factor*coeff[j]
    check(not any(remainder), "极值代入")
    A = max(2, sum(map(abs, F.values())))
    check(sum(map(abs, det.values())) <= (24*5*A)**25, "行列式系数界")
    return dict(parameters=[a, b, d, sign], lowest_t=degree,
                divided_coefficients=derivative)


def coupled():
    # F=(x+2y-c)^2+(y^2-d)^2。取 t=2 的已知临界点 (x,1)。
    checks = high = 0
    for x, sign in product((-1, 0), (-1, 1)):
        y = 1
        error = -sign-12*x**5
        c, d = x+2*y-error, 7+error
        replacements = [{(1, 0): -2, (0, 1): -4, (0, 0): 2*c-2*sign},
                        {(1, 0): -4, (0, 1): 4*d-8, (0, 0): 4*c, (0, 3): -4}]
        check(d > 0 and 24*x**5 == -2*error-2*sign and
              24*y**5 == -4*error-4*y*(y*y-d), "梯度等式")
        for i, j in product(range(5), repeat=2):
            poly = {(i+1, j): 1}
            for _ in range(9):
                out = Counter()
                for (u, v), z in poly.items():
                    if max(u, v) < 5:
                        out[u, v] += 24*z
                    else:
                        choice = int(u < 5)
                        for (a, b), h in replacements[choice].items():
                            out[u+a-5*(1-choice), v+b-5*choice] += z*h
                        high += 1
                poly = {k: z for k, z in out.items() if z}
            check(all(max(key) < 5 for key in poly), "逐坐标次数")
            check(sum(z*x**u*y**v for (u, v), z in poly.items()) ==
                  24**9*x**(i+1)*y**j, "多元降次取值")
            checks += 1
    return dict(rows=checks, substitutions=high)


def cramer():
    # 行为 u±sqrt(2)v。行列式等于相应整数子式乘 -2sqrt(2)。
    trials = mixed = 0
    for u, v in product(product(range(-2, 3), repeat=3), repeat=2):
        D = u[0]*v[1]-u[1]*v[0]
        if not D:
            continue
        a = Fraction(u[2]*v[1]-u[1]*v[2], D)
        b = Fraction(u[0]*v[2]-u[2]*v[0], D)
        d = lcm(a.denominator, b.denominator)
        check(all(a*z[0]+b*z[1] == z[2] for z in (u, v)), "共轭坐标方程")
        check(D % d == 0 and max(d, abs(d*a), abs(d*b)) <= 8, "清共同分母")
        trials += 1
        mixed += a.denominator != b.denominator
    return dict(independent=trials, unequal_denominators=mixed)


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def determinant(x, y):
    return x[0]*y[1]-x[1]*y[0]


def reduce_basis(T, residue):
    x, y = (T, 0), (-residue % T, 1)
    while True:
        if dot(y, y) < dot(x, x):
            x, y = y, (-x[0], -x[1])
        if 2*abs(dot(x, y)) <= dot(x, x):
            return x, y
        n = round(Fraction(dot(x, y), dot(x, x)))
        y = y[0]-n*x[0], y[1]-n*x[1]


def congruence(x, y, C):
    a, b, c = C
    return tuple(a*x[i]*x[j]+b*(x[i]*y[j]+x[j]*y[i])+c*y[i]*y[j]
                 for i, j in ((0, 0), (0, 1), (1, 1)))


def bases():
    cases = moves = horizontal = 0
    matrices = [(1, 1, 1), (2, -1, 3), (4, 6, 9), (0, 0, 1)]
    for T in range(1, 100, 2):
        for t in range(2*T):
            s = t*pow(2, -1, T) % T
            x, y = reduce_basis(T, s)
            check(determinant(x, y) == T and all((2*u+t*v) % T == 0
                  for u, v in (x, y)), "正向基")
            shortest = min([T*T]+[v*v+min(s*v % T, -s*v % T)**2
                                 for v in range(1, T+1)])
            check(shortest == dot(x, x), "最短向量与逐纵坐标枚举")
            # 未除 sqrt(T) 的基上检验算子范数的充分界及水平有理方向。
            check((dot(x, x)+dot(y, y))*min(shortest, T) <= 16*T*T, "基界")
            u, v = y[1], -x[1]
            check(gcd(u, v) == 1 and (u*x[0]+v*y[0], u*x[1]+v*y[1]) ==
                  (T, 0), "本原水平向量")
            horizontal += bool(u and v)
            for k in (-11, -1, 2, 7):
                x1 = (x[0]-k*x[1], x[1])
                y1 = (y[0]-k*y[1], y[1])
                p, q = reduce_basis(T, (s+k) % T)
                coords = []
                for z in (x1, y1):
                    a, b = determinant(z, q), determinant(p, z)
                    check(a % T == b % T == 0, "平移换基整系数")
                    coords.append((a//T, b//T))
                check(determinant(*coords) == 1, "换基幺模")
                for C in matrices:
                    transformed = congruence(*coords, C)
                    check(congruence(p, q, transformed) == congruence(x1, y1, C),
                          "半正定型合同换基")
                    moves += 1
            cases += 1
    return dict(bases=cases, nonaxis_horizontal_preimages=horizontal,
                translated_forms=moves)


def multi():
    # 给三个勾股型基一个公共 s₀。C_j=(a_j+b_j sqrt(2))I，总和为 X。
    pairs = [(1, 2), (2, 3), (1, 4)]
    T = [x*x+y*y for x, y in pairs]
    s = next(s for s in range(prod(T)) if all((x+s*y) % q == 0
             for (x, y), q in zip(pairs, T)))
    for (x, y), q in zip(pairs, T):
        check((-y+s*x) % q == 0 and congruence((x, y), (-y, x), (1, 0, 1)) ==
              (q, 0, q), "正交基与共同中心")
    checks = 0
    for k, b in product(range(-10, 11), (-2, -1, 1, 2)):
        c = [(3, b), (3, -b), (1, 0)]
        check(all(x*x > 2*y*y and x > 0 for x, y in c), "两共轭均正定")
        check(sum(x for x, y in c) == 7 and sum(y for x, y in c) == 0, "常项与共轭")
        H = (7*(1+k*k), -7*k, 7)
        check(congruence((1, 0), (k, 1), H) == (7, 0, 7) and H[0] <= 707,
              "三格共同可行见证")
        checks += 1
    return dict(moduli=T, center=s, witnesses=checks)


def windows():
    records = []
    for T in (35, 101, 225, 729, 1009, 1729):
        for L, start in ((isqrt(4*T)+1, 0), (T, -T//3)):
            check(L*L >= 4*T, "长窗口")
            lengths = [dot(x, x) for x, y in
                       (reduce_basis(T, k % T) for k in range(start, start+L))]
            counts = []
            for R in (4, 8, 16, 32):
                short = sum(a*R*R < T for a in lengths)
                check(R*short <= 4*L, "短起点计数")
                counts.append(short)
            records.append(dict(T=T, L=L, start=start, short=counts))
    # 逐个子集验证一层没有后续点的起点总数。区间外不放点。
    trials = 0
    for A, R, L in ((1, 4, 12), (2, 4, 13), (3, 5, 15), (2, 8, 16)):
        W = A*R
        for mask in range(1 << L):
            count = sum((mask >> i) & 1 and not
                        ((mask >> (i+A)) & ((1 << (W-A+1))-1)) for i in range(L))
            check(count <= ((L+W-1)//W)*A and R*count <= 2*L, "空区间起点计数")
            trials += 1
    return dict(long_intervals=records, R=[4, 8, 16, 32], subsets=trials)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限消元、格变换与区间计数。未检验任意次数代数整数上的全称结论。",
                  eliminations=[elimination(a, b, d, sign)
                                for a, b, d in [(1, 0, 2), (2, -1, 5), (5, 4, 0), (3, 2, 1)]
                                for sign in (-1, 1)],
                  coupled=coupled(), cramer=cramer(), bases=bases(), multi=multi(),
                  windows=windows())
    path = script.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
