"""全实同余见证的有限算术检查。仅使用 Python 3.10+ 标准库。"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def det(a, b, c):
    x, y, z = a
    r, s, t = b
    h, i, j = c
    return x*(s*j-t*i) - y*(r*j-t*h) + z*(r*i-s*h)


def combine(m, x, n, y):
    return tuple(m*a+n*b for a, b in zip(x, y))


def psd(row):
    u, v, f = row
    return min(u, f) >= 0 and u*f >= v*v


def poly(row, t):
    u, v, f = row
    return 4*u+4*t*v+t*t*f


def small_determinants():
    signed = list(product((-1, 1), repeat=3))
    bound = max(abs(det(*rows)) for rows in combinations(signed, 3))
    check(bound == 4, "一般立方体顶点")
    M = 4
    positive = [row for row in product(range(M+1), range(-M, M+1), range(M+1))
                if psd(row) and any(row)]
    positive.sort(key=lambda r: F(r[0]-r[2], r[0]+r[2]))
    count = maximum = 0
    for a, b, c in combinations(positive, 3):
        size = abs(det(a, b, c))
        estimate = (b[0]+b[2])*abs(a[0]*c[2]-c[0]*a[2])
        check(size <= estimate <= 2*M**3, "半正定三行行列式")
        maximum = max(maximum, size)
        count += 1
    check(maximum == 2*M**3, "达到常数二")
    # 把双同余格的行变换到原坐标，再测行列式上的两个模数。
    tests = 0
    for A, d in [(12, 3), (35, 5), (63, 9), (37, 1)]:
        for t in range(-4, 5):
            rows = []
            for x, y, f in product((-1, 0, 1), repeat=3):
                v = d*y-t*f
                u = A*x-2*t*v-t*t*f
                rows.append((u, v, f))
            for triple in combinations(rows, 3):
                check(det(*triple) % (A*d) == 0, "双同余整除")
                tests += 1
    return dict(signed_corner_max=bound, M=M, nonzero_psd_rows=len(positive),
                psd_triples=count, psd_max=maximum, double_modulus_triples=tests)


def constants():
    lower = (F(2, 5)+F(4, 5)*F(6, 7)+F(3, 5)*F(1, 2), 2-F(4, 5)*F(3, 4))
    check(min(lower) > F(11, 8), "两个极小点的有理下界")
    second = min(F(11, 8)-F(1, 4), F(3, 4)*F(11, 8))
    third = F(3, 4)*second
    check(second == F(33, 32) and third == F(99, 128) and 3/third < 4,
          "归一迹格的投影常数")
    # θ^3+θ^2-2θ-1 的幂和。取整基 1,θ,θ²。
    sums = [3, -1, 5]
    for j in (3, 4):
        sums.append(-sums[j-1]+2*sums[j-2]+sums[j-3])
    matrix = [sums[i:i+3] for i in range(3)]
    check(det(*matrix) == 49, "三次多项式判别式")
    heights = [F(1), F(sums[2], 3)-F(sums[1], 3)**2]
    heights.append(F(49, 27)/prod(heights))
    check(heights == [1, F(14, 9), F(7, 6)], "秩三正交长度平方")
    for x, y in product(range(-8, 9), repeat=2):
        raw = F(x*x*sums[2]+2*x*y*sums[3]+y*y*sums[4], 3)
        proj = raw-F(x*sums[1]+y*sums[2], 3)**2
        check(proj == F(14, 9)*(x*x-x*y+y*y), "投影格二次型")
        check((x, y) == (0, 0) or proj >= heights[1], "有限投影最短检验")
    return dict(trace_lower=[str(x) for x in lower], second_squared=str(second),
                third_squared=str(third), squared_length_factor=str(3/third),
                cubic_orthogonal_squares=[str(x) for x in heights])


def covering():
    count = 0
    for c0, s0 in product(range(33), range(64, 321)):
        c, s = F(c0, 64), F(s0, 64)
        gap = 2*(s-c*c)**2-s*(1+s-2*c)
        check(gap == s*(s-1+2*c-4*c*c)+2*c**4 >= 0, "平面覆盖余量")
        check((gap == 0) == (s == 1 and c == 0), "覆盖等号")
        count += 1
    check(F(1, 2)/F(9, 8) == F(2, 3)**2, "覆盖参数")
    return dict(rational_reduced_bases=count, covariance_threshold="9/8")


def quadratic():
    # x+sqrt(2)y 的两个实像是 x±sqrt(2)y。
    x, y = (45, 0, 47), (22, 10, -23)
    M, L, t = 90, 5126761, 2061608
    check(L > 2*M**3 and poly(x, t) % L == poly(y, t) % L == 0, "二次域同余")
    check(not psd(y), "末坐标不半正定")
    for sign in (-1, 1):
        row = combine(2, x, sign*3, y)
        check(psd(row) and max(map(abs, row)) <= 2*M, "二次域区间端点")
    check(2 < F(3, 2)**2 and psd(x), "二次域凸组合")
    return dict(M=M, L=L, t=t, rows=[x, y], projected_psd=False, convex_witness=x)


def cubic():
    # θ 的三个实根分别落在 (-2,-1), (-1,0), (1,2)。
    def polynomial(z):
        return z**3+z*z-2*z-1

    intervals = [(-2, -1), (-1, 0), (1, 2)]
    for a, b in intervals:
        check(polynomial(a)*polynomial(b) < 0, "三个相离实根区间")
    # (4,0) 的重心坐标为 (1+1/θ)/p'(θ)，逐根使用区间符号。
    numerator_signs = [1, -1, 1]
    for i, (a, b) in enumerate(intervals):
        sign = 1 if b <= -1 or a >= 1 else -1
        check(sign == numerator_signs[i] == (-1)**(2-i), "重心坐标为正")
    x, y = (2000, 0, 2001), (901, 401, -955)
    M, L, t = 14871, 16359736243801, 13790400460681
    check(L > 2*M**3 and L % 2 == 1 and t % 2 == 1, "三次域尺度")
    check(poly(x, t) % L == poly(y, t) % L == 0, "三次域同余")
    # (4+θ)x+(θ²-1)y。γ=(θ²-1)/(4+θ) 满足 |γ|<3/2。
    check(6*max(map(abs, x))+3*max(map(abs, y)) == M, "共轭高度")
    for sign in (-1, 1):
        check(psd(combine(2, x, sign*3, y)), "半正定区间端点")
    witness = combine(4, x, 0, y)
    check(psd(witness) and max(witness) <= M and poly(witness, t) % L == 0,
          "凸包中的整数解")
    return dict(M=M, L=L, t=t, rows=[x, y], convex_witness=witness,
                root_intervals=intervals)


def boundaries():
    # 非饱和格的失败。
    check(poly((7, 0, 0), 1) % 7 == 0 and poly((1, 0, 0), 1) % 7 != 0, "饱和")
    tests = 0
    for m in range(1, 5):
        M, L = m*m, 4*(m+1)**6+1
        t = L-2*m
        check(poly((M, m, 1), t) % L == 0, "原高度")
        for row in product(range(M), range(1-M, M), range(M)):
            if psd(row) and any(row):
                check(poly(row, t) % L != 0, "排除更小的半正定整数解")
                tests += 1
    # 附加半步条件。取 b=5*13，模 L 和模 b 都选负一的平方根。
    b, L = 5*13, 2**16+1
    check(L > 8*b*b and gcd(L, b) == 1, "附加半步尺度")
    r = next(k for k in range(b) if (k*k+1) % b == 0)
    t = 2*(r+b*((256-r)*pow(b, -1, L) % L))+b*L
    check(t % 2 == 1 and (t*t+4) % (b*L) == 0 and gcd(t, b) == 1, "清除二分母")
    # 若 |U|,|V|,|F|<b，可先枚举 F,V，模 L 的 U 至多一个。
    beta_bound = F((5+3)*(13+4), 4)
    check(3**2 > 5 and 4**2 > 13 and beta_bound < b, "半步见证上界")
    initial = final = 0
    for f, v in product(range(1-b, b), repeat=2):
        u = (f-t*v+L//2) % L-L//2
        if abs(u) >= b or not any((u, v, f)):
            continue
        initial += 1
        check(u == f and v == 0, "整数解的形状")
        final += int((2*v+t*f) % b == 0)
    check(initial == 2*(b-1) and not final, "线性同余的额外成本")
    return dict(sharpness_competitors=tests, half_step=dict(b=b, L=L,
                t=t, upper=str(beta_bound), short_before=initial, short_after=final))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限恒等式、判别式与数域算例。未验证全部数域或筛选定理。",
                  constants=constants(), determinants=small_determinants(),
                  covering=covering(), quadratic=quadratic(), cubic=cubic(),
                  boundaries=boundaries())
    data = (json.dumps(report, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == data, "核验记录或脚本摘要不同")
    else:
        output.write_bytes(data)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
