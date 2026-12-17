"""三个素数与连续 16385 个平移位置的整数证书。Python 3.10+。"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from pathlib import Path
import json


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def proth(k, exponent, base):
    n = (k << exponent) + 1
    check(k > 0 and k % 2 and k < 2**exponent, "二幂分解")
    check(pow(base, (n-1)//2, n) == n-1, "二幂阶证书")
    return dict(n=n, k=k, exponent=exponent, base=base)


def lucas(n, base, factors, known):
    check(all(p in known and e >= 1 for p, e in factors), "先验素数")
    check(prod(p**e for p, e in factors) == n-1, "完整分解")
    check(pow(base, n-1, n) == 1, "整阶幂")
    residues = []
    for p, e in factors:
        r = pow(base, (n-1)//p, n)
        check(gcd(r-1, n) == 1, "每一真因子的阶排除")
        residues.append(dict(prime=p, exponent=e, residue=r))
    return dict(n=n, base=base, factors=residues)


def data():
    small = [proth(57, 96, 5), proth(665599, 110, 3)]
    b, L = [row["n"] for row in small]
    D = b*L
    m = 2**21
    Q = 32*D+1
    J = (Q << 37)+1
    large = [lucas(Q, 3, ((2, 5), (b, 1), (L, 1)), {2, b, L}),
             lucas(J, 3, ((2, 37), (Q, 1)), {2, Q})]
    check(1 < b < L < J and all(x % 4 == 1 for x in (b, L, J)), "三个素数")
    check(L > 10**8*b and J*10**18 < b*D, "两个有理比值")
    check(L**3 < b**4 and J**5 < D**6, "旧指数对照")
    w = D*J
    center = m*D
    check(J == m*m*D+2**37+1, "特殊中心")
    t0 = center+32769
    check((t0-1)**2 < w < t0*t0 and t0 % 2, "根式所在区间")

    rows = ((1, 1), (2, 3), (3, 4))
    check(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0] == 1, "幺模变换")
    check(rows[2] == tuple(x+y for x, y in zip(*rows[:2])), "第三行")
    G = []
    for mask in range(8):
        G.append(tuple(sum(x*x if j == 0 else x*y if j == 1 else y*y
                           for i, (x, y) in enumerate(rows) if (mask >> i) & 1)
                       for j in range(3)))
    N = max(max(g) for g in G)
    B = 4097
    check(N == 26 and w > (6*B)**2 and J > D*(18*N*B)**2, "主方向界")
    check(all(all(x < y for x, y in zip(first, second))
              for first, second in combinations(G, 2)), "子集严格次序")

    # 根式系数均按基 1, sqrt(w) 记录。格检验使用原稿第六节的欧氏界。
    radius = 8192
    first_delta, last_delta = 32769-2*radius, 32769+2*radius
    giant = 2**22+32769
    check(giant**2+1 < b, "更大区间的短向量界")
    totals = dict(positions=0, subsets=0, subset_pairs=0, old_tests=0)
    sample = []
    for j in range(-radius, radius+1):
        t = t0+2*j
        delta = t-center
        check(t > 4*B and (t-4*B)**2 < w < (t+4*B)**2, "偏移界")
        check(t % 2 and (t*t-w) % 4 == 0 and t-delta == m*D, "整性和消分母")
        check(first_delta <= delta <= last_delta and delta*delta > 64*N, "反投影界")
        check(4*N*(2+delta)**2 < b < L, "短列界")
        u, v, f = delta*delta, -delta, 1
        check(u*f == v*v and u+2*t*v+t*t*f == center**2 and v+t*f == center,
              "秩一见证恒等式")
        for d0, order in ((1, 1), (b, 2)):
            M = 16*N*order*b
            check((u+2*t*v+t*t*f) % D == (v+t*f) % d0 == 0, "旧双同余")
            check(0 < u*u+v*v+f*f < (3*M)**2, "旧短向量")
            totals["old_tests"] += 1
        sums = []
        for mask, (xx, xz, zz) in enumerate(G):
            short_norm = 4*xx + 4*delta*xz + delta*delta*zz
            check(short_norm <= N*(2+delta)**2, "短列平方范数")
            coeffs = (4*xx+4*t*xz+(t*t+w)*zz, 4*xz+2*t*zz)
            # 各行 2(x + y(t+sqrt(w))/2) 的平方直接相加。
            expected = [0, 0]
            for i, (x, y) in enumerate(rows):
                if (mask >> i) & 1:
                    z = 2*x+y*t
                    expected[0] += z*z+w*y*y
                    expected[1] += 2*z*y
            check(coeffs == tuple(expected), "两种平方和展开")
            sums.append(coeffs)
            totals["subsets"] += 1
        for first, second in combinations(sums, 2):
            check(first[0] < second[0] and first[1] < second[1], "坐标和迹分离")
            totals["subset_pairs"] += 1
        if j in (-radius, 0, radius):
            sample.append(dict(j=j, t=t, delta=delta, short_bound=4*N*(delta+2)**2,
                               old_vector=[u, v, f], four_times_full_sum=sums[-1]))
        totals["positions"] += 1

    return dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                scope="三个指定素数、整数不等式、旧短向量和子集坐标。未枚举全塔竞争者，未验证无限族。",
                proth=small, lucas=large, primes=[b, L, J], D=D, w=w, Q=Q,
                m=m, center=center, first_odd_above_root=t0, radius=radius,
                N=N, B=B, lower_bound_on_J_over_D=(18*N*B)**2,
                max_short_bound=4*N*(last_delta+2)**2, min_delta_square=first_delta**2,
                old_large_window_vector_bound=giant**2+1, input_rows=rows, subset_grams=G,
                counts=totals, samples=sample)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = data()
    path = Path(__file__).with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录与源码散列不匹配")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"], report["counts"])


if __name__ == "__main__":
    main()
