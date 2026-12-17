"""两近素数、三行与两个精确偏移区间。Python 3.10+ 标准库。"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def trial(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def prime(n, d, b):
    # 对每个素因子 r，底 b 的阶同时是 2^96 和 d 的倍数。
    F = (2**96)*d
    check(trial(d) and d % 2 == 1 and (n-1) % F == 0 and F*F > n, "整除与大小")
    u, v = pow(b, (n-1)//2, n), pow(b, (n-1)//d, n)
    check(u == n-1 and gcd(v-1, n) == 1, "阶的局部下界")
    return dict(n=n, d=d, base=b, F=F, half_power=u, d_power=v, gcd=gcd(v-1, n))


X = (0, 1, 1)
Z = (1, 3, 4)


def pair(p, q, exhaustive):
    h, s = (p+q)//2, (q-p)//4
    check(p % 8 == q % 8 and p % 4 == 1 and s >= 8 and p > 65536*s*s, "素对条件")
    check(h % 4 == 1 and s % 2 == 0 and h*h-p*q == 4*s*s, "中心恒等式")
    # theta_+ > p，theta_- = s²/theta_+ < 1。
    check(2+6*h <= 7*p and 2+6*(s+1) <= 7*s, "两支界")
    check(16*(14*s)**2 < p, "四倍系数差")
    check(7*(p+s) <= 8*p and 7*s+8 <= 8*s, "V 和 U")
    check(424*s < h, "正侧二倍差")
    check(h > 104*s+29 and h > 2*(52*s*s+14*s+2), "额外表示及迹")
    check(X[0]*Z[1]-Z[0]*X[1] == -1 and X[0]+X[1] == X[2]
          and Z[0]+Z[1] == Z[2], "输入行的幺模变换")
    check(sum((4*x-z)**2 for x, z in zip(X, Z)) == 2, "四分之一平移")

    # 一对整数表示 a+b theta，theta² = h theta - s²。
    def square(a, b):
        return a*a-s*s*b*b, 2*a*b+h*b*b

    def sums(rows):
        return [tuple(sum(row[j] for i, row in enumerate(rows) if mask >> i & 1)
                      for j in range(2)) for mask in range(8)]

    grams = sums([(z*z, x*z) for x, z in zip(X, Z)])
    check(grams[-1] == (26, 7) and all(b[0] > a[0] for a, b in zip(grams, grams[1:])),
          "掩码次序")
    theta_sq = square(0, 1)
    # eta_+²+eta_-² = (theta²+theta)/2，eta_±=(theta±sqrt(theta))/2。
    eta_sq = (-s*s//2, (h+1)//2)
    check((2*eta_sq[0], 2*eta_sq[1]-1) == theta_sq, "两个半和的平方")

    branches = []
    for sign in (1, -1):
        # sign=1 时 m=-k，sign=-1 时 m=h+k。
        low = int(sign == 1)
        high = (isqrt(13*s*s-4)+7*sign)//26
        check(low <= high < s, "唯一段非空")

        def gap(m):
            return s*s-2*(26*m*m-14*sign*m+2)

        check(gap(high) > 0 >= gap(high+1), "严格端点")
        points = {-2*s, -1, 0, 1, high-1, high, high+1, high+2, s-1, s, s+1, h//2}
        if exhaustive:
            points.update(range(s+1))
        types = dict(unique=0, negative_m=0, zero_plus=0, full=0, first=0)
        for m in sorted(points):
            k = -m if sign == 1 else m-h
            check(sign*(h+2*k) == h-2*m > 0, "共轭分支")
            old = sums([square(x+k*z, z) for x, z in zip(X, Z)])
            now = sums([square(sign*x-m*z, z) for x, z in zip(X, Z)])
            check(now == (old if sign == 1 else [(a+h*b, -b) for a, b in old]),
                  "八个原子集与共轭")
            check((26*m-7*sign)**2+13*gap(m) == 13*s*s-3, "配方")
            if low <= m <= high:
                check(gap(m) > 0 and -4*m+sign <= -1, "消去 C 的符号")
                check(all(2*a+h*b < 2*c+h*d and b < d
                          for (a, b), (c, d) in zip(now, now[1:])), "迹和根式坐标")
                types["unique"] += 1
            elif m < 0:
                a, b = square(m, 1)
                check(now[1] == (a, b-4*m) and -4*m >= 4, "正偏移的额外表示")
                types["negative_m"] += 1
            elif m == 0:
                a, b = square(1, -4)
                check(sign == 1 and now[4] == (a, b+16), "零偏移的额外表示")
                types["zero_plus"] += 1
            elif m < s:
                units = 26*m*m-14*sign*m+2-s*s//2
                radicals = (h-1)//2+14*sign-52*m
                check(units >= 0 and radicals > 0, "临界额外表示的重数")
                check(now[7] == (25*theta_sq[0]+eta_sq[0]+units,
                                 25*theta_sq[1]+eta_sq[1]+radicals), "全三行的额外表示")
                types["full"] += 1
            else:
                check(now[1] == (m*m-s*s, h-2*m) and m*m-s*s+h-2*m >= 2,
                      "远端首行的额外表示")
                types["first"] += 1
        bounds = [-high, -low] if sign == 1 else [low-h, high-h]
        branches.append(dict(sign=sign, m_interval=[low, high], k_interval=bounds,
                             k_count=high-low+1, gap_at_end=gap(high),
                             gap_after_end=gap(high+1), tested_m=len(points),
                             cases=types, tested_subset_conjugations=8*len(points)))
    return dict(p=p, q=q, s=s, h=h, w=p*q, branches=branches,
                total_positions=sum(x["k_count"] for x in branches))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    c = 324518553658426726783156129855071
    p, q = 1+c*2**96, 1+(c+1)*2**96
    P, Q = 67109573, 67109701
    check(trial(P) and trial(Q), "小素数试除")
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="精确素性证书、统一界、端点、共轭与额外表示。未穷举竞争表示或大素对的偏移。",
                  c=c, primes=[prime(p, 101, 5), prime(q, 103, 3)],
                  large=pair(p, q, False), small=pair(P, Q, True))
    path = script.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
