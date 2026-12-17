"""奇合数模二次同余的有限精确对照。仅用 Python 3.10 标准库。"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
import json


def check(ok, why):
    if not ok:
        raise AssertionError(why)


def prime_powers(a):
    out = {}
    for p in range(2, isqrt(a) + 1):
        while not a % p:
            out[p] = out.get(p, 0) + 1
            a //= p
    if a > 1:
        out[a] = 1
    return out


def frequencies(d, H=None):
    # 直接从各位置的线性同余生成非零 Fourier 项，计入重数。
    R = d // (4*H) if H else (d+1)//2
    if H:
        check(8*H < d <= H**3, "盒体积条件")
    def center(a):
        return (a+d//2) % d - d//2
    values = range(1-R, R)
    table = Counter()
    inv = pow(4, -1, d)
    for t in range(d):
        for x in values:
            y, z = center(t*x), center(inv*t*t*x)
            if abs(y) < R and abs(z) < R:
                table[x, y, z] += 1
    zero_mid = singular = large = nonzero = 0
    for x in values:
        g = gcd(x, d)
        q = d//g
        for y, z in product(values, repeat=2):
            disc = 4*x*z - y*y
            allowed = not (y % g or z % g or disc % (g*d))
            check(table[x, y, z] == (g if allowed else 0), "频率支撑及重数")
            if not allowed or x == 0:
                continue
            if not y:
                check(z == 0, "中坐标为零")
                zero_mid += 1
            if disc == 0:
                singular += 1
            else:
                nonzero += 1
                if H and q*q > H**5:
                    large += 1
                    n = disc // (g*d)
                    A = abs(x)//g
                    check(gcd(q, A) == 1 and ((y//g)**2 + n*q) % A == 0,
                          "大模数的二次根")
    return dict(d=d, H=H, R=R, checked=len(values)**3, support=len(table),
                middle_zero=zero_mid, determinant_zero=singular,
                determinant_nonzero=nonzero, large_q_nonzero=large)


def local_average():
    pairs = periods = 0
    for A in range(1, 181):
        roots = Counter((z*z) % A for z in range(A))
        tau = prod(e+1 for e in prime_powers(A).values())
        for q in (1, 3, 5, 11, 35, 81, 385):
            if gcd(A, q) != 1:
                continue
            check(sum(roots[-q*n % A] for n in range(A)) == A, "整周期真根")
            periods += 1
            for n in range(-2*A, 2*A+1):
                if not n:
                    continue
                count = roots[-q*n % A]
                check(count**2 <= 4*tau*tau*gcd(n, A), "含重复素因子的根数")
                pairs += 1
    return dict(periods=periods, nonzero_n=pairs)


def prefix(k):
    # Y 取前 k 枚素数之积，使余部确有至少十二枚素数。
    primes = [x for x in range(2, 400) if all(x % j for j in range(2, isqrt(x)+1))][:k]
    Y = prod(primes)
    u = 1
    for j, p in enumerate(primes):
        if (u*p)**6 > Y:
            break
        u *= p
    tail = len(primes)-j
    check(tail >= 12 and u**12 > Y and p**tail <= Y, "长余部的前缀")
    # 对整数指数 2 精确复核乘积展开，避免对实指数作浮点判断。
    expansion = {1: 1}
    for p in primes[:j]:
        expansion.update({r*p: c*(p*p-1) for r, c in expansion.items()})
    check(sum(expansion.values()) == u**2 and max(expansion)**6 <= Y, "乘积展开")
    return dict(primes=k, Y=Y, prefix=u, tail=tail, divisors=len(expansion))


def roots(L, primes, a, b, c):
    # CRT 逐枚合并全部真实根。各处分别处理零多项式、退化和重根。
    residues, d = [0], 1
    for p in primes:
        inv = pow(d, -1, p)
        local = [t for t in range(p) if not (4*a + 4*t*b + t*t*c) % p]
        if gcd(p, a, b, c) == 1:
            check(len(local) <= 2, "原始三元组")
        else:
            check(len(local) == p, "内容素数")
        residues = [r + d*((t-r)*inv % p) for r in residues for t in local]
        d *= p
    check(d == L and len(set(residues)) == len(residues), "中国剩余定理")
    return residues


def interval(L, H, start, T):
    factors = prime_powers(L)
    check(L % 2 and all(e == 1 for e in factors.values()), "奇平方自由模数")
    box = range(-H, H+1)
    stop = start+T
    inv = pow(4, -1, L)
    direct, lifted = Counter(), Counter()
    # 先给位置 t，再独立解关于 a 的同余。
    for t in range(start, stop+1):
        for b, c in product(box, repeat=2):
            first = (-t*b - inv*t*t*c + H) % L - H
            for a in range(first, H+1, L):
                if a or b or c:
                    direct[t] += 1
    contents, prefix_cases = Counter(), Counter()
    for a, b, c in product(box, repeat=3):
        if not (a or b or c):
            continue
        f = gcd(a, b, c, L)
        Q = L // f
        abc = a//f, b//f, c//f
        ps = [p for p in factors if Q % p == 0]
        rs = roots(Q, ps, *abc)
        d = 1
        for p in ps:
            if d*p > T:
                break
            d *= p
        hits = []
        for t in rs:
            first = start + (t-start) % Q
            hits.extend(range(first, stop+1, Q))
        check(len(hits) == len(set(hits)), "区间提升去重")
        lifted.update(hits)
        if hits:
            contents[f] += len(hits)
        cap = 2 if Q > T else 1+T//Q
        check(max(Counter(t % d for t in hits).values(), default=0) <= cap,
              "前缀模数的区间提升数")
        sub = d
        cost = 1
        for p in ps:
            if sub*f**3 <= H**3:
                break
            if sub % p == 0:
                check((d//sub)*H**3 < d*f**3, "最后删除前的乘积")
                sub //= p
                cost *= 2
        check(sub*f**3 <= H**3, "删去素因子后不超过体积")
        check(max(Counter(t % sub for t in hits).values(), default=0) <= cap*cost,
              "删素后的真实提升数")
        prefix_cases["short" if Q > T else "full"] += 1
    check(lifted == direct, "按位置计数和按内容提升的次数不符")
    return dict(L=L, H=H, start=start, T=T, triples=len(box)**3-1, positions=len(direct),
                pairs=sum(direct.values()), by_content=dict(sorted(contents.items())),
                cases=dict(prefix_cases))


def split_family():
    ps = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89)
    L = prod(ps)
    roots1 = roots(L, ps, 1, 0, 1)
    check(len(roots1) == 2**len(ps) and all(not (t*t+4) % L for t in roots1),
          "单个三元组的多根例")
    return dict(L=L, primes=ps, roots=len(roots1))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    freq = [frequencies(d) for d in (3, 5, 9, 15, 21, 25, 27, 35, 45, 63)]
    freq += [frequencies(h**3, h) for h in (5, 7, 9, 11, 13)]
    check(sum(row["large_q_nonzero"] for row in freq) > 0, "大模数非零行列式")
    boxes = [(15, 15, -21, 45), (105, 8, 7, 104), (385, 6, -153, 37),
             (1155, 7, -583, 1154), (15015, 15, 205, 502)]
    data = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                scope="有限整数盒、频率和区间检验。没有验证无限族、隐常数或平方和转移。",
                frequencies=freq, averages=local_average(), prefixes=[prefix(k) for k in (30, 42)],
                intervals=[interval(*case) for case in boxes], splitting=split_family())
    out = script.with_suffix(".json")
    raw = (json.dumps(data, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(out.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        out.write_bytes(raw)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
