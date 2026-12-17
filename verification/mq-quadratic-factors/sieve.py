"""初等二次因子筛的有限核验。仅需 Python 3.10 以上标准库。"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def primes(bound):
    flags = bytearray([1]) * (bound + 1)
    for p in range(2, isqrt(bound) + 1):
        if flags[p]:
            flags[p*p::p] = bytearray((bound-p*p)//p+1)
    return [p for p in range(2, bound+1) if flags[p]]


PRIMES = primes(1_100_000)


def factor(n):
    check(1 <= n <= PRIMES[-1]**2, "试除范围")
    out = []
    for p in PRIMES:
        if p*p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        out.append(n)
    return out


def constants():
    # 从第五项起，相邻项比不超过 1/6。
    e_upper = sum(Q(1, factorial(j)) for j in range(5)) + Q(1, 120)*Q(6, 5)
    check(e_upper < Q(11, 4) and Q(11, 4)**3 < Q(11, 5)**4, "指数上界")
    check(sum(Q(7, 10)**j/factorial(j) for j in range(4)) > 2, "log 2")
    check(Q(70, 99) < Q(72, 100), "层积")
    t = Q(13, 20)
    check(Q(7, 10)*Q(11, 4)/3 < t and Q(11, 5)*t**3 < 1, "尾项比")
    one = Q(11, 5)*t**5/(1-t*t)
    many = (Q(11, 5)*t**3)**2*t/(1-t*t)
    check(max(one, many) < Q(1, 2), "两种截断总损失")
    cases = []
    for k in (1, 2, 3, 4, 11, 12, 13, 32):
        top = 2*((3*k+1)//2)
        C = 2*top+5
        running = Q(1)
        for i in range(24):
            r = top+2*i+1
            running += Q(r-1, 2**i)
            check(running < C and Q(7*k, 10)**r/factorial(r) <= t**r, "截断阶")
        alphas = [Q(j, k*(k+1)) for j in range(1, k+1)]
        delta = (1-sum(alphas))/(C+k+1)
        check(C*delta+sum(max(delta, a) for a in alphas) < 1, "独立幂次")
        cases.append(dict(k=k, cap=top, C=C, delta=str(delta)))
    slack = 1-Q(77, 1024)-Q(12, 13)
    check(slack > 0 and (2-Q(1, 12))/24 == Q(23, 288), "十二因子")
    return dict(loss_one=str(one), loss_many=str(many), cases=cases,
                twelve_slack=str(slack))


def chi(D, n):
    return (0, 1, 0, -1)[n % 4] if D == 1 else (0, 1, -1)[n % 3]


def convolution(D, bound=8192):
    # 对每个素数的对数分别核对卷积恒等式，不做浮点求和。
    values = [0]*(bound+1)
    for d in range(1, bound+1):
        for n in range(d, bound+1, d):
            values[n] += chi(D, d)
    prefix = [0]
    partial = 0
    counts = coeffs = 0
    for n in range(1, bound+1):
        prefix.append(prefix[-1]+chi(D, n))
        partial += values[n]
        for p, power in Counter(factor(n)).items():
            rhs = sum((1+chi(D, p**i))*values[n//p**i] for i in range(1, power+1))
            check(power*values[n] == rhs, "卷积的素数对数系数")
            coeffs += 1
        m = isqrt(n)
        hyperbola = sum(chi(D, j)*(n//j)+prefix[n//j]-prefix[m] for j in range(1, m+1))
        check(partial == hyperbola and abs(prefix[n]) <= 1, "双曲线计数")
        counts += 1
    tested = 0
    for p in primes(509):
        if 2*D % p:
            roots = [u for u in range(p) if (u*u+D) % p == 0]
            check(len(roots) == 1+chi(D, p), "分裂判别")
            tested += 1
    return dict(D=D, limit=bound, coefficients=coeffs, hyperbolas=counts,
                split_tests=tested, final_sum=partial)


def progression(x, a, y, b):
    check(gcd(a, b) == 1, "模数互素")
    return x+a*((y-x)*pow(a, -1, b) % b)


def pair(D, n):
    return n*n+D, (n-2)**2+D


def cut(count, cap):
    up = sum((-1)**j*comb(count, j) for j in range(cap+1))
    loss = comb(count, cap+1)
    check(up-loss <= int(not count) <= up, "单层上下界")
    return up, loss


def bounds(pairs):
    up = prod(u for u, _ in pairs)
    return (up-sum(e*prod(v for j, (v, _) in enumerate(pairs) if i != j)
                   for i, (_, e) in enumerate(pairs)), up)


def representative(D, first, step, Y, layers, roots):
    # 小筛限上刻意取低阶截断，令扣除项实际出现。
    caps = (2, 4)
    forbidden = {}
    for p in roots:
        if p > 49:
            continue
        forbidden[p] = [t for t in range(p) if not prod(pair(D, first+step*t)) % p]
        check(len(forbidden[p]) == 4, "单模数根")
        for t in forbidden[p]:
            check(sum(prod(pair(D, first+step*(t+p*b))) % (p*p) == 0
                      for b in range(p)) == 1, "平方唯一提升")
    direct = [0, 0]
    actual = 0
    for t in range(Y):
        hits = [sum(t % p in forbidden[p] for p in layer) for layer in layers]
        lo, hi = bounds([cut(n, cap) for n, cap in zip(hits, caps)])
        check(lo <= int(not any(hits)) <= hi, "进程点态上下界")
        direct[0] += lo
        direct[1] += hi
        actual += int(not any(hits))
    choices, means = [], []
    for layer, cap in zip(layers, caps):
        choices.append([c for j in range(cap+2) for c in combinations(layer, j)])
        e = [sum(prod(Q(4, p) for p in c) for c in combinations(layer, j))
             for j in range(cap+2)]
        means.append((sum((-1)**j*e[j] for j in range(cap+1)), e[-1]))
    exact, expected, error = [0, 0], [Q(0), Q(0)], [0, 0]
    seen = set()
    for selection in product(*choices):
        extra = sum(len(c) > cap for c, cap in zip(selection, caps))
        if extra > 1:
            continue
        d, residues = 1, [0]
        ps = sum(selection, ())
        for p in ps:
            residues = [progression(t, d, r, p) for t in residues for r in forbidden[p]]
            d *= p
        check(d not in seen and len(set(residues)) == 4**len(ps), "各模数与各类无重复")
        seen.add(d)
        observed = sum(1+(Y-1-t)//d for t in residues)
        mean = Q(Y*len(residues), d)
        check(abs(observed-mean) <= len(residues), "单模数计数误差")
        for i in range(2-extra):
            exact[i] += (-1)**len(ps)*observed
            expected[i] += (-1)**len(ps)*mean
            error[i] += len(residues)
    check(direct == exact and expected == [Y*v for v in bounds(means)], "两种展开")
    check(all(abs(exact[i]-expected[i]) <= error[i] for i in (0, 1)), "总余项")
    return dict(first=first, step=step, Y=Y, caps=caps, moduli=len(seen),
                lower=exact[0], survivors=actual, upper=exact[1],
                means=list(map(str, expected)), absolute_errors=error)


def aggregation(D):
    # 在小模型中取全部有序互异二元组及每组的四对根。
    X = 2**18
    base = 0 if D == 1 else 4
    M0 = 6
    check(gcd(prod(pair(D, base)), M0) == 1, "固定坏素数")
    ps = [p for p in primes(149) if p > 3 and chi(D, p) == 1]
    roots = {p: [[t for t in range(p) if pair(D, t)[j] % p == 0]
                 for j in range(2)] for p in ps}
    for p, (a, b) in roots.items():
        check(len(a) == len(b) == 2 and not set(a) & set(b), "两因子根不交")
    small = [p for p in ps if p <= 49]
    reserved = [p for p in ps if p > 49]
    layers = [[p for p in small if p > 7], [p for p in small if p <= 7]]
    sieve_mod = prod(primes(49))
    all_weight = sum(Q(1, p) for p in reserved)**2
    tuples = list(permutations(reserved, 2))
    weight = sum(Q(1, p*q) for p, q in tuples)
    check(weight == all_weight-sum(Q(1, p*p) for p in reserved), "扣除重复权")
    visits = Counter()
    sample = None
    for p, q in tuples:
        step = M0*p*q
        for r, s in product(roots[p][0], roots[q][1]):
            a = progression(progression(base, M0, r, p), M0*p, s, q)
            first = X+(a-X) % step
            group = range(first, 2*X, step)
            check(abs(len(group)*step-X) < step, "进程长度")
            if sample is None:
                sample = representative(D, first, step, len(group), layers, roots)
            for n in group:
                f, g = pair(D, n)
                check(n % M0 == base and f % p == g % q == 0, "预置条件")
                if gcd(f*g, sieve_mod) == 1:
                    visits[n] += 1
    by_integer = {}
    for n in range(X+(base-X) % M0, 2*X, M0):
        f, g = pair(D, n)
        if gcd(f*g, sieve_mod) != 1:
            continue
        m = sum(f % p == 0 for p in reserved)*sum(g % p == 0 for p in reserved)
        if m:
            by_integer[n] = m
    check(visits == by_integer and max(visits.values()) > 1, "逐整数去重")
    survivors = set()
    for n in visits:
        fs = [p for f in pair(D, n) for p in factor(f)]
        if len(fs) == len(set(fs)):
            survivors.add(n)
    table = [(5, 5), (7, 7), (61, 61), (67, 67), (73*79, 73), (101*109, 109),
             (137**8, 137), (53*2**257, 2)]
    losses = []
    checked = set()
    for r, t in table:
        check(r % t == 0 and factor(t) == [t], "禁表素因子")
        hits = {n for n in survivors if prod(pair(D, n)) % r == 0}
        check(len(hits) <= (0 if t <= 49 else 4*(X//t+1)), "全区间删表")
        losses.append(len(hits))
        checked.update(hits)
    check(0 < len(checked) < len(survivors), "实际删点")
    return dict(D=D, X=X, M0=M0, layers=layers, pool=reserved,
                tuple_weight=str(weight), progressions=4*len(tuples),
                representative=sample, visits=sum(visits.values()),
                multiplicity={str(m): v for m, v in sorted(Counter(visits.values()).items())},
                distinct=len(visits), squarefree=len(survivors),
                hits_per_table_item=losses, remaining=len(survivors-checked))


def pell(h, limit=2048):
    last = {}
    solutions = pairs = squares = 0
    for u in range(1, limit+1):
        f = u*u+h
        for v in range(1, isqrt(f)+1):
            if f % (v*v):
                continue
            A = f//(v*v)
            solutions += 1
            if isqrt(A)**2 == A:
                check(2*u+1 <= h, "平方系数的有限例外")
                squares += 1
                continue
            key = A, u % h, v % h
            if key in last:
                u1, v1 = last[key]
                x, y = A*v*v1-u*u1, u*v1-u1*v
                check(x % h == y % h == 0 and x*x-A*y*y == h*h, "同组范数一")
                check(x >= 2*h and y > 0 and u > 3*u1, "同组解的间距")
                pairs += 1
            last[key] = (u, v)
    return dict(h=h, limit=limit, solutions=solutions,
                square_A=squares, classes=len(last), comparisons=pairs)


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def twelve():
    params = [(sign*a, b) for a, b in [(11, 1), (4, 6), (7, 5), (11, 3), (10, 4), (1, 7)]
              for sign in (1, -1)]
    product_poly = [1]
    for a, b in params:
        product_poly = multiply(product_poly, [a*a+3*b*b, -2*a, 1])
    m = [-862382993408]+[0]*5+[1725568]+[0]*5+[1]
    target = multiply(m, m)
    target[0] += 3*3533626736640**2
    check(product_poly == target, "全部二十五个系数")
    def factors(n):
        return [(n-a)**2+3*b*b for a, b in params]
    for p in primes(24):
        check(all(f % p for f in factors(int(p == 2))), "小素数局部条件")
    n = 1063335
    vals = factors(n)
    fs = [factor(f) for f in vals]
    flat = sum(fs, [])
    check(all(prod(row) == f and len(row) >= 2 for f, row in zip(vals, fs)), "逐因子分解")
    check(len(set(flat)) == len(flat) and all(p % 3 == 1 for p in flat), "互异分裂素因子")
    M = n**12+1725568*n**6-862382993408
    check(prod(vals) == M*M+3*3533626736640**2, "整块恒等式")
    return dict(params=params, product_low_to_high=product_poly, n=n, F=prod(vals),
                factorizations=fs, omega=len(flat), smallest=min(flat), largest=max(flat))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(source.read_bytes()).hexdigest(),
                  scope="常数、卷积、预置进程去重、Pell 分组与十二因子样本。未检验渐近起点或无穷性。",
                  constants=constants(), convolutions=[convolution(d) for d in (1, 3)],
                  small_sieves=[aggregation(d) for d in (1, 3)],
                  pell=[pell(h) for h in (1, 3, 4, 12, 27, 36, 108)], twelve=twelve())
    path = source.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
