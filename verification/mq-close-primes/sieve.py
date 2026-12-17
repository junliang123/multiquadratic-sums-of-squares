"""初等分层筛、平方因子计数和两个完全分解样本。Python 3.10+ 标准库。"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def prime(n):
    return n == 2 or (n > 2 and n % 2 == 1 and
                      all(n % d for d in range(3, isqrt(n)+1, 2)))


def factors(n):
    return 4*n*n+1, 4*(n+1)**2+1


def value(n):
    return prod(factors(n))


def root(p):
    check(p % 4 == 1 and prime(p), "预置素数")
    u = factorial((p-1)//2) % p
    check((u*u+1) % p == 0, "Wilson 根")
    return u*pow(2, -1, p) % p


def crt(x, a, y, b):
    return x+a*((y-x)*pow(a, -1, b) % b)


def progression(p, q):
    start = crt(root(p), p, root(q)-1, q)
    f, g = factors(start)
    check(f % p == g % q == 0 and gcd(f, g) == 1, "预置进程")
    return start, p*q


def constants():
    k, C, h = 32, 133, 160
    loss = 3**30*Q(4, 7)**65/(1-Q(4, 7)**2)
    check(loss < Q(1, 2) and 36*7 < 65*4, "截断总损失")
    check(C == 4*k+5 and Q(C, h) < Q(7, 8), "误差幂次")
    check(Q(641, h) > 4 and Q(2, 16)+Q(621, h) > 4, "因子个数")
    check(Q(1, h) < Q(3, 64) and Q(289, 16) < 19, "禁用表与最大因子")
    upper = Q(1)
    for j in range(40):
        r = 2*(k+j)+1
        check(Q(12**r, factorial(r)) <= Q(4, 7)**r, "阶乘界")
        upper += Q(r-1, 2**j)
        check(upper < C, "截断模数")
    return dict(k=k, C=C, delta="1/160", loss_bound=str(loss),
                error_exponent=str(Q(C, h)), factor_count=640, with_reserved=622)


def cut(hits, cap):
    U = sum((-1)**j*comb(hits, j) for j in range(cap+1))
    E = comb(hits, cap+1)
    actual = int(hits == 0)
    check(U-E <= actual <= U, "单层交错界")
    return U, E


def lower(pairs):
    return prod(u for u, _ in pairs)-sum(
        e*prod(v for i, (v, _) in enumerate(pairs) if i != j)
        for j, (_, e) in enumerate(pairs))


def pointwise():
    count = 0
    for hits in product(range(11), repeat=3):
        pairs = [cut(n, 2+2*j) for j, n in enumerate(hits)]
        check(lower(pairs) <= int(not any(hits)), "三层点态下界")
        count += 1
    return count


def sieve(z, k, Y):
    # 在小筛限上特意使用低阶截断，使扣除项也实际出现。
    n0, M = progression(401, 409)
    layers, forbidden = [], {}
    j = 0
    while 5**(2**j) <= z:
        layer = [p for p in range(5, z+1, 4) if prime(p) and
                 p**(2**j) <= z < p**(2**(j+1))]
        check(sum(Q(4, p) for p in layer) <= 12, "每层倒数和")
        layers.append(layer)
        for p in layer:
            roots = [t for t in range(p) if value(n0+M*t) % p == 0]
            check(len(roots) == 4 and p not in forbidden, "模素数禁类")
            for t in roots:
                check(sum(value(n0+M*(t+p*b)) % (p*p) == 0 for b in range(p)) == 1,
                      "平方提升")
            forbidden[p] = roots
        j += 1
    check(sorted(forbidden) == [p for p in range(5, z+1, 4) if prime(p)], "完整分层")
    for p in (401, 409):
        check(sum(value(n0+M*t) % (p*p) == 0 for t in range(p)) == 1, "预置素数提升")
    caps = [2*(k+j) for j in range(len(layers))]
    direct = actual = 0
    for t in range(Y):
        hits = [sum(t % p in forbidden[p] for p in layer) for layer in layers]
        term = lower([cut(n, cap) for n, cap in zip(hits, caps)])
        check(term <= int(not any(hits)), "进程上的点态下界")
        direct += term
        actual += int(not any(hits))
    choices, probs = [], []
    for layer, cap in zip(layers, caps):
        weights = [Q(1)]
        for p in layer:
            weights = weights+[Q(0)]
            for i in range(len(weights)-1, 0, -1):
                weights[i] += weights[i-1]*Q(4, p)
        probs.append((sum((-1)**i*x for i, x in enumerate(weights[:cap+1])),
                      weights[cap+1] if cap+1 < len(weights) else Q(0)))
        choices.append([c for size in range(cap+2) for c in combinations(layer, size)])
    seen, error, exact, expected = set(), 0, 0, Q(0)
    for selected in product(*choices):
        if sum(len(c) > cap for c, cap in zip(selected, caps)) > 1:
            continue
        primes = sum(selected, ())
        d, roots = 1, [0]
        for p in primes:
            roots = [crt(t, d, a, p) for t in roots for a in forbidden[p]]
            d *= p
        check(d not in seen and len(set(roots)) == 4**len(primes), "模数及禁类无重计")
        seen.add(d)
        count = sum((Y-1-t)//d+1 for t in roots)
        mean = Q(Y*len(roots), d)
        check(abs(count-mean) <= len(roots), "单模数计数")
        sign = (-1)**len(primes)
        exact += sign*count
        expected += sign*mean
        error += len(roots)
    check(exact == direct and abs(exact-expected) <= error, "进程与 CRT 展开")
    check(expected == Y*lower(probs), "独立主项")
    return dict(z=z, k=k, Y=Y, layer_sizes=list(map(len, layers)), moduli=len(seen),
                lifted_roots=4*len(forbidden), reserved_lifts=2, survivors=actual,
                signed_lower=exact, expected_lower=str(expected), absolute_error_bound=error)


def table():
    candidates = [p for p in range(64, 128) if p % 4 == 1 and prime(p)]
    forbidden = [73, 89*97, 101*109*113, 101*37, 109*37, 37**2, 101*5]
    kept = [p for p in candidates if p not in forbidden and
            all(p*q not in forbidden for q in candidates)]
    check(kept == [101, 109, 113], "禁用表的预删")
    n0, M = progression(*kept[:2])
    Y, z = 4096, 17
    losses = []
    for r in forbidden:
        if r == 37**2:
            continue  # 平方自由步骤已排除
        rem = r//gcd(r, M)
        check(rem > 1 and gcd(rem, M) == 1, "移除预置素数")
        p = next(i for i in range(2, rem+1) if rem % i == 0)
        if p <= z:
            continue
        total = sum(value(n0+M*t) % r == 0 for t in range(Y))
        check(total <= 4*(Y//p+1), "逐表项删点")
        losses.append([r, p, total])
    return dict(candidates=candidates, forbidden=forbidden, retained=kept,
                Y=Y, z=z, counts_r_prime_hits=losses)


def pell():
    # 检查 u<=2048 的所有 u²+1=a l²，允许 l 为任意正整数。
    last = {}
    tests = solutions = 0
    for u in range(1, 2049):
        v = u*u+1
        for b in range(1, u+1):
            if v % (b*b):
                continue
            a = v//(b*b)
            solutions += 1
            if a in last:
                t, c = last[a]
                x, y = a*b*c-u*t, u*c-b*t
                check(x*x-a*y*y == 1 and x >= 2 and u > 2*t, "Pell 解的间隔")
                tests += 1
            last[a] = (u, b)
    return dict(max_u=2048, solutions=solutions, different_a=len(last), comparisons=tests)


def sample(x, n, left, right):
    X = x**16
    ps = left+right
    check(X <= n < 2*X and (prod(left), prod(right)) == factors(n), "样本的分解")
    check(len(set(ps)) == len(ps) and all(prime(p) and p % 4 == 1 for p in ps),
          "样本的素性和平方自由性")
    for i, p in enumerate((left[0], right[0])):
        r = root(p)
        check(x <= p < 2*x and (n+i) % p in (r, -r % p), "样本的预置根")
    m = 4*n*(n+1)+1
    w = prod(ps)
    check(m*m+4 == w and min(ps)**160 > X and len(ps) <= 622, "样本的整块界")
    check(max(ps)**2*x*x <= 19*w, "样本的最大素因子")
    return dict(x=x, X=X, n=n, m=m, w=w, f0=left, f1=right, omega=len(ps),
                J=max(ps), J_squared_over_w=str(Q(max(ps)**2, w)))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    examples = [
        sample(9, 1853020208358453, [13, 2213, 10357, 35969, 137117, 9346346839493],
               [17, 5, 2657, 10949, 20441, 128833, 2109143401201]),
        sample(19, 288441413569441681937,
               [29, 33329, 136177, 202309, 410857, 991313, 30685590326269],
               [37, 977, 4129, 21701, 31253, 509521, 995173, 6483386604113]),
    ]
    check(gcd(examples[0]["w"], examples[1]["w"]) == 1, "样本支撑不交")
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限截断和进程算例、Pell 间隔及独立试除证书。未验证渐近起点或无穷性。",
                  constants=constants(), pointwise=pointwise(),
                  sieves=[sieve(100, 1, 4096), sieve(400, 0, 4096)],
                  table=table(), pell=pell(), examples=examples)
    path = script.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
