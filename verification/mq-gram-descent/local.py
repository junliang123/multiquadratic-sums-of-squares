"""局部赋值、商空间与竞争列的有限精确核验。Python 3.10+。"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, why):
    if not ok:
        raise AssertionError(why)


def squarefree(n):
    return n > 0 and all(n % (q * q) for q in range(2, isqrt(n) + 1))


def prime(n):
    return n >= 2 and all(n % q for q in range(2, isqrt(n) + 1))


def coprime(items):
    acc = 1
    for n in items:
        if gcd(acc, n) != 1:
            return False
        acc *= n
    return True


def binary_test():
    # V_i = (x_i + y_i sqrt(LG)/L)/(2 sqrt(M))，x_i 与 y_i 同奇偶。
    # 直接用迹与范数检验 ML V_i^2 的整性，再筛选有旧范数的列。
    results = []
    for L, G, M in [(1, 5, 1), (5, 13, 7), (5, 21, 11), (13, 17, 7),
                    (3, 7, 1), (7, 11, 5), (15, 19, 7)]:
        digits = [z for z in product(range(-4, 5), repeat=2) if sum(z) % 2 == 0]
        if 2*L > 4:
            digits.extend([(0, 2*L), (0, -2*L)])
        check(squarefree(L*G*M) and L*G % 4 == 1, "二次层参数")
        for x, y in digits:
            tr = F(L*x*x + G*y*y, 2)
            norm = F(L*x*x - G*y*y, 4)**2
            check(tr.denominator == norm.denominator == 1, "类型")
        cases = old = allowed = nonfixed = odd = 0
        for (x, y), (z, t) in product(digits, repeat=2):
            cases += 1
            if x*y + z*t:
                continue
            old += 1
            minus = F((y*y + t*t)*G, 4*L*M)
            g = F(x*x + z*z, 4*M) + minus
            if (M*g).denominator != 1:
                continue
            allowed += 1
            test = 2*M*minus/G
            check(test.denominator == 1, "因子二")
            if minus:
                nonfixed += 1
                odd += int(test) % 2
                check(G <= 2*M*g, "非零下界")
        check(nonfixed > 0, "须覆盖反不变部分非零")
        results.append(dict(L=L, G=G, M=M, cases=cases, rational_norm=old,
                            valid_old_norm=allowed, moving=nonfixed, odd_test=odd))
    # 删去旧范数整性，V = sqrt(LG)/L。
    L, G = 13, 17
    g = F(G, L)
    check(g < 2 and L*g == G and (4*g/G).denominator != 1, "旧范数的必要性")
    # 对 ((1+sqrt(G))/2,(1-sqrt(G))/2) 检验锐性。
    edge = []
    for G in [5, 101, 1009, 10009]:
        check(G % 4 == 1 and squarefree(G), "二进端点")
        g = F(G+1, 2)
        minus = F(G, 2)
        check(g.denominator == 1 and 2*minus/G == 1, "锐性")
        edge.append(str(G/g))
    return dict(enumerations=results, missing_old_integrality="4/13",
                sharp_ratios=edge)


def copy(H, K, G):
    L = 2*G*H + K
    h = 3*G + 2*L*H
    labels = (H, K, G, L, h)
    check(coprime(labels) and all(n > 1 and n % 2 and squarefree(n) for n in labels),
          "互素奇平方自由标签")
    d = (L*h*G*K, h*H*K, L*G*H)
    check(d[0]*d[1] == d[2]*(h*K)**2, "第三方向")
    rows = [(d[0], L*h)] * 3 + [(d[1], h)] * 2 + [(d[2], L)] * 2
    values = [F(c, b*b) for c, b in rows]
    check(sum(values) == 1 and all((L*h*x).denominator == 1 for x in values),
          "分母及单位范数")
    checks = []
    for sign, inside, outside in [(1, L, G), (3, h, K), (2, 1, H)]:
        words = (1, 1, 1, 2, 2, 3, 3)
        minus = sum(x for x, word in zip(values, words)
                    if (sign & word).bit_count() % 2)
        test = 2*(L*h//inside)*minus/outside
        check(test > 0 and test.denominator == 1, "各翻号的局部整除")
        checks.append(int(test))
    return dict(labels=labels, d=d, rows=rows, local_tests=checks)


def residue_tests():
    # 对筛中会同时出现的三条一次式，逐余类计数。
    samples = []
    for H, K in [(5, 107), (7, 211), (11, 503)]:
        check(prime(H) and prime(K) and K > 3 + 4*H*H, "小参数")
        good = []
        for q in (3, 5, 7, 11, 13, 17, H, K):
            count = sum(1 for u in range(q)
                        if u*(2*H*u+K)*((3+4*H*H)*u+2*H*K) % q)
            check(count > 0, "一次式筛有合法余类")
            good.append([q, count])
        samples.append(dict(H=H, K=K, counts=good))
    H, K = 5, 107
    for G in range(10**6+1, 10**6+1001, 2):
        L = 2*G*H + K
        h = 3*G + 2*L*H
        parts = (G, L, h, H, K)
        if coprime(parts) and all(squarefree(z) for z in parts):
            break
    else:
        raise AssertionError("未找到样例")
    rec = copy(H, K, G)
    check(G*G > h and G < h and K < L and H < L*h, "弱化指数为二分之一")
    return dict(residues=samples, weaker_example=rec["labels"],
                first_strong=str(F(G, h)), first_weak_squared=str(F(G*G, h)),
                second=H*K)


def crt_block():
    # 三个副本检验恒等式、共同平移与最短长度证书，标签无渐近尺度要求。
    offsets = (-1, 0, 1)
    copies = [copy(*triple) for triple in [(5, 13, 7), (11, 47, 17), (19, 61, 29)]]
    labels = [z for rec in copies for z in rec["labels"]]
    D, modulus = 1, 2
    for j, rec in zip(offsets, copies):
        H, K, G, L, h = rec["labels"]
        den = L*h
        D += modulus*(((-D-2*j)*pow(modulus, -1, den)) % den)
        modulus *= den
    a = modulus//2
    D += 14*modulus
    factors = [79, 9221, 25453, 69431, 8969231]
    check(all(prime(x) for x in factors) and coprime(labels+factors), "整块证书")
    J = prod(factors)
    w = J*a
    check((D+2)**2 < w < (D+4)**2 and J > a and D % 2 == 1, "短区间")
    check(J % 8 == a % 8 and w % 8 == 1, "主字模八条件")
    # 重新由根式支撑读出惯性标签。最低位为主字。
    words = [w] + [d for rec in copies for d in rec["d"][:2]]
    incidences = {}
    for label in labels+factors:
        check(all(gcd(word, label) in (1, label) for word in words), "整个标签一致")
        incidences[label] = sum(1 << i for i, word in enumerate(words)
                                if word % label == 0)
    check(prod(z for z in incidences if incidences[z] == 1) == J, "枢轴类")
    active = {}
    for label, vec in incidences.items():
        if vec >> 1:
            active.setdefault(vec >> 1, [1, 1])[1-(vec & 1)] *= label
    check(len(active) == 9 and all(y > 1 and y*x < a for x, y in active.values()),
          "所有实际非零类有外素且首步原比值均不足")
    path = []
    for i in reversed(range(len(copies))):
        H, K, G, L, h = copies[i]["labels"]
        for bit, expected in [(2*i, (L, G)), (2*i+1, (h, H*K))]:
            current = prod(x for x, _ in active.values())
            pivot = 1 << bit
            check(tuple(active[pivot]) == expected, "按商重算的标签")
            x, y = expected
            path.append([x, y, str(F(y*x, current))])
            new = {}
            for tag, (inside, outside) in active.items():
                tag &= ~pivot
                if tag:
                    pair = new.setdefault(tag, [1, 1])
                    pair[0] *= inside
                    pair[1] *= outside
            active = new
    check(not active, "形式消去结束")
    reports = []
    for j, rec in zip(offsets, copies):
        b = D+2*j
        H, K, G, L, h = rec["labels"]
        check(b % (L*h) == 0 and (b*b-w) % 4 == 0, "平移及二处")
        # y = (b+sqrt(w))/2。每个 y sqrt(c)/u 满足 X^4-tr X^2+norm = 0。
        # 在基 1, sqrt(w) 上比较两种表示。
        y2 = (F(b*b+w, 4), F(b, 2))
        total = [F(1), F(0)]
        polys = set()
        for c, u in rec["rows"]:
            value = F(c, u*u)
            x, z = (value*t for t in y2)
            tr = 2*x
            norm = x*x-w*z*z
            check(tr.denominator == norm.denominator == 1 and norm > 0, "首一整式")
            check(norm == (value*F(b*b-w, 4))**2, "常数项")
            polys.add((int(tr), int(norm)))
            total[0] += x
            total[1] += z
        check(total == [1+y2[0], y2[1]] and len(polys) == 3, "同一标量的两种表示")
        scalar_norm = total[0]**2-w*total[1]**2
        r = F(b*b+4-w, 4)
        check(r.denominator == 1 and r % 2 == 1, "奇整数")
        check(scalar_norm == r*r+w and scalar_norm.denominator == 1, "二次域范数")
        n = int(scalar_norm)
        check(n % 4 == 2 and isqrt(n)**2 < n, "非平方范数排除一项表示")
        reports.append(dict(j=j, labels=rec["labels"], local_tests=rec["local_tests"],
                            quartics=len(polys), nonzero_lengths=[2, 8],
                            scalar_norm=n, norm_mod_four=n % 4, minimum_length=2))
    return dict(D=D, a=a, J_factors=factors, w=w, copies=reports, formal_steps=path)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限二次层、局部整除、模筛、三格点反例及非平方范数证书。最短长度调用翻号引理。未验证无限族。",
                  binary=binary_test(), sieve=residue_tests(), shifts=crt_block())
    data = (json.dumps(report, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == data, "核验记录或源码摘要不同")
    else:
        output.write_bytes(data)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
