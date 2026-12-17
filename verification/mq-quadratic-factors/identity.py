"""三组虚二次轨道的恒等式、局部条件和数值证书。Python 3.10+。"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def factor(n):
    """正整数逐个试除。每次除尽当前因子，最后的余数若大于一即为素数。"""
    check(n >= 1, "positive input")
    out = []
    k = 2
    while k*k <= n:
        while n % k == 0:
            out.append(k)
            n //= k
        k = 3 if k == 2 else k+2
    if n > 1:
        out.append(n)
    return out


def times(x, y, d):
    return x[0]*y[0]-d*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def multiply(f, g, d):
    """升幂，系数 (a,b) 表示 a+bρ，ρ²=−d。"""
    h = [(0, 0)]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            a, b = times(x, y, d)
            c, e = h[i+j]
            h[i+j] = a+c, b+e
    return h


def orbit(x, d):
    z, points = x, []
    for _ in range(4 if d == 1 else 6):
        points.append(z)
        if d == 1:
            z = -z[1], z[0]
        else:
            a, b = times(z, (1, 1), d)
            check(a % 2 == b % 2 == 0, "integral rotation")
            z = a//2, b//2
    check(z == x and len(set(points)) == len(points), "orbit size")
    return points


def determinant4(rows):
    total = 0
    for perm in permutations(range(4)):
        inv = sum(i > j for i, j in combinations(perm, 2))
        total += (-1)**inv * prod(row[j] for row, j in zip(rows, perm))
    return total


def resultant(f, g, d):
    a, b = f
    c, e = g
    u = (1, -2*a, a*a+d*b*b)
    v = (1, -2*c, c*c+d*e*e)
    det = determinant4(((*u, 0), (0, *u), (*v, 0), (0, *v)))
    formula = ((a-c)**2+d*(b+e)**2)*((a-c)**2+d*(b-e)**2)
    check(det == formula and det > 0, "distinct factors and resultant")
    return det


def evaluate(f, n):
    value = 0
    for c in reversed(f):
        value = n*value+c
    return value


def local(f, d, exceptions):
    """记录例外素数及小素数。在一般素数样本上检查根数和唯一平方提升。"""
    modulus, residue = 1, 0
    derivative = [i*a for i, a in enumerate(f)][1:]
    table = []
    ordinary, lifted = 0, 0
    bound = max(800, max(exceptions))
    for p in range(2, bound+1):
        if factor(p) != [p]:
            continue
        roots = [n for n in range(p) if evaluate(f, n) % p == 0]
        check(len(roots) < p, "no fixed prime")
        if p in exceptions:
            good = next(n for n in range(p) if n not in roots)
            table.append(dict(p=p, roots=len(roots), chosen=good))
            residue += modulus*((good-residue)*pow(modulus, -1, p) % p)
            modulus *= p
        else:
            ordinary += 1
            split = p % (4 if d == 1 else 3) == 1
            check(len(roots) == (len(f)-1 if split else 0), "generic root count")
            for n in roots:
                v = evaluate(derivative, n)
                check(v % p != 0, "simple root")
                t = (-evaluate(f, n)//p)*pow(v, -1, p) % p
                check(evaluate(f, n+p*t) % (p*p) == 0, "lift")
                lifted += 1
    check(len(table) == len(exceptions), "exception coverage")
    check(0 <= residue < modulus and gcd(evaluate(f, residue), modulus) == 1,
          "local progression")
    return dict(exceptional=table, modulus=modulus, residue=residue,
                test_through=bound, other_primes=ordinary, simple_lifts=lifted)


def certificate(n, pairs, d, polynomial, imaginary, exceptions):
    m = evaluate(polynomial, n)
    w = m*m+d*imaginary**2
    check(m > 0 and m % 2 == 1 and w % 4 == 1, "odd center")
    check(m*m < w < (m+2)**2, "largest odd integer below square root")
    rows, primes = [], []
    for a, b in pairs:
        f = (n-a)**2+d*b*b
        factors = factor(f)
        check(len(factors) >= 2 and prod(factors) == f, "composite value")
        rows.append(dict(a=a, b=b, value=f, primes=factors))
        primes.extend(factors)
    check(len(primes) == len(set(primes)) and prod(primes) == w, "squarefree")
    check(not set(primes).intersection(exceptions), "no exceptional prime")
    check(all(p % (4 if d == 1 else 3) == 1 for p in primes), "prime class")
    J = max(primes)
    exponent = 0
    while J**(exponent+1) < w:
        exponent += 1
    check(exponent >= len(pairs), "largest prime comparison")
    return dict(n=n, m=m, w=w, omega=len(primes), least=min(primes), largest=J,
                max_e_with_J_power_below_w=exponent, factors=rows)


def run(label, d, seeds, positives, sparse, imaginary, n):
    degree = max(sparse)
    poly = [sparse.get(j, 0) for j in range(degree+1)]
    expected = [(a, 0) for a in poly]
    expected[0] = poly[0], imaginary
    points, powers = [], []
    target = [(1, 0)]
    for z in seeds:
        part, power = [(1, 0)], (1, 0)
        sequence = orbit(z, d)
        points += sequence
        for a, b in sequence:
            part = multiply(part, [(-a, -b), (1, 0)], d)
            power = times(power, z, d)
        powers.append(power)
        check(part == [(-power[0], -power[1])]+[(0, 0)]*(len(sequence)-1)
              + [(1, 0)], "single orbit polynomial")
        target = multiply(target, part, d)
    check(target == expected, "real and imaginary coefficients")
    pairs = [(sign*a, b) for a, b in positives for sign in (1, -1)]
    check(sorted(pairs) == sorted((a, abs(b)) for a, b in points), "orbit list")
    norm_poly = multiply(target, [(a, -b) for a, b in target], d)
    product = [(1, 0)]
    for a, b in pairs:
        product = multiply(product, [(a*a+d*b*b, 0), (-2*a, 0), (1, 0)], d)
    check(product == norm_poly, "coefficientwise norm")
    w_poly = [a for a, _ in product]
    resultants = [resultant(f, g, d) for f, g in combinations(pairs, 2)]
    bad = Counter(p for r in resultants for p in factor(r))
    exceptions = set(bad) | set(factor(abs(2*d*imaginary)))
    for _, b in pairs:
        exceptions.update(factor(b))
    check({p for p in range(2, 2*degree+1) if factor(p) == [p]
           and w_poly[0] % p == 0} <= exceptions, "small primes")
    return dict(name=label, d=d, seeds=seeds, orbit_powers=powers,
                real_part_increasing=poly, imaginary_coefficient=imaginary,
                norm_increasing=w_poly, discriminant_gap=d*imaginary**2,
                constant_factors=sorted(Counter(factor(w_poly[0])).items()),
                resultants=len(resultants), resultant_factors=sorted(bad.items()),
                local=local(w_poly, d, exceptions),
                sample=certificate(n, pairs, d, poly, imaginary, exceptions))


def portable(value):
    if isinstance(value, dict):
        return {k: portable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [portable(x) for x in value]
    return str(value) if isinstance(value, int) and abs(value) >= 2**53 else value


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    cases = [
        run("E12", 3, [(11, 1), (11, -3)],
            [(11, 1), (4, 6), (7, 5), (11, 3), (10, 4), (1, 7)],
            {12: 1, 6: 1725568, 0: -862382993408}, -3533626736640, 1141959),
        run("G8", 1, [(1, 6), (2, -5)], [(1, 6), (6, 1), (2, 5), (5, 2)],
            {8: 1, 4: -1122, 0: 749921}, 873600, 107100),
        run("G12", 1, [(13, 7), (18, 2), (17, -5)],
            [(13, 7), (7, 13), (18, 2), (2, 18), (17, 5), (5, 17)],
            {12: 1, 8: -119288, 4: 7425970448, 0: -147338327489536},
            -482091337728000, 1388595),
    ]
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="多项式恒等式与有限的局部、平方自由、合数样本。未检验渐近筛下界或表示唯一性。",
                  convention="系数按升幂排列。二元数对记 a+bρ。大整数按十进制串保存。",
                  cases=cases)
    raw = (json.dumps(portable(report), ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    out = script.with_suffix(".json")
    if args.check:
        check(raw == out.read_bytes(), "record or script hash mismatch")
    else:
        out.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
