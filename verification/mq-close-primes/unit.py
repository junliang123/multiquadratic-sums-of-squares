"""近邻平方自由数对、单位约化和额外整平方表示的精确样本。"""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def support(n):
    """试除。遇到平方因子时返回空列表。"""
    primes = []
    for d in range(3, isqrt(n)+1, 2):
        if n % d == 0:
            n //= d
            if n % d == 0:
                return []
            primes.append(d)
    if n > 1:
        primes.append(n)
    return primes


def packets():
    used, samples = 1, []
    for s in range(1, 7):
        for count in (1, 2):
            for p in range(1001, 100001, 2):
                q = p+4*s
                if gcd(p, q) > 1 or gcd(p*q, used) > 1:
                    continue
                a, b = support(p), support(q)
                if len(a) == len(b) == count:
                    check(prod(a) == p and prod(b) == q, "factorization")
                    check(len(set(a+b)) == 2*count, "squarefree")
                    used *= p*q
                    samples.append(dict(s=s, p=p, q=q, p_factors=a, q_factors=b))
                    break
            else:
                raise AssertionError("no sample in the finite range")
    return samples


# 1,θ 坐标，θ²=hθ−s²。
ONE = (1, 0)
THETA = (0, 1)


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(n, x):
    return n*x[0], n*x[1]


def mul(x, y, h, s):
    a, b = x
    c, d = y
    return a*c-s*s*b*d, a*d+b*c+h*b*d


def norm(x, h, s):
    a, b = x
    return a*a+h*a*b+s*s*b*b


def unit_test(p, q):
    h, w = (p+q)//2, p*q
    check(q-p == 4 and h*h-w == 4, "unit discriminant")
    inverse = (h, -1)
    check(mul(THETA, inverse, h, 1) == ONE, "unit inverse")

    def shift(x, j):
        for _ in range(abs(j)):
            x = mul(x, THETA if j > 0 else inverse, h, 1)
        return x

    raw = {(a, b) for a, b in product(range(-16, 17), repeat=2)
           if norm((a, b), h, 1) > 0 and 2*a+h*b > 0}
    for x in ((1, 0), (1, 1), (5, 7), (8, 3)):
        raw.update(shift(x, j) for j in range(-9, 10))
    cases = [0, 0]
    unit_powers, largest_shift = 0, 0
    for x in sorted(raw):
        a, b = x
        tr, n = 2*a+h*b, norm(x, h, 1)
        y, j = x, 0
        while y[1] < 0:
            y, j = shift(y, 1), j-1
        while y[0] <= 0:
            y, j = shift(y, -1), j+1
        check(y[0] > 0 and y[1] >= 0 and shift(y, j) == x, "normalized")
        check(norm(y, h, 1) == n, "norm preserved")
        check(add(shift((y[0], 0), j), shift((0, y[1]), j)) == x,
              "two square terms in Omega")
        unit_powers += int(y == ONE)
        largest_shift = max(largest_shift, abs(j))
        d = isqrt(n)
        cases[int(d*d != n)] += 1
        if d*d == n:
            u, v = Fraction(tr+2*d, 4), Fraction(tr-2*d, 4)
            check(u >= v >= 0 and 2*(u+v) == tr and 16*u*v == b*b*w,
                  "explicit square-root formula")
        else:
            check(d*d < n < (d+1)**2, "nonsquare")
    alpha = add(ONE, scale(4, mul(THETA, THETA, h, 1)))
    n = norm(alpha, h, 1)
    check(n == 4*h*h+9 and (2*h)**2 < n < (2*h+1)**2, "exact length two")
    check(norm(add(ONE, THETA), h, 1) == q, "unit ray sum")
    return dict(p=p, q=q, positive=len(raw), square_norm=cases[0],
                nonsquare_norm=cases[1], unit_powers=unit_powers,
                max_abs_shift=largest_shift, example_alpha=alpha, example_norm=n)


def fixed_test(p, q, s):
    h = (p+q)//2
    check(h*h-p*q == 4*s*s, "quadratic relation")
    theta2 = mul(THETA, THETA, h, s)
    checks = 0
    min_excess = None
    for k in range(-s-8, -s):
        rows = ((k, 1), (1-2*k, -2), (1-k, -1))
        for mask in range(1, 8):
            chosen = [v for j, v in enumerate(rows) if (mask >> j) & 1]
            a = sum(x*x for x, _ in chosen)
            b = sum(x*z for x, z in chosen)
            c = sum(z*z for _, z in chosen)
            direct = add(*(mul(v, v, h, s) for v in chosen))
            counts = a-s*s, c-1, h+2*b
            check(min(counts) >= 0 and sum(counts) > len(chosen), "extra terms")
            alternate = add(*(scale(d, v) for d, v in zip(counts, (ONE, theta2, THETA))))
            check(direct == alternate, "integer input expansion")
            gap = sum(counts)-len(chosen)
            min_excess = gap if min_excess is None else min(min_excess, gap)
            checks += 1
    # 旧系数取 sqrt(2)，在 1,sqrt(2) 坐标比较两项。
    k = -s-5
    A, B = k*k+2-s*s-3*abs(k), h+2*k-3
    check(A >= 0 and B >= 0, "nonnegative remainders")
    check(add((A, 0), scale(abs(k), (3, -2))) == (k*k+2-s*s, 2*k),
          "old coefficient constant term")
    check(add((B, 0), (3, 2)) == (h+2*k, 2), "old coefficient theta term")
    return dict(p=p, q=q, s=s, subset_checks=checks, min_excess=min_excess,
                sqrt2_input=dict(k=k, constant_remainder=A, theta_remainder=B))


def binary_gram():
    # 不代入生成元，按任意二元二次型的三个整系数进行检查。
    def outer(row):
        a, b = row
        return a*a, a*b, b*b

    counts, max_steps = [0, 0, 0, 0], 0
    for a0, c0 in product(range(19), repeat=2):
        bmax = isqrt(a0*c0)
        for b0 in range(-bmax, bmax+1):
            a, b, c = a0, b0, c0
            x, y = ONE, THETA
            steps = 0
            while True:
                if a > c:
                    a, c, x, y = c, a, y, x
                if 2*abs(b) <= a:
                    break
                t = (2*b+a)//(2*a)
                d = c-2*t*b+t*t*a
                check(0 <= d < c, "strict descent")
                b, c, x = b-t*a, d, add(x, scale(t, y))
                steps += 1
            check(abs(x[0]*y[1]-x[1]*y[0]) == 1, "unimodular")
            coeff = a-abs(b), c-abs(b), abs(b)
            rows = x, y, add(x, scale(1 if b >= 0 else -1, y))
            check(min(coeff) >= 0, "nonnegative weights")
            G = tuple(sum(v*t for v, t in zip(coeff, col))
                      for col in zip(*(outer(r) for r in rows)))
            check(G == (a0, b0, c0), "full Gram reconstruction")
            counts[sum(t > 0 for t in coeff)] += 1
            max_steps = max(max_steps, steps)
    return dict(diagonal_cap=18, forms=sum(counts), by_nonzero_terms=counts,
                max_shear_steps=max_steps)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    samples = packets()
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限样本核对单位约化、平方根公式、额外展开与二元整 Gram 分解。不证明素数对无穷性或无限族结论。",
                  samples=samples,
                  units=[unit_test(p, p+4) for p in (3, 7, 13, 15, 37)]
                  + [unit_test(row["p"], row["q"]) for row in samples if row["s"] == 1],
                  fixed=[fixed_test(row["p"], row["q"], row["s"]) for row in samples],
                  binary=binary_gram())
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    out = script.with_suffix(".json")
    if args.check:
        check(out.read_bytes() == raw, "record or script hash mismatch")
    else:
        out.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
