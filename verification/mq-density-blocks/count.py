"""Exact finite tests of the two geometric counts, Python 3.10+."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def squarefree_mask(n):
    ok = bytearray([1]) * (n+1)
    for d in range(2, isqrt(n)+1):
        step = d*d
        ok[step::step] = bytes(n//step)
    return ok


def dot(r, s):
    return r[0]*s[0]+r[1]*s[1]


def det(r, s):
    return r[0]*s[1]-r[1]*s[0]


def short(a, b, u, v, numerator, denominator):
    # u,v positive. Compare the squared length with (numerator/denominator)^2.
    d = denominator**2
    x = d*(u*u+b*(a*u*u+b*v*v))-b*numerator**2
    return x < 0 or x*x < a*b*(2*d*b*u*v)**2


def small_vectors(A, B, d):
    # rho = 1/d. Independent scans by (a,b) and by (u,v,Delta).
    ok = squarefree_mask(2*B)
    direct, restored = set(), set()
    tests = pairs = 0
    for a in range(A+1, 2*A, 2):
        for b in range(max(B+1, a+2), 2*B, 2):
            if not (ok[a] and ok[b] and gcd(a, b) == 1):
                continue
            pairs += 1
            for u in range(1, isqrt(b-1)//d+1):
                for v in range(1, u+1):
                    if gcd(u, v) != 1:
                        continue
                    tests += 1
                    if short(a, b, u, v, 1, d):
                        gap = a*u*u-b*v*v
                        check(0 < (d*v)**2 < 4*A, "v range")
                        check(B*v*v < 4*A*u*u < 16*B*v*v, "u range")
                        check(0 < (d*gap)**2 < 16*B*v*v, "nonzero gap")
                        direct.add((a, b, u, v))

    progressions = 0
    for v in range(1, isqrt(4*A-1)//d+1):
        gmax = isqrt(16*B*v*v-1)//d
        for u in range(1, isqrt((4*B*v*v-1)//A)+1):
            if 4*A*u*u <= B*v*v or gcd(u, v) != 1:
                continue
            inverse = pow(u*u, -1, v*v) if v > 1 else 0
            for gap in range(-gmax, gmax+1):
                if not gap:
                    continue
                progressions += 1
                first = A+(gap*inverse-A) % (v*v)
                steps = range(first, 2*A, v*v)
                check(4*len(steps)*v*v <= 5*A, "progression count")
                for a in steps:
                    b, rem = divmod(a*u*u-gap, v*v)
                    check(rem == 0, "integral b")
                    if not (a < b and B <= b < 2*B and a*b % 2):
                        continue
                    if ok[a] and ok[b] and gcd(a, b) == 1 and short(a, b, u, v, 1, d):
                        restored.add((a, b, u, v))
    check(direct == restored, "two short vector scans")
    check(len({(a, b) for a, b, _, _ in direct}) == len(direct), "primitive uniqueness")
    check(len(direct)*d*d <= 40*A*B, "short vector box bound")
    return dict(A=A, B=B, rho_denominator=d, pairs=pairs, direct_tests=tests,
                progressions=progressions, matches=len(direct),
                max_v=max((v for _, _, _, v in direct), default=0))


def sqrt_sum_test(x, y, z):
    # Nonnegative rationals, sqrt(x) <= sqrt(y) + sqrt(z).
    return x <= y+z or (x-y-z)**2 <= 4*y*z


def within(a, b, r, s, R):
    # Squared error <= R^2, retaining the sign of the mixed term.
    p = a*dot(r, r)+b*dot(s, s)-R*R
    q = 2*dot(r, s)
    if q >= 0:
        return p <= 0 or p*p <= a*b*q*q
    return p < 0 and p*p >= a*b*q*q


def vectors(limit):
    m = isqrt(limit)
    return [(i, j) for i in range(-m, m+1) for j in range(-m, m+1)
            if i*i+j*j <= limit and gcd(i, j) == 1]


def strip(A, B, z, H, delta_num, delta_den):
    # Enumerate the determinant and projection conditions with R=4.
    R = 4
    check(16 <= A <= B, "box for the nontrivial bound")
    delta2 = Fraction(delta_num, delta_den)**2
    proj = lambda s: Fraction(dot(s, z)**2, dot(z, z))
    rows = [s for s in vectors(R*R*A) if dot(s, s)*R*R >= A
            and sqrt_sum_test(proj(s), Fraction(H*H, B), 2*A*delta2)]
    max_fiber = 0
    for j in range(5):
        t2 = Fraction(R*R*A, 4**j)
        prefix = [s for s in rows if dot(s, s) <= t2]
        if not prefix:
            continue
        longest = max(prefix, key=lambda s: dot(s, s))
        values = Counter(det(longest, s) for s in prefix)
        max_fiber = max(max_fiber, max(values.values()))
        check(max_fiber <= 2, "determinant fiber")
        check(sqrt_sum_test(max(map(abs, values))**2, 4*t2*H*H/B, 8*t2*A*delta2),
              "determinant span")
        if len(prefix) > 2:
            check(sqrt_sum_test((len(prefix)-2)**2, 64*t2*H*H/B, 128*t2*A*delta2),
                  "linear strip bound")

    ok = squarefree_mask(2*B)
    all_r = vectors(R*R*B)
    seen = set()
    witnesses = r_tests = r_max = b_max = 0
    for s in rows:
        possible = [r for r in all_r if abs(det(r, s)) == 1]
        per_s = 0
        for a in range(A+1, 2*A, 2):
            if not ok[a]:
                continue
            bs = [b for b in range(max(B+1, a+2), 2*B, 2)
                  if ok[b] and gcd(a, b) == 1
                  and sqrt_sum_test(proj(s), Fraction(H*H, b), a*delta2)]
            hit_r = 0
            for r in possible:
                r_tests += 1
                hit_b = 0
                for b in bs:
                    if within(a, b, r, s, R):
                        hit_b += 1
                        seen.add((a, b))
                if hit_b:
                    check(hit_b**2*dot(s, s) <= 49*R*R*B, "b interval")
                    hit_r += 1
                    b_max = max(b_max, hit_b)
                    per_s += hit_b
            check(hit_r**2*A <= 100*B, "r progression")
            r_max = max(r_max, hit_r)
        check(per_s**2*dot(s, s) <= (70*R*B)**2*A, "weight of one s")
        witnesses += per_s
    check(len(seen) <= witnesses, "distinct pair count")
    if z == (1, 0):
        check(len(rows) == 2 and not seen, "primitive axis too short")
    else:
        check(seen, f"nonempty example at {(A, B, z)}")
    return dict(A=A, B=B, R=R, direction_before_normalizing=z, H=H,
                delta=str(Fraction(delta_num, delta_den)), strip_rows=len(rows),
                largest_determinant_fiber=max_fiber, r_tests=r_tests,
                max_r_per_a_s=r_max, max_b_per_a_r_s=b_max, witnesses=witnesses,
                different_pairs=len(seen), different_products=len({a*b for a, b in seen}))


def lower_examples(k):
    A = k*k
    ok = squarefree_mask(2*A)
    count1 = count2 = 0
    for a in range(A+1, (4*A+2)//3, 2):
        b = a+4
        if ok[a] and ok[b]:
            check(gcd(a, b) == 1 and A*A <= a*b < 2*A*A and a*b % 4 == 1,
                  "first family arithmetic")
            check(short(a, b, 1, 1, 3, k), "first family short vector")
            count1 += 1
    r, s, z = (k+1, 1), (k, 1), (1, -k)
    check(det(r, s) == 1 and dot(s, z) == 0, "exact strip and unimodular basis")
    last = 0
    for t in range(1, k//4+1, 2):
        for c in range(1, k//4+1, 2):
            a = A+k*t+c
            b = (k+1)**2+(k+2)*t+c+1
            check(A <= a < b and 3*b < 4*A and a*b % 4 == 1, "second family box")
            check(last < a*b and A*A <= a*b < 2*A*A, "distinct products")
            last = a*b
            check((k+1)**2*a-k*k*b == k*t+(2*k+1)*c-A, "first-coordinate gap")
            check(abs((k+1)**2*a-k*k*b) < A and 5*(b-a) < 13*k, "error bounds")
            check(4*dot(r, r) < 9*b and within(a, b, r, s, 2), "bounded basis")
            if ok[a] and ok[b] and gcd(a, b) == 1:
                count2 += 1
    check(16*count1 >= A and 256*count2 >= A, "finite lower counts")
    return dict(k=k, A=A, W=A*A, short_products=count1,
                second_family_raw=A//64, exact_strip_products=count2)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    check(short(25, 225, 3, 1, 1, 4), "zero gap outside nonsquare hypothesis")
    small = [small_vectors(A, B, d) for A, B, d in (
        (16, 32, 4), (64, 64, 4), (64, 256, 4), (128, 256, 5),
        (256, 512, 8), (512, 1024, 4))]
    strips = [strip(*case) for case in (
        (16, 16, (1, 0), 1, 0, 1), (16, 64, (1, -4), 2, 0, 1),
        (32, 64, (4, -3), 1, 1, 16), (64, 128, (2, -5), 1, 1, 32),
        (16, 32, (1, -1), 1, 1, 1))]
    families = [lower_examples(2**i) for i in range(6, 11)]
    script = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Finite checks on individual complementary pairs, not a test of "
                        "all pairs of a block or of square-sum transfer.",
                  short_boxes=small, strip_boxes=strips, lower_examples=families,
                  excluded_zero_gap=dict(a=25, b=225, u=3, v=1))
    raw = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    target = script.with_suffix(".json")
    if args.check:
        check(target.read_bytes() == raw, "JSON bytes differ")
    else:
        target.write_bytes(raw)
    print("PASS", sum(row["matches"] for row in small),
          sum(row["witnesses"] for row in strips))


if __name__ == "__main__":
    main()
