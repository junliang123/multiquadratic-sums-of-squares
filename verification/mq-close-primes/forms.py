"""Exact checks for complementary divisors, reduced forms and thin strips."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def trial_prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def nonnegative(x, y, w):
    # Sign of x+y*sqrt(w), with w a positive integer.
    if y == 0:
        return x >= 0
    if y > 0:
        return x >= 0 or w*y*y >= x*x
    return x >= 0 and x*x >= w*y*y


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def reduced(a, b, m):
    def inner(u, v):
        return (a*u[0]*v[0]+b*u[1]*v[1]
                - m*(u[0]*v[1]+u[1]*v[0]))
    u, v = (1, 0), (0, 1)
    while True:
        first = inner(u, u)
        check(first > 0, "definite form")
        k = (2*inner(u, v)+first)//(2*first)
        v = (v[0]-k*u[0], v[1]-k*u[1])
        if inner(v, v) >= first:
            break
        u, v = v, (-u[0], -u[1])
    check(det(u, v) == 1 and abs(2*inner(u, v)) <= first, "Gauss reduction")
    g = (first, inner(u, v), inner(v, v))
    return (u[0], v[0]), (u[1], v[1]), g


def check_form(a, b, m):
    w = a*b
    r, s, g = reduced(a, b, m)
    check(g == (1, 0, 4) and det(r, s) == 1, "unique odd reduced form")
    adj = lambda u, v: 4*u[0]*v[0]+u[1]*v[1]
    check((adj(s, s), adj(r, r), adj(r, s)) == (a, b, m), "adjugate")
    check(gcd(*s) == gcd(*r) == 1, "primitive rows")
    check(b <= 4*sum(t*t for t in r) <= 4*b, "first row norm")
    check(a <= 4*sum(t*t for t in s) <= 4*a, "second row norm")
    check((9*m+2)**2 > 81*w, "delta < 2/9")
    count = 0
    for i, j in product(range(-3, 4), repeat=2):
        if not (i or j):
            continue
        u, v = i*r[0]+j*r[1], i*s[0]+j*s[1]
        form = a*u*u-2*m*u*v+b*v*v
        check(form == i*i+4*j*j, "reduced values")
        # b times the squared lattice length equals x+y*sqrt(w).
        x, y = u*u+b*(a*u*u+b*v*v), -2*b*u*v
        check(nonnegative(988*x-243*b*form, 988*y, w), "lower comparison")
        check(nonnegative(247*b*form-243*x, -243*y, w), "upper comparison")
        count += 1
    return r, s, count


def complement(n, p_factors, q_factors):
    p, q = 4*n*n+1, 4*(n+1)**2+1
    m = 4*n*(n+1)+1
    w = p*q
    factors = sorted(p_factors+q_factors)
    check(prod(p_factors) == p and prod(q_factors) == q, "factorization")
    check(len(factors) == len(set(factors)) and all(map(trial_prime, factors)),
          "distinct primes")
    check(w == m*m+4 and m == isqrt(w), "determinant four")
    pairs = []
    count = 0
    for bits in product((0, 1), repeat=len(factors)):
        a = prod(f for f, e in zip(factors, bits) if e)
        b = w//a
        if a >= b:
            continue
        r, s, tests = check_form(a, b, m)
        pairs.append((a, b, r, s))
        count += tests
    check(len(pairs) == 2**(len(factors)-1), "all complementary pairs")
    check(len({s for _, _, _, s in pairs}) == len(pairs), "distinct second rows")
    pairs.sort()
    digest = sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()
    return dict(n=n, p_factors=p_factors, q_factors=q_factors, w=str(w), m=m,
                pairs=len(pairs), both_composite=sum(a>1 and not trial_prime(a)
                and b not in factors for a,b,_,_ in pairs),
                vector_tests=count, sorted_pairs_sha256=digest,
                balanced_pair=pairs[-1])


def strips():
    # The directions are (u,v*sqrt(d))/sqrt(u^2+d*v^2).
    directions = [(1, 0, 1), (3, 4, 1), (1, 1, 2)]
    bands = range(15)
    bounds = (0, 1, 2, 4)
    groups = {(z, j, cap): [] for z in directions for j in bands for cap in bounds}
    limit = 1 << len(bands)
    tested = pairs = 0
    for x in range(-isqrt(limit//4), isqrt(limit//4)+1):
        for y in range(-isqrt(limit), isqrt(limit)+1):
            a = 4*x*x+y*y
            if a >= limit or gcd(x, y) != 1:
                continue
            tested += 1
            for z in directions:
                u, v, d = z
                c = a*(u*u*x*x+d*v*v*y*y)
                e = 2*a*u*v*x*y
                for cap in bounds:
                    if nonnegative(cap*cap*(u*u+d*v*v)-c, -e, d):
                        groups[z, a.bit_length()-1, cap].append((x, y))
    summaries = []
    for cap in bounds:
        maximum = 0
        radius = isqrt(9*cap*cap//2)
        for z, j in product(directions, bands):
            rows = groups[z, j, cap]
            maximum = max(maximum, len(rows))
            for u, v in combinations(rows, 2):
                delta = det(u, v)
                check(abs(delta) <= radius, "strip determinant")
                if delta == 0:
                    check(u == (-v[0], -v[1]), "parallel primitive vectors")
                pairs += 1
            if rows:
                counts = {}
                for v in rows:
                    d = det(rows[0], v)
                    counts[d] = counts.get(d, 0)+1
                check(all(t <= (6 if d else 2) for d,t in counts.items()), "line count")
            check(len(rows) <= 2+12*radius, "dyadic bound")
        summaries.append(dict(B=cap, maximum=maximum, bound=2+12*radius))
    return dict(primitive_rows=tested, directions=directions, dyadic_ranges=len(bands),
                groups=len(groups), determinant_checks=pairs, counts=summaries)


def contrasts():
    even = reduced(2, 4, 2)[2]
    check(even == (2, 0, 2), "even determinant-four form")
    values = []
    for k in (4, 12, 24, 36):
        a = 2**k+1
        b, m = a+4, a+1
        check(a*b-m*m == 2*a-1 and a*b-m*m > 4, "growing determinant")
        # The vector (1,1) has squared length 1/b + a+b - 2 sqrt(ab).
        check(nonnegative(5*b-a-a*b*(a+b)-1, 2*a*b, a*b), "short comparison")
        values.append(a)
    x, y = 1, 1
    for _ in range(18):
        check(x*x-2*y*y == -1 and gcd(x, y) == 1, "Pell vectors")
        a = 4*x*x+y*y
        check(nonnegative(12-a*(x*x+2*y*y), 2*a*x*y, 2), "fixed strip")
        x, y = 3*x+4*y, 2*x+3*y
    return dict(even_reduction=even, short_vector_a=values, pell_directions=18)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    cases = [
        (27, [2917], [3137]),
        (4111, [5, 73, 89, 2081], [13, 17, 29, 61, 173]),
        (19992, [41, 1741, 22397], [97, 101, 293, 557]),
        (31602, [673, 1721, 3449], [53, 241, 257, 1217]),
        (43287, [37, 569, 577, 617], [193, 2357, 16477]),
    ]
    check(len({p for _, f, g in cases for p in f+g}) ==
          sum(len(f+g) for _, f, g in cases), "disjoint test supports")
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Reduced forms for all divisors of five sample products and "
                        "finite strip tests. No enumeration of competing representations.",
                  examples=[complement(*case) for case in cases],
                  strips=strips(), contrasts=contrasts())
    raw = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    out = script.with_suffix(".json")
    if args.check:
        check(out.read_bytes() == raw, "byte comparison")
    else:
        out.write_bytes(raw)
    print("PASS", sum(e["pairs"] for e in result["examples"]), result["strips"]["groups"])


if __name__ == "__main__":
    main()
