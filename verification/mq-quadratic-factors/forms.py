"""Finite checks for fixed-determinant reduction, common equations and strips."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def factors(n):
    out = []
    d = 2
    while d*d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def det(r, s):
    return r[0]*s[1]-r[1]*s[0]


def dot(r, s):
    return r[0]*s[0]+r[1]*s[1]


def eval_form(g, u, v):
    a, h, b = g
    return a*u[0]*v[0]+h*(u[0]*v[1]+u[1]*v[0])+b*u[1]*v[1]


def adj(g):
    return g[2], -g[1], g[0]


def check_reduced(g, C):
    a, h, b = g
    check(0 < a <= b and 2*abs(h) <= a and a*b-h*h == C, "reduced form")
    check(3*a*a <= 4*C and a+b <= C+1, "fixed determinant bounds")


def all_forms(C):
    forms = []
    for a in range(1, isqrt(4*C//3)+1):
        for h in range(-(a//2), a//2+1):
            b, residue = divmod(C+h*h, a)
            if not residue and b >= a:
                g = (a, h, b)
                check_reduced(g, C)
                forms.append(g)
    return forms


def reduce_pair(a, b, m, C):
    # First and second columns of a positively oriented change of basis.
    form = (a, -m, b)
    u, v = (1, 0), (0, 1)
    while True:
        g = eval_form(form, u, u)
        k = (2*eval_form(form, u, v)+g)//(2*g)
        v = (v[0]-k*u[0], v[1]-k*u[1])
        if eval_form(form, v, v) >= g:
            break
        u, v = v, (-u[0], -u[1])
    G = g, eval_form(form, u, v), eval_form(form, v, v)
    check_reduced(G, C)
    r, s = (u[0], v[0]), (u[1], v[1])
    check(det(r, s) == 1 and gcd(*r) == gcd(*s) == 1, "primitive basis")
    H = adj(G)
    check((eval_form(H, r, r), eval_form(H, r, s), eval_form(H, s, s))
          == (b, m, a), "adjugate recovers the pair")
    for row, value in ((r, b), (s, a)):
        check(C*dot(row, row) <= (C+1)*value <= (C+1)**2*dot(row, row),
              "norm bounds from the eigenvalues")
    # G = (C r^t r + (m r-b s)^t (m r-b s))/b.
    z = m*r[0]-b*s[0], m*r[1]-b*s[1]
    check(all(C*r[i]*r[j]+z[i]*z[j] == b*G[i+j]
              for i, j in ((0, 0), (0, 1), (1, 1))), "completed square")
    # ||sqrt(a) r - sqrt(b) s||^2 <= 4(C+1), with exact radical comparison.
    diff = a*dot(r, r)+b*dot(s, s)-4*(C+1)
    coeff = 2*dot(r, s)
    if coeff >= 0:
        check(diff <= 0 or diff*diff <= a*b*coeff*coeff, "row difference")
    else:
        check(diff < 0 and diff*diff >= a*b*coeff*coeff, "row difference")
    return r, s, G


def rows_for_system(m, C, triples):
    # The three coordinates of each symmetric block are (11,12,22).
    first, second = [m, 2, 0], [C//4, 0, 1]
    for r, s, (g, h, v) in triples:
        first.extend((-4*r[0]*s[0], -4*(r[0]*s[1]+r[1]*s[0]), -4*r[1]*s[1]))
        second.extend((-g, -2*h, -v))
    return first, second


def rank(rows):
    pivots = {}
    for original in rows:
        row = list(map(Fraction, original))
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in pivots:
                pivots[i] = [x/row[i] for x in row]
                break
            row = [x-row[i]*y for x, y in zip(row, pivots[i])]
    return len(pivots)


def common_kernel():
    C = 16
    rows, sample, ranks = [], [], []
    for m in range(33, 2001, 2):
        w = m*m+C
        primes = factors(w)
        if len(primes) != 3 or len(set(primes)) != 3:
            continue
        small = sorted(min(d, w//d) for d in primes)
        triples = [reduce_pair(a, w//a, m, C) for a in small]
        rows.extend(rows_for_system(m, C, triples))
        sample.append(m)
        ranks.append(rank(rows))
        if ranks[-1] == 12:
            break
    check(ranks[0] == 2 and ranks[-1] == 12, "common equations on a finite sample")
    return dict(C=C, three_prime_m=sample, ranks=ranks, dimension=12)


def square_coefficients(row, divisors):
    # Coefficients in the radical basis indexed by prime masks.
    out = [0]*len(divisors)
    for i, x in enumerate(row):
        for j, y in enumerate(row):
            out[i ^ j] += x*y*divisors[i & j]
    return out


def projection_example():
    primes = (5, 13, 17)
    t, m, C = len(primes), 33, 16
    n = 1 << t
    vals = [prod(p for j, p in enumerate(primes) if i >> j & 1) for i in range(n)]
    w = vals[-1]
    check(w == m*m+C and all(p % 4 == 1 for p in primes), "integral factors")
    chars = [[(-1)**((u & v).bit_count()) for v in range(n)] for u in range(n)]
    half = [u for u in range(n) if chars[u][-1] == 1]
    for i, j in product(range(n), repeat=2):
        check(sum(row[i]*row[j] for row in chars) == n*int(i == j), "full signs")
        check(sum(chars[k][i]*chars[k][j] for k in half) ==
              len(half)*int(i == j or i+j == n-1), "complementary characters")
    # 8 times the conjugates of the product of the three half-integral factors.
    squares = [square_coefficients(row, vals) for row in chars]
    average = [sum(squares[k][i] for k in half) for i in range(n)]
    check(average == [len(half)*sum(vals)] + [0]*(n-2)+[len(half)*n],
          "averaging over the subgroup fixing the full radical")
    labels = sorted((a, i) for i, a in enumerate(vals) if 1 < a < w//a)
    triples = [reduce_pair(a, w//a, m, C) for a, _ in labels]
    for r, s, G in triples:
        z = s[1]-r[1], r[0]-s[0]
        check(dot(r, z) == dot(s, z) == 1 and gcd(*z) == 1, "exact denominator")
        check(any(gcd(x*x, n*n) == 1 for x in z), "Gram denominator attains 4^t")
    # Real competing integral column with the two cross terms cancelling.
    # Store twice the column to work in the integral radical basis.
    col = []
    for index, sign in ((1, 1), (2, -1)):
        row = [0]*n
        row[index], row[n-1-index] = 1, sign
        col.append(row)
    square = [sum(pair) for pair in zip(*(square_coefficients(y, vals) for y in col))]
    check(square == [4*81]+[0]*(n-1), "two mixed rows represent 9 squared")
    data = [0, 0, 4*81]
    terms, weights, rows = [], [], []
    for (a, index), (r, s, G) in zip(labels, triples):
        u, v = [sum(y[k] for y in col) for k in (index, n-1-index)]
        z = s[1]*u-r[1]*v, -s[0]*u+r[0]*v
        terms.append(dot(r, z)*dot(s, z))
        data.extend((z[0]*z[0], z[0]*z[1], z[1]*z[1]))
        rows.append((a, z, s))
        weights.append(dot(z, z))
    check(terms == [1, -1, 0], "opposite nonzero terms")
    for eq in rows_for_system(m, C, triples):
        check(sum(x*y for x, y in zip(eq, data)) == 0, "one system with A=B=0")
    h = len(triples)
    index = weights.index(max(weights))
    a, z, s = rows[index]
    check(4*81 <= (C+1)*sum(weights), "bounded total after normalization")
    check((w//a)*dot(s, z)**2 <= 2*h*(C+1)*dot(z, z), "strip from the PSD point")
    # A second integral representation, now with A=0 and B<0.
    theta = [m]+[0]*(n-2)+[1]
    translated = theta.copy()
    translated[0] += 4
    radical = [0]*n
    radical[1], radical[-2] = 2, -2
    lhs = square_coefficients(theta, vals)
    lhs[0] += 4*(14**2+10**2)
    rhs = [x+y for x, y in zip(square_coefficients(translated, vals),
                              square_coefficients(radical, vals))]
    check(lhs == rhs, "strictly negative B example")
    r0, s0, G0 = triples[0]
    v = s0[1]+r0[1], -s0[0]-r0[0]
    E, B = 14**2+10**2-4, -2
    point = [0, B, E, v[0]**2, v[0]*v[1], v[1]**2]+[0]*6
    for eq in rows_for_system(m, C, triples):
        check(sum(x*y for x, y in zip(eq, point)) == 0, "strict single-point system")
    check(5+221 == E+m*B < E == eval_form(G0, v, v) <= (C+1)*dot(v, v),
          "sum of both positive contributions")
    check(221*dot(s0, v)**2 <= 2*h*(C+1)*dot(v, v), "strict single-point strip")
    return dict(m=m, C=C, w=w, sign_pairs=n*n, gram_denominator=n*n,
                four_times_mixed_terms=terms, four_times_total_trace=sum(weights),
                old_square=81, selected_a=a, direction_before_normalization=z,
                second_point=dict(A=0, B=B, E=E, sum_of_positive_terms=E+m*B,
                                  direction_before_normalization=v))


def strips():
    # A finite window of primitive rows, grouped by dyadic intervals for sqrt(a).
    primitive = [s for s in product(range(-18, 19), repeat=2) if gcd(*s) == 1]
    directions = ((1, 0), (3, 4), (5, -12))
    groups, values = {}, {}
    num_forms, hits, pairs = 0, 0, 0
    for C in range(4, 65, 4):
        forms = all_forms(C)
        num_forms += len(forms)
        for G in forms:
            H = adj(G)
            for s in primitive:
                a = eval_form(H, s, s)
                j = (a.bit_length()-1)//2
                check(4**j <= a < 4**(j+1), "dyadic range")
                for z in directions:
                    lhs = a*dot(s, z)**2
                    norm = dot(z, z)
                    for B in (0, 1, 2, 4):
                        if lhs <= B*B*norm:
                            key = C, j, z, B
                            groups.setdefault(key, set()).add(s)
                            values.setdefault(key, set()).add(a)
                            hits += 1
    for key, rows in groups.items():
        C, _, _, B = key
        check(len(rows) <= max(2, (10*B+1)**2), "number of primitive rows")
        check(len(values[key]) <= len(all_forms(C))*len(rows), "union over all forms")
        for r, s in combinations(sorted(rows), 2):
            check(abs(det(r, s)) <= 5*B, "strip determinant")
            pairs += 1
    return dict(C_range=[4, 64, 4], reduced_forms=num_forms, primitive_rows=len(primitive),
                directions_before_normalization=directions, tolerances=[0, 1, 2, 4],
                hits=hits, nonempty_groups=len(groups), determinant_checks=pairs,
                max_distinct_values=max(map(len, values.values())))


def polynomial(n):
    m = n**12+1725568*n**6-862382993408
    C = 3*3533626736640**2
    blocks = [(n+e*a)**2+3*b*b for a, b in ((11, 1), (4, 6), (7, 5),
                                               (11, 3), (10, 4), (1, 7))
              for e in (1, -1)]
    check(prod(blocks) == m*m+C, "degree 24 polynomial identity")
    return m, C, blocks


def large_example():
    for n in range(25):
        polynomial(n)
    n = 1365
    m, C, blocks = polynomial(n)
    primes = sorted(p for block in blocks for p in factors(block))
    w = m*m+C
    check(len(primes) == len(set(primes)) == 17 and prod(primes) == w and w % 4 == 1,
          "squarefree odd radicand")
    divisors = [1]
    for p in primes:
        divisors.extend([d*p for d in divisors])
    seen = set()
    pairs = offdiag = 0
    digest = sha256()
    for a in sorted(divisors):
        b = w//a
        if a >= b:
            break
        r, s, G = reduce_pair(a, b, m, C)
        seen.add(G)
        pairs += 1
        offdiag += int(G[1] != 0)
        digest.update((json.dumps((a, b, r, s, G), separators=(",", ":"))+"\n").encode())
    check(pairs == 2**(len(primes)-1) and len(seen) > 1 and offdiag > 0,
          "complete sample with multiple reduced forms")
    return dict(interpolation_points_0_through_24=25, n=n, C=C, m=m, w=w,
                quadratic_factors=blocks, primes=primes, pairs_including_trivial=pairs,
                distinct_reductions=len(seen), off_diagonal_pairs=offdiag,
                first_reductions=sorted(seen)[:3], ordered_pairs_sha256=digest.hexdigest())


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Finite exact samples, without sieve or uniform-window verification.",
                  common_system=common_kernel(), projections=projection_example(),
                  strips=strips(), degree_24=large_example())
    raw = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == raw, "JSON bytes differ")
    else:
        output.write_bytes(raw)
    print("PASS", result["degree_24"]["pairs_including_trivial"], result["strips"]["hits"])


if __name__ == "__main__":
    main()
