"""Exact ternary-lattice and congruence checks. Python 3.10+ standard library."""
import argparse
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise ValueError(message)


def factors(n):
    result = []
    for p in range(2, isqrt(n)+1):
        while n % p == 0:
            result.append(p)
            n //= p
    if n > 1:
        result.append(n)
    return result


def add(x, r, y):
    return tuple(a+r*b for a, b in zip(x, y))


def scale(x, r):
    return tuple(r*a for a in x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def weight(x, y):
    # Integral coordinates for (a, sqrt(2) b, c).
    return dot(x, y)+x[1]*y[1]


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b*f-c*e, c*d-a*f, a*e-b*d


def form(z, t):
    a, b, c = z
    return 4*a+4*t*b+t*t*c


def closest(x, y):
    check(y > 0, "positive divisor")
    return (2*x+y)//(2*y)


def centered(x, L):
    return x-L*closest(x, L)


def gcd_coeffs(a, b):
    """Return g,x,y with xa+yb=g>=0."""
    if not b:
        return abs(a), (1 if a >= 0 else -1), 0
    g, x, y = gcd_coeffs(b, a % b)
    return g, y, x-(a//b)*y


def complete(z, L, t, r):
    # Coordinates in (L,0,0), (-t,1,0), (-r,0,1).
    a, b, c = z
    h = (a+t*b+r*c)//L
    check(h*L == a+t*b+r*c, "first vector coordinates")
    d, x, y = gcd_coeffs(h, b)
    if not d:
        check(abs(c) == 1, "primitive axial vector")
        return (L, 0, 0), (-t, 1, 0)
    g, p, q = gcd_coeffs(d, c)
    check(g == 1 and h*x+b*y == d and p*d+q*c == 1, "primitive first vector")
    # In the plane of (h,b,0)/d and (0,0,1), (d,c),(-q,p)
    # have determinant one. The other column is (-y,x,0).
    return (-y*L-t*x, x, 0), (-q*(h//d)*L+t*q*(b//d)-r*p, -q*(b//d), p)


def shortest(L, t, r):
    # A cube of (n+1)^3 > L points gives a difference of squared
    # weighted norm <= 4*n*n. Enumerate b,c and the closest a.
    n = 1
    while (n+1)**3 <= L:
        n += 1
    winner, minimum = (L, 0, 0), L*L
    for b in range(-2*n, 2*n+1):
        for c in range(1 if b == 0 else 0, 2*n+1):
            tail = 2*b*b+c*c
            if tail >= minimum or tail > 4*n*n:
                continue
            a = centered(-t*b-r*c, L)
            if a*a+tail < minimum:
                winner, minimum = (a, b, c), a*a+tail
    check(minimum <= 4*n*n, "short-vector search radius")
    return winner


def basis_data(L, t):
    r = (pow(4, -1, L)*t*t) % L
    x = shortest(L, t, r)
    y, z = complete(x, L, t, r)
    n = weight(x, x)

    def projected(v, w):
        return n*weight(v, w)-weight(v, x)*weight(w, x)

    # Two-dimensional Gauss reduction in the projection perpendicular to x.
    while True:
        if projected(z, z) < projected(y, y):
            y, z = z, y
        d, s = projected(y, y), projected(y, z)
        if 2*abs(s) <= d:
            break
        z = add(z, -closest(s, d), y)
    normal = cross(x, y)
    if dot(normal, z) < 0:
        z = scale(z, -1)
    check(dot(normal, z) == L and all(form(v, t) % L == 0 for v in (x, y, z)),
          "actual lattice basis")
    # h_1^2=n, h_2^2=d/n, h_3^2=2L^2/d. The Euclidean normal
    # to weighted coordinates is (A, B/sqrt(2), C).
    A, B, C = normal
    check(2*A*A+B*B+2*C*C == d, "dual length")
    check(4*d >= 3*n*n and 8*L*L*n >= 3*d*d, "successive projection bounds")
    check((B-A*t) % L == (4*C-A*t*t) % L == 0, "dual congruence")
    return x, y, z, n, d, normal


def nearest_plane(data, L, t, M):
    x, y, z, n, d, normal = data
    # Work throughout with the doubled target and exact integer residuals.
    target = (M, 0, M)
    err = add(target, -2*closest(dot(normal, target), 2*L), z)
    ystar = add(scale(y, n), -weight(x, y), x)
    err = add(err, -2*closest(weight(ystar, err), 2*d), y)
    err = add(err, -2*closest(weight(err, x), 2*n), x)
    diff = add(target, -1, err)
    check(all(a % 2 == 0 for a in diff), "lattice point doubled")
    u, v, f = (a//2 for a in diff)
    check(form((u, v, f), t) % L == 0, "rounded lattice membership")
    check(weight(err, err)*n*d <= n*n*d+d*d+2*L*L*n, "rounding error")
    if 74*L*L < 9*d*M*M:
        check(weight(err, err) < M*M and 0 < u < M and 0 < f < M and v*v < u*f,
              "strictly positive definite witness")
        return "nearest"
    check(3*n*M < 10*L, "exceptional short vector")
    return "exception"


def dual_certificate(data, L, t, M):
    A, B, C = data[-1]
    if A < 0:
        A, B, C = -A, -B, -C
    g = gcd(A, L)
    ell = L//g
    check(A > 0 and g < L and B % g == C % g == 0, "dual content")
    a, b, c = A//g, B//g, C//g
    check(gcd(a, ell) == 1 and (a*t-b) % ell == (a*t*t-4*c) % ell == 0,
          "primitive dual relations")
    delta = b*b-4*a*c
    check(delta % ell == 0 and 9*M*M*g*g*abs(delta) <= 74*L*L, "dual discriminant")
    if delta:
        check(M*M < 9*L, "vanishing above threshold")
        if len(set(factors(L))) == len(factors(L)):
            check(c != 0, "nonzero signed product")
        return "nonzero_discriminant"
    divisor = gcd(2*a, b)
    x, y = 2*a//divisor, b//divisor
    d = a//(x*x)
    check((a, b, c) == (d*x*x, 2*d*x*y, d*y*y) and (t*x-2*y) % ell == 0,
          "rank one dual parametrization")
    u, v, f = g*y*y, -g*x*y, g*x*x
    check(u*f == v*v and f > 0 and form((u, v, f), t) % L == 0,
          "rank one congruence")
    check(9*M*M*(u+f)**2 <= 37*L*L, "rank one size bound")
    if M*M >= 9*L:
        check(max(u, f) <= M, "full-cover witness")
    if max(u, f) > M:
        return "large_rank_one"
    return "proper_content" if g > 1 else "primitive_rank_one"


def direct(L, t, M):
    # Exhaust f,v, then choose the largest u in [0,M] in the prescribed
    # residue class. Increasing u cannot destroy either positivity condition.
    semidefinite = False
    r = (pow(4, -1, L)*t*t) % L
    for f in range(M+1):
        radius = isqrt(M*f)
        for v in range(-radius, radius+1):
            u = M-(M+t*v+r*f) % L
            if u < 0 or u+f == 0:
                continue
            if v*v < u*f:
                return True, True
            if v*v == u*f:
                semidefinite = True
    return semidefinite, False


def crt_checks(L, X):
    primes = factors(L)
    check(len(primes) == len(set(primes)), "squarefree CRT model")
    total, root_sum, content = 0, 0, 0
    union = set()
    for z in product(range(-X, X+1), repeat=3):
        if z <= (0, 0, 0):
            continue
        d = gcd(*z, L)
        roots = {t for t in range(L) if form(z, t) % L == 0}
        local = [sum(form(z, t) % p == 0 for t in range(p)) for p in primes]
        check(prod(local) == len(roots) <= d*(2**len(primes)), "content root count")
        if d > 1:
            content += 1
        total += 1
        root_sum += len(roots)
        union |= roots
    check(4*root_sum <= 65*(2**len(primes))*X**3, "signed ternary count")
    return {"L": L, "X": X, "sign_classes": total, "nontrivial_content": content,
            "sum_of_roots": root_sum, "positions": len(union)}


def model(L):
    info = [basis_data(L, t) for t in range(L)]
    fact = factors(L)
    prime = len(fact) == 1
    squarefree = len(fact) == len(set(fact))
    cube = 1
    while (cube+1)**3 <= L:
        cube += 1
    sizes = sorted({1, max(1, cube//2), cube, cube+1, isqrt(L), isqrt(9*L-1)+1})
    rows = []
    for M in sizes:
        branches = {}
        semis, positives, forced = set(), set(), set()
        for t, data in enumerate(info):
            outcome = nearest_plane(data, L, t, M)
            if outcome == "exception" and M >= 4:
                outcome = dual_certificate(data, L, t, M)
            branches[outcome] = branches.get(outcome, 0)+1
            psd, pd = direct(L, t, M)
            if psd:
                semis.add(t)
            if pd:
                positives.add(t)
            if outcome == "nearest":
                check(pd, "direct check of positive witness")
            if outcome in ("primitive_rank_one", "proper_content"):
                check(psd, "direct check of rank one witness")
        for x in range(1, isqrt((L-1)//M)+1):
            if gcd(x, L) != 1:
                continue
            for y in range(1, isqrt((L-1)//M)-x+1):
                if gcd(x, y) != 1:
                    continue
                t = (2*y*pow(x, -1, L)) % L
                check(t not in positives and (t in semis) == (max(x, y)**2 <= M),
                      "rational kernel obstruction and converse")
                forced.add(t)
        if M*(isqrt(M)+2)**2 < L:
            check((2*(isqrt(M)+1)) % L not in semis, "uncovered position")
        if M*M >= 9*L:
            check(len(semis) == L, "full semidefinite coverage")
        if squarefree:
            check((L-len(positives))**2*M**3 <= 10000*(4**len(fact))*L**3,
                  "primal density lower bound")
        if prime and M < L:
            check(144*M*(L-len(positives)) >= L, "positive omissions lower bound")
            if M*M >= 9*L:
                check((L-len(positives))**2*M*M <= 37*L*L, "dual omissions upper bound")
        rows.append({"M": M, "integer_psd": len(semis), "integer_pd": len(positives),
                     "rational_obstructions": len(forced), "branches": branches})
    return {"L": L, "factors": fact, "residue_classes": L, "rows": rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    crt = [crt_checks(L, 6) for L in (15, 35, 105, 107)]
    examples = [model(L) for L in (9, 27, 45, 105, 225, 257, 1009)]
    totals = {}
    for case in examples:
        for row in case["rows"]:
            for name, count in row["branches"].items():
                totals[name] = totals.get(name, 0)+count
    check({"nearest", "proper_content", "nonzero_discriminant"} <= totals.keys(),
          "coverage of principal proof cases")
    result = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "scope": ("Exact finite CRT counts, weighted projected bases, nearest-plane and "
                        "dual certificates, with independent integer PSD and PD searches. "
                        "No test of all totally real fields, asymptotics or representation lifting."),
              "crt": crt, "bases": sum(item["L"] for item in examples),
              "residue_size_pairs": sum(totals.values()), "branches": totals, "models": examples}
    target = Path(__file__).with_suffix(".json")
    data = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == data, "output or script bytes changed")
    else:
        target.write_bytes(data)
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
