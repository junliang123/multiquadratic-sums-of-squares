"""Exact variable-determinant lattice checks and integral competitors."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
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


def odd_origin(w):
    m = isqrt(w)
    m -= 1-m % 2
    check(m*m < w < (m+2)**2 and w % 4 == 1, "origin")
    return m


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def norm(x):
    return dot(x, x)


def add(x, y, scale=1):
    return x[0]+scale*y[0], x[1]+scale*y[1]


def sign(pair, w):
    # Exact sign of x+y*sqrt(w). No floating point approximation is used.
    x, y = pair
    if not y:
        return (x > 0)-(x < 0)
    if y < 0:
        return -sign((-x, -y), w)
    return 1 if x >= 0 or y*y*w > x*x else -1


def nearest(numer, denom, w):
    if sign(numer, w) < 0:
        return -nearest((-numer[0], -numer[1]), denom, w)
    lo, hi = 0, 1
    while sign(add(numer, denom, -hi), w) >= 0:
        lo, hi = hi, hi*2
    while hi-lo > 1:
        k = (lo+hi)//2
        if sign(add(numer, denom, -k), w) >= 0:
            lo = k
        else:
            hi = k
    return lo+int(sign(add(add(numer, numer), denom, -2*lo-1), w) > 0)


def basis(a, b, m):
    w, C = a*b, a*b-m*m

    def inner(u, v):
        # b times the Euclidean scalar product of the two lattice images.
        return ((1+w)*u[0]*v[0]+b*b*u[1]*v[1],
                -b*(u[0]*v[1]+u[1]*v[0]))

    u, v = (1, 0), (0, 1)
    while True:
        first = inner(u, u)
        check(sign(first, w) > 0, "positive length")
        v = add(v, u, -nearest(inner(u, v), first, w))
        second = inner(v, v)
        if sign(add(second, first, -1), w) >= 0:
            break
        u, v = v, (-u[0], -u[1])
    cross = inner(u, v)
    check(all(sign(add(first, cross, k), w) >= 0 for k in (-2, 2)), "reduced")
    r, s = (u[0], v[0]), (u[1], v[1])
    check(r[0]*s[1]-r[1]*s[0] == 1 and gcd(*r) == gcd(*s) == 1, "basis")
    # Smallest dyadic inverse tolerance R >= 4 with lambda_1 >= 1/R.
    R = 4
    while sign(add((-b, 0), first, R*R), w) < 0:
        R *= 2
    check(sign(add((2*b*R*R, 0), add(first, second), -1), w) >= 0,
          "Frobenius norm")
    for row, value in ((r, b), (s, a)):
        check(value <= 4*R*R*norm(row) and norm(row) <= 4*R*R*value,
              "both row bounds")
    G = tuple(a*x[0]*y[0]+b*x[1]*y[1]-m*(x[0]*y[1]+x[1]*y[0])
              for x, y in ((u, u), (u, v), (v, v)))
    check(G[0]*G[2]-G[1]**2 == C and G[0]+G[2] <= (2*C+10)*R*R, "form")
    for i, j in ((0, 0), (0, 1), (1, 1)):
        check(b*G[i+j] == C*r[i]*r[j]+(m*r[i]-b*s[i])*(m*r[j]-b*s[j]),
              "completed square")
    return R, r, s, G


def all_pairs(primes):
    w = prod(primes)
    m = odd_origin(w)
    divisors = [1]
    for p in primes:
        divisors.extend([d*p for d in divisors])
    pairs = {}
    for a in sorted(divisors):
        b = w//a
        if 1 < a < b:
            pairs[a] = basis(a, b, m)
    check(len(pairs) == 2**(len(primes)-1)-1, "all nontrivial complements")
    return w, m, pairs


def gram_entry(G, z):
    return G[0]*z[0]**2+2*G[1]*z[0]*z[1]+G[2]*z[1]**2


def change(r, s, u, v):
    z = s[1]*u-r[1]*v, -s[0]*u+r[0]*v
    check(dot(r, z) == u and dot(s, z) == v, "coordinate recovery")
    return z


def check_equations(w, m, K, N, R, A, B, E, mixed, energy, diagonal, trace):
    C = w-m*m
    check(m*A+2*B == 4*mixed, "linear coefficient")
    check(4*E+C*A == 4*energy, "constant coefficient")
    check(E+2*K*B+K*K*A <= N, "old norm inequality")
    check(0 <= 4*diagonal == 4*E+(w+m*m)*A+4*m*B, "sum identity")
    H = N*(K+2)**2
    check(abs(A) <= 4*H and abs(B) <= 7*H and abs(E) <= 9*H, "scalar bounds")
    check(0 <= trace <= 4*R*R*H, "sum of coordinate traces")


def positive_A(w, m, a, data):
    # (1+sqrt(w))^2 = (sqrt(a)+sqrt(b))^2 + (a-1)(b-1) copies of 1.
    b, K, N = w//a, (m-1)//2, 4
    R, r, s, G = data
    z = change(r, s, 1, 1)
    copies = (a-1)*(b-1)
    check(1+w == a+b+copies, "actual scalar identity")
    check_equations(w, m, K, N, R, 4, 2*(1-m), (1-m)**2-copies,
                    1, gram_entry(G, z), a+b, norm(z))
    # Each branch has an equality of pairs of radical coefficients.
    for e in (-1, 1):
        rhs = (copies+a+b, 2*e)
        check(rhs == (1+w, 2*e), "two branches")
        cap = N*(K+2)**2*(w if e == 1 else 1)
        check(sign((cap-rhs[0], -rhs[1]), w) >= 0, "branch bound")


def survey():
    hist, digest = {}, sha256()
    blocks = total = 0
    max_C, max_G, max_R = 0, 0, 0
    boundary = []
    extra = [a*(a+4) for a in (1009, 65537, 1000001)]
    for w in list(range(5, 4098, 4))+extra:
        primes = factors(w)
        if len(set(primes)) != len(primes):
            check(w not in extra, "squarefree boundary example")
            continue
        _, m, pairs = all_pairs(primes)
        blocks += 1
        max_C = max(max_C, w-m*m)
        R = max((data[0] for data in pairs.values()), default=4)
        max_R = max(max_R, R)
        hist[R] = hist.get(R, 0)+1
        for a, data in pairs.items():
            positive_A(w, m, a, data)
            total += 1
            max_G = max(max_G, data[3][0]+data[3][2])
            digest.update((json.dumps((w, m, a, data), separators=(",", ":"))+"\n").encode())
        if w in extra:
            a = isqrt(w)-1
            check(a*(a+4) == w and m == a and pairs[a][0] > 4, "thin boundary pair")
            boundary.append(dict(a=a, b=a+4, C=4*a, pair_inverse_rho=pairs[a][0],
                                 block_inverse_rho=R))
    return dict(range_inclusive=[5, 4097], extra=boundary, blocks=blocks,
                positive_A_pairs=total, block_inverse_rho_histogram=hist, max_C=max_C,
                max_form_trace=max_G, max_inverse_rho=max_R, basis_sha256=digest.hexdigest())


def signs(primes):
    # The competitor is the full orbit of prod((1+sqrt(p))/2).
    check(all(p % 4 == 1 and factors(p) == [p] for p in primes), "odd split primes")
    w, m, pairs = all_pairs(primes)
    n = 1 << len(primes)
    N = prod((p+1)//2 for p in primes)
    R = max((data[0] for data in pairs.values()), default=4)
    projected = []
    for mask in range(n):
        # Project the square over the subgroup fixing sqrt(w)
        # and over its opposite coset. Clear the denominator n^2.
        pos = neg = 0
        for flip in range(n):
            entry = (-1)**((flip & mask).bit_count())
            if flip.bit_count() % 2:
                neg += entry
            else:
                pos += entry
        check(pos == (n//2)*int(mask in (0, n-1)), "subgroup projection")
        check(neg == (n//2)*(int(mask == 0)-int(mask == n-1)), "other branch")
        coefficient = prod(2 if mask >> i & 1 else p+1 for i, p in enumerate(primes))
        projected.append((pos*coefficient, neg*coefficient))
    # All mixed coordinate Grams have numerator inv(P) inv(P)^t and denominator n.
    trace_num = energy_num = diagonal_num = 0
    for a, (_, r, s, G) in pairs.items():
        b = w//a
        for u, v in ((1, 0), (0, 1)):
            z = change(r, s, u, v)
            trace_num += norm(z)
            energy_num += gram_entry(G, z)
            diagonal_num += a*u*u+b*v*v
        for e in (1, -1):
            z = change(r, s, 1, e)
            check(gcd(*z) == 1 and any(gcd(n, x) == 1 for x in z), "row denominator")
    check(n*N == 1+w+diagonal_num, "full orbit equals N unit squares")
    # R0=(1-m*sign(w))/n, V=2*sign(w)/n on each row.
    for i, e in enumerate((1, -1)):
        lhs = projected[0][i], projected[-1][i]
        rhs = (n//2)*(1+w+diagonal_num), (n//2)*e*(2+2*len(pairs))
        check(lhs == rhs, "branch Parseval")
    A, B, E = F(-4, n), F(2*m, n), N-F(1+m*m, n)
    for K in (0, 2, 17):
        check_equations(w, m, K, N, R, A, B, E, 0, F(energy_num, n),
                        F(diagonal_num, n), F(trace_num, n))
    return dict(t=len(primes), w=w, N=N, nontrivial_pairs=len(pairs), inverse_rho=R,
                radical_row_denominator=n, coordinate_trace_times_denominator=trace_num)


def zero_A_and_grid():
    w, m, pairs = all_pairs([5, 13, 17])
    h = len(pairs)
    R = max(data[0] for data in pairs.values())
    # Two half-integral rows with opposite mixed terms represent 9 squared.
    trace = energy = diagonal = mixed = 0
    for a, e in ((5, 1), (13, -1)):
        _, r, s, G = pairs[a]
        z = change(r, s, 1, e)
        trace += norm(z)
        energy += gram_entry(G, z)
        mixed += e
        diagonal += a+w//a
    check((diagonal, mixed) == (4*81, 0), "cancellation example")
    check_equations(w, m, 0, 81, R, 0, 0, 81, 0, F(energy, 4),
                    F(diagonal, 4), F(trace, 4))
    # theta^2+14^2+10^2=(theta+2)^2+(sqrt(5)-sqrt(221))^2.
    a, b = 5, 221
    _, r, s, G = pairs[a]
    z = change(r, s, 1, -1)
    T = norm(z)
    check_equations(w, m, 0, 296, R, 0, -2, 292, -1, gram_entry(G, z), a+b, T)
    # Approximate D=z/sqrt(T), v=sqrt(2/T), E=292/T by a rational mesh.
    mesh = 2**40
    approx = tuple(F((1 if x >= 0 else -1)*isqrt((mesh*x)**2//T), mesh) for x in z)
    v = F(isqrt(2*mesh*mesh//T), mesh)
    E = F(292*mesh//T, mesh)
    errors = [abs(E-F(292, T)), abs(v*v-F(2, T))]
    errors.extend(abs(approx[i]*approx[j]-F(z[i]*z[j], T)) for i in range(2)
                  for j in range(2))
    bound = (16*h+2)*w*R*R
    D = a*dot(r, approx)**2+b*dot(s, approx)**2
    check(max(errors)*bound <= 1, "mesh tolerance")
    check(F(1, 2) <= norm(approx) <= 2 and abs(D-E+m*v*v) <= 1,
          "perturbed diagonal identity")
    check(b*dot(s, approx)**2 <= 4*h*(E+1)*norm(approx), "widened strip")
    return dict(w=w, inverse_rho=R, zero_B_old_square=81, negative_B_point=[0, -2, 292],
                unnormalized_trace=T, mesh_denominator=mesh, tolerance_denominator=bound,
                max_coordinate_error=str(max(errors)), strip_direction=list(map(str, approx)))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    primes = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89)
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Exact finite lattice and competitor tests, not a density calculation.",
                  survey=survey(), orbit_primes=primes,
                  negative_A_orbits=[signs(primes[:i]) for i in (1, 2, 3, 5, 8, 10)],
                  grid=zero_A_and_grid())
    raw = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == raw, "byte comparison")
    else:
        output.write_bytes(raw)
    print("PASS", result["survey"]["positive_A_pairs"], result["grid"]["w"])


if __name__ == "__main__":
    main()
