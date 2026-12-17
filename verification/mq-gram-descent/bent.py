"""Exact finite examples of Gram descent on affine Walsh blocks.

Python 3.10+, standard library. Run without arguments to regenerate bent.json
or with --check to compare the complete record, including the script hash.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path


def require(ok, label):
    if not ok:
        raise ValueError(label)


def primes(limit):
    table = bytearray(b"\x01") * limit
    table[:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if table[i]:
            table[i*i::i] = bytes(len(range(i*i, limit, i)))
    return [i for i, value in enumerate(table) if value]


SMALL = primes(1 << 16)


def prime(n):
    require(1 < n < 1 << 32, "trial division range")
    for divisor in SMALL:
        if divisor*divisor > n:
            break
        if n % divisor == 0:
            return False
    return True


def first_prime(n, residue, used):
    n += (residue - n) % 4
    while n in used or not prime(n):
        n += 4
    return n


def proth(bound, used):
    # Euler witness for N = t 2^h + 1, odd t < 2^h.
    # Each prime factor then has 2^h dividing its predecessor, so N
    # cannot have two prime factors counted with multiplicity.
    h = bound.bit_length()
    for t in range(1, 100000, 2):
        n = (t << h) + 1
        if n in used or any(n % p == 0 for p in SMALL[:80]):
            continue
        if pow(3, n//2, n) == n-1:
            require(t < 1 << h and n > bound and n % 4 == 1, "Proth certificate")
            used.add(n)
            return n, {"odd": t, "shift": h, "base": 3}
    raise ValueError("extend Proth search")


def dot(x, y):
    return (x & y).bit_count() % 2


def walsh(vector):
    return [sum((-1)**dot(i, j)*x for i, x in enumerate(vector))
            for j in range(len(vector))]


def make_labels(k, target, used, small_pool):
    # A group contains all nonzero vectors of one bit length. A single
    # large composite pair in each group suffices to dominate later groups.
    m = 1 << k
    num, den = target.numerator, target.denominator
    triples = {1 << j for j in range(k)} | {3 << j for j in range(0, k, 2)}
    a, b, factors = {}, {}, {}
    tail = 1
    for j in range(k, -1, -1):
        for u in range(1 << j, 2 << j):
            left, right = [], []
            A, B = 1, 1
            while u == 1 << j and A <= m*tail:
                r, s = next(small_pool), next(small_pool)
                if A < B:
                    r, s = s, r
                left.append(r)
                right.append(s)
                A, B = A*r, B*s
            # Obtain the final two primes with the requested ratio by
            # bisection on integer powers, without floating-point roots.
            start = 1 << 23
            while True:
                q = first_prime(start, 1, used)
                lo, hi = 0, 1 << 31
                while lo+1 < hi:
                    mid = (lo+hi)//2
                    if den*(A*mid)**m <= num*(B*q)**m:
                        lo = mid
                    else:
                        hi = mid
                r = first_prime(hi, 3 if u in triples else 1, used | {q})
                if den*(A*r*m**3)**m < num*(B*q*(m**3+1))**m:
                    break
                start = q+1
            a[u], b[u] = A*r, B*q
            factors[u] = [left+[r], right+[q]]
            used.update(left+right+[q, r])
            require(num*b[u]**m < den*a[u]**m, "strict lower ratio")
            require(a[u] % 4 == (3 if u in triples else 1) and b[u] % 4 == 1,
                    "label residues")
        tail *= prod(b[u] for u in range(1 << j, 2 << j))
    return a, b, factors, tail


def quotient_checks(k, a, b, J, m):
    # Inertia vectors on k+1 core words and the last helper word.
    # Factor products for each original vector are grouped at every step.
    pivot = 2*m
    inside = {pivot: J} | {pivot | u: b[u] for u in b}
    outside = dict(a)
    killed = {0, pivot}
    active = prod(b.values())
    require(J > m*active, "initial private quotient")
    log = []
    for j in range(k+1):
        rho = 1 << j
        require(rho not in killed, "nonzero quotient direction")
        inside_class = [v for v in inside if (v ^ rho) in killed]
        outside_class = [v for v in outside if (v ^ rho) in killed]
        group = list(range(rho, 2*rho))
        require(sorted(v ^ pivot for v in inside_class) == sorted(outside_class) == group,
                "actual quotient classes")
        L = prod(inside[v] for v in inside_class)
        G = prod(outside[v] for v in outside_class)
        require(G > m*(active//L) and active % L == 0, "strict Gram ratio")
        killed |= {v ^ rho for v in killed}
        active //= L
        require(active == prod(t for v, t in inside.items() if v not in killed),
                "recomputed active denominator")
        log.append({"class_size": len(group), "G_bits": G.bit_length(),
                    "remaining_bits": active.bit_length()})
    require(active == 1 and len(killed) == 4*m, "complete quotient")
    return log


def example(k, target, used, pool):
    m = 1 << k
    initial = len(used)
    a, b, factors, S = make_labels(k, target, used, pool)
    if k == 2:
        J, cert = proth(m*S, used)
        private = [J]
    else:
        J, private, cert = 1, [], None
        while J <= m*S:
            q = next(pool)
            J *= q
            private.append(q)
            used.add(q)
    prime_list = private + [z for pair in factors.values() for side in pair for z in side]
    require(len(used) == initial+len(prime_list), "squarefree and globally disjoint")
    require(all(prime(q) for q in prime_list if q.bit_length() <= 32), "small factors")
    require(all(q.bit_length() <= 32 or q == J and cert for q in prime_list),
            "all large prime certificates")
    w = J*S
    pivot = private[0]
    core = [prod(a[u]*b[u] for u in a if u >> j & 1) for j in range(k+1)]
    require(all(c % 4 == 1 for c in core+[w]), "all generating residues")
    for u in a:
        for h, side in enumerate(factors[u]):
            for q in side:
                require(sum((d % q == 0) << j for j, d in enumerate(core+[w])) == u+2*m*h,
                        "prime inertia from generating words")
    require(all(gcd(c, J) == 1 for c in core), "helper inertia")
    steps = quotient_checks(k, a, b, J, m)
    d = [1]
    for word in core:
        d += [v*word//gcd(v, word)**2 for v in d]
    c = [w*v//gcd(v, w)**2 for v in d]
    require(len(set(c+d)) == 4*m and all(v % pivot == 0 for v in c),
            "independent words and pivot set")
    for v in range(1, 2*m):
        active = [u for u in a if dot(u, v)]
        require(len(active) == m and d[v] == prod(a[u]*b[u] for u in active),
                "core weight and radical")
        ratio = Fraction(c[v], w)
        require(target < ratio < target*Fraction(m**3+1, m**3)**m < 2*target,
                "cost range")
        if target <= Fraction(1, 2):
            require(c[v] < w, "nonminimal designated word")
    # All support terms of y/sqrt(c_r) survive for every r. The
    # quotient denominator c_r/pivot times its square is y^2/pivot.
    for r in range(2*m):
        require(len({gcd(c[r], v) for v in c[m:]}) == m, "projection onto candidate")
        require({c[r]*v//gcd(c[r], v)**2 for v in c[m:]} == {d[r ^ i] for i in range(m, 2*m)},
                "full support after changing the designated word")
    # Direct check on y = sum sign * sqrt(c_v)/m, using its actual
    # radical phase, independently of the old S-type formula.
    threes = [q for q in prime_list if q % 4 == 3]
    eta = []
    for i in range(m, 2*m):
        nd = sum(d[i] % q == 0 for q in threes)
        nc = sum(c[i] % q == 0 for q in threes)
        require(nd == nc and nd % 2 == 0, "common phases")
        eta.append((-1)**(nd//2))
    require(all(v*v == m for v in walsh(eta)), "bent signs")
    coords = [sum(eta[j]**2*(-1)**dot(h, 3*m+j) for j in range(m)) for h in range(4*m)]
    require(sorted(coords) == [-m]*2+[0]*(4*m-4)+[m]*2, "integral Walsh data")
    unit = 1 << 100
    ticks = [isqrt(v*unit**2//w) for v in c[m:]]
    for z, v in zip(ticks, c[m:]):
        require(z*z*w <= v*unit**2 < (z+1)**2*w, "certified radical interval")
    spectrum = walsh([s*t for s, t in zip(eta, ticks)])
    err_den = 1 << (3*k//2)
    lo, hi, divisor = max(map(abs, spectrum))-m, max(map(abs, spectrum))+m, unit*m
    require(m*lo**2 > target*divisor**2 and
            m*(hi*err_den)**2 < target*(divisor*(err_den+1))**2,
            "strict height ratios")
    require(hi**2*w < 4*divisor**2*min(c), "height for every choice of pivot word")
    return {"k": k, "m": m, "L": str(target), "labels": len(a),
            "J_prime_count": len(private), "J_proth": cert, "S_bits": S.bit_length(),
            "J_bits": J.bit_length(), "prime_count": len(prime_list),
            "prime_lists_sha256": sha256(json.dumps([factors, private]).encode()).hexdigest(),
            "steps": steps, "pivotal_words": len(c), "affine_terms": m,
            "smallest_pivot_is_designated": min(c) == w,
            "height_over_sqrt_w": {"lower": lo, "upper": hi, "denominator": divisor}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    used = set()
    pool = (q for q in primes(1 << 19) if q > 100 and q % 4 == 1 and q not in used)
    examples = [example(k, L, used, pool) for k in (2, 4)
                for m in [1 << k] for L in (Fraction(m), Fraction(2), Fraction(1, 64),
                                            Fraction(1, m**m))]
    result = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "scope": ("Exact grouped Gram quotients, pivot projections, affine signs, "
                        "dyadic coordinates and height bounds on finite blocks. "
                        "No verification of infinite limits or Gram uniqueness."),
              "total_distinct_primes": len(used), "cases": examples}
    target = Path(__file__).with_suffix(".json")
    data = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    if args.check:
        require(target.read_bytes() == data, "record changed")
    else:
        target.write_bytes(data)
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
