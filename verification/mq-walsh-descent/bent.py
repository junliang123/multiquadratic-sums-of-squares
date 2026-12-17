"""Finite affine Walsh obstruction, using exact arithmetic only.

Python 3.10+. The two smaller blocks also have an independent
monic-integrality check by taking relative polynomial norms.
"""
import argparse
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(test, message):
    if not test:
        raise ValueError(message)


def primes_below(limit):
    sieve = bytearray(b"\x01")*limit
    sieve[:2] = bytes(2)
    for i in range(2, isqrt(limit)+1):
        if sieve[i]:
            sieve[i*i:limit:i] = bytes(len(range(i*i, limit, i)))
    return [i for i in range(limit) if sieve[i]]


PRIMES = primes_below(1 << 16)


def prime(n):
    check(1 < n < 1 << 32, "trial division limit")
    for p in PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            return False
    return True


def fresh(n, residue, used):
    n += (residue-n) % 4
    while n in used or not prime(n):
        n += 4
    used.add(n)
    return n


def dot(x, y):
    return (x & y).bit_count() & 1


def walsh(values):
    out = list(values)
    step = 1
    while step < len(out):
        for base in range(0, len(out), 2*step):
            for i in range(base, base+step):
                j = i+step
                out[i], out[j] = out[i]+out[j], out[i]-out[j]
        step *= 2
    return out


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row.bit_length()-1
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


def select_labels(k, exponent, used):
    # Compare a/b to 2^(exponent/2^k), with relative error < 2^(-3k).
    m, eps_den = 1 << k, 1 << (3*k)
    power = m//gcd(exponent, m)
    target = 1 << (exponent//gcd(exponent, m))
    threes = {1 << j for j in range(k)} | {3 << j for j in range(0, k, 2)}
    a, b = {}, {}
    start = 1 << (3*k+10)
    for u in range(1, 2*m):
        b[u] = fresh(start, 1, used)
        start = b[u]+1
        lo, hi = b[u], 2*b[u]
        while lo+1 < hi:
            mid = (lo+hi)//2
            if mid**power < target*b[u]**power:
                lo = mid
            else:
                hi = mid
        a[u] = fresh(hi, 3 if u in threes else 1, used)
        check(target*b[u]**power < a[u]**power, "strict lower ratio")
        check((a[u]*eps_den)**power < target*(b[u]*(eps_den+1))**power,
              "strict upper ratio")
    S = prod(b.values())
    c_primes, c = [], 1
    for p in PRIMES:
        if c > m*S:
            break
        if p % 4 == 1 and p not in used:
            c_primes.append(p)
            used.add(p)
            c *= p
    check(c > m*S and c % 4 == 1, "helper size and residue")
    return a, b, S, c, c_primes


def integral_polynomial(k, radicands, S, signs):
    # P = m^2 (T - S x^2) with entries in the integer radical lattice.
    # e_i = S xor d_(i,1). Products sqrt(e_i e_j) are integer multiples
    # of sqrt(d_(i xor j,0)). No modular Walsh criterion used here.
    m = 1 << k
    e = [S*radicands[m+i]//gcd(S, radicands[m+i])**2 for i in range(m)]
    polynomial = {(1, 0): m*m}
    for i, j in product(range(m), repeat=2):
        g = gcd(e[i], e[j])
        check(e[i]*e[j] == g*g*radicands[i ^ j], "radical product")
        key = (0, i ^ j)
        polynomial[key] = polynomial.get(key, 0)-signs[i]*signs[j]*g
    pair_content = [[gcd(radicands[i], radicands[j]) for j in range(m)] for i in range(m)]
    for bit in range(k):
        # Multiply by the polynomial with the given sign reversed.
        updated = {}
        for (h, i), left in polynomial.items():
            for (l, j), right in polynomial.items():
                key = (h+l, i ^ j)
                coeff = left*right*pair_content[i][j]
                updated[key] = updated.get(key, 0)+(-coeff if j >> bit & 1 else coeff)
        polynomial = {key: val for key, val in updated.items() if val}
        check(all(i % (2 << bit) == 0 for h, i in polynomial), "conjugate cancellation")
    denominator = (m*m)**m
    check(all(c % denominator == 0 for c in polynomial.values()), "integer coefficients")
    coeffs = [polynomial.get((h, 0), 0)//denominator for h in range(m+1)]
    check(coeffs[-1] == 1 and coeffs[-2]*m == -sum(e), "monic and trace")
    digest = sha256(",".join(format(c, "x") for c in coeffs).encode("ascii")).hexdigest()
    return {"degree": m, "largest_coefficient_bits": max(abs(c).bit_length() for c in coeffs),
            "coefficients_hex_sha256": digest}


def block(k, exponent, used):
    a, b, S, c, helper = select_labels(k, exponent, used)
    m, dimension = 1 << k, k+2
    L = 1 << exponent
    words = [prod(a[u]*b[u] for u in a if u >> j & 1) for j in range(k+1)]+[c*S]
    check(all(w % 4 == 1 for w in words), "word residues")
    for i, p in enumerate([a[1 << j] for j in range(k+1)]+[helper[0]]):
        check([j for j, w in enumerate(words) if w % p == 0] == [i], "private primes")
    check(all(sum(w % p == 0 for w in words) >= 2 for p in b.values()), "S shared")
    d = [1]
    for w in words:
        d.extend([t*w//gcd(t, w)**2 for t in d])
    check(len(d) == len(set(d)) == 4*m, "square classes")
    G = [gcd(S, v) for v in d]
    threes = [p for p in a.values() if p % 4 == 3]
    Q = []
    for i, v in enumerate(d):
        count = sum(v % p == 0 for p in threes)
        check(count % 2 == 0 and G[i] % 4 == 1, "quadratic phase parity")
        Q.append((count//2) % 2)
        if i:
            check(v > L*G[i]**2, "single-term lower bound")
        if 0 < i < 2*m:
            check(sum(dot(u, i) for u in a) == m, "number of active labels")
            check((1 << (2*k-1))*v < L*G[i]**2*(1+(1 << (2*k-1))),
                  "single-term upper bound")
        if i >= 2*m:
            check(v*S == c*d[i-2*m]*G[i]**2, "helper identity")
    gram = [sum((sum(words[i] % p == words[j] % p == 0 for p in threes) % 2) << j
                for j in range(dimension)) for i in range(dimension)]
    check(rank(gram) == k, "polar rank")
    for i, j in product(range(4*m), repeat=2):
        value = sum(dot(row, j) for l, row in enumerate(gram) if i >> l & 1) % 2
        check(value == (Q[i ^ j] ^ Q[i] ^ Q[j]), "phase polarization")
    signs = [(-1)**Q[m+i] for i in range(m)]
    spectrum = walsh(signs)
    check(all(abs(v) == 1 << (k//2) for v in spectrum), "flat affine spectrum")

    # The Walsh input is m * (-1)^Q b_I G_I. Independently check all
    # dyadic coordinates by direct character sums in the full space.
    coords = [sum((-1)**(Q[m+i]+dot(t, m+i))*signs[i] for i in range(m))
              for t in range(4*m)]
    check(sorted(coords) == [-m]*2+[0]*(4*m-4)+[m]*2, "dyadic affine support")
    bits = 80
    scale = 1 << bits
    roots = [isqrt((d[i] << (2*bits))//(G[i]**2)) for i in range(m, 2*m)]
    for j, root in enumerate(roots, m):
        check((root*G[j])**2 <= d[j]*scale**2 < ((root+1)*G[j])**2,
              "outward radical interval")
    approx = walsh([s*z for s, z in zip(signs, roots)])
    # Every numerator interval has radius <= m times the dyadic step.
    den = scale*m
    lo, hi = max(map(abs, approx))-m, max(map(abs, approx))+m
    unit = 1 << (3*k//2)
    check(m*lo**2 > L*den**2 and m*(hi*unit)**2 < L*(den*(unit+1))**2,
          "strict house bounds")
    check(all(abs(y) > m and L*(den*(unit-1))**2 < m*((abs(y)-m)*unit)**2
              for y in approx), "every conjugate near its target magnitude")
    if exponent < k:
        check(hi < den, "house less than one")
    check(all((S*d[i]) % G[i]**2 == 0 for i in range(m, 2*m)), "odd integrality")
    labels = [list(a.values()), list(b.values()), helper]
    result = {"k": k, "L": L, "core_words": k+1, "label_pairs": len(a),
              "prime_count": 2*len(a)+len(helper),
              "prime_lists_sha256": sha256(json.dumps(labels).encode("ascii")).hexdigest(),
              "square_classes": len(d), "nonzero_cost_checks": len(d)-1,
              "rank": rank(gram), "polarization_checks": len(d)**2,
              "affine_terms": m, "walsh_nonzeros": sum(bool(v) for v in coords),
              "absolute_flat_spectrum": 1 << (k//2),
              "house_interval": {"lower_numerator": lo, "upper_numerator": hi, "denominator": den}}
    if k <= 4:
        result["monic_for_Sx_squared"] = integral_polynomial(k, d, S, signs)
    return result, S, d, G


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    used = set()
    examples = [block(k, exponent, used) for k in (2, 4, 6) for exponent in (k, k//2)]
    check(len(used) == sum(rec["prime_count"] for rec, S, d, G in examples), "global disjointness")
    cross = 0
    for (_, s, d, g), (_, t, e, h) in zip(examples[:4], examples[2:]):
        for a, b in product((0, 1), repeat=2):
            mask = s**a*t**b
            for i, j in product(range(len(d)), range(len(e))):
                check(gcd(mask, d[i]*e[j]) == g[i]**a*h[j]**b, "two-block factorization")
                cross += 1
    source = Path(__file__)
    record = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
              "scope": ("Exact finite prime, phase, Walsh, house and two-block tests. "
                        "For k=2,4 independently constructs a monic integral annihilator of S*x^2. "
                        "No test of infinite limits or a sum-of-squares length assertion."),
              "blocks": [item[0] for item in examples], "cross_block_checks": cross}
    target = source.with_suffix(".json")
    data = (json.dumps(record, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == data, "stored record or script hash changed")
    else:
        target.write_bytes(data)
    print(record["status"], record["script_sha256"])


if __name__ == "__main__":
    main()
