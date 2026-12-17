"""Finite exact tests for mq-short-shift.md. Python 3.10+ standard library.

All comparisons of square roots use integer squares. The box enumeration
does not cover arbitrary fields, denominators or representation lengths.
"""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p)+1))


def length(t):
    return (isqrt(2*t)+1) << t


def divisors(primes):
    values = [(1, 1)]
    for p in primes:
        values += [(m*p, -sign) for m, sign in values]
    return values


def interval_tests():
    primes = (3, 5, 7, 11, 13, 17, 19, 23)
    tested = nonpositive = exact_density = 0
    for n, _ in divisors(primes):
        factors = [p for p in primes if n % p == 0]
        ds = divisors(factors)
        t, phi = len(factors), prod(p-1 for p in factors)
        L = length(t)
        check(n*n <= phi**2*(2*t+1) and L*phi >= n*(1 << t), "density lower bound")
        check(L <= 4**t, "length comparison")
        starts = (range(n) if n <= 128 else
                  (-n-3, -n//2, -L, -L//2, -3, 0, 1, L+7, n//2, n-3, n+5))
        for start in starts:
            # d | 2k+1 iff k is congruent to (d-1)/2 modulo d.
            count = sum(sign*((start+L-1-(d-1)//2)//d - (start-1-(d-1)//2)//d)
                        for d, sign in ds)
            brute = sum(gcd(2*k+1, n) == 1 for k in range(start, start+L))
            check(count == brute and count > 0, "interval has a coprime odd integer")
            check(abs(n*count-L*phi) < n*(1 << t), "strict inclusion-exclusion error")
            tested += 1
            nonpositive += int(start < 0)
            exact_density += int(n*count == L*phi)
    first = [p for p in range(3, 164, 2) if prime(p)]
    check(len(first) == 37 and prod(first) > 2**210 > length(37)**5, "primorial base")
    check(all(length(t)**5 < 2**200 for t in range(37)), "small omega range")
    for t in range(37, 1025):
        check(9*length(t+1) <= 20*length(t), "step ratio")
        check(20**5 < (2*t+3)*9**5, "step prime exceeds fifth power")
    return {"primes": primes, "squarefree_moduli_including_one": 1 << len(primes),
            "intervals": tested, "negative_starts": nonpositive, "exact_density": exact_density,
            "odd_primorial_through_163": prod(first), "step_ratios_through_t": 1024}


def nearest_shift(P, W, lam, t):
    # The nearest admissible point is one of the two odd multiples bracketing
    # sqrt(PW) after excluding the forbidden residue classes.
    w, L = P*W, length(t)
    m = isqrt(w)//lam
    below = m if m % 2 else m-1
    above = below+2
    skipped = 0
    while gcd(lam*below, W) != lam:
        below -= 2
        skipped += 1
    while gcd(lam*above, W) != lam:
        above += 2
        skipped += 1
    lo, hi = lam*below, lam*above
    check(hi-lo <= 2*lam*L and lo < hi, "gap bound")
    c = abs(hi if lo+hi <= 0 or 4*w > (lo+hi)**2 else lo)
    check(c > 0 and c % 2 == 1 and gcd(c, W) == lam, "prescribed gcd")
    check((c+lam*L)**2 > w and (c <= lam*L or (c-lam*L)**2 < w), "centered window")
    return c, skipped


def centered_tests():
    primes = (3, 5, 7, 11, 13, 17)
    checked = skipped = below = above = 0
    for W, _ in divisors(primes):
        factors = [p for p in primes if W % p == 0]
        for lam, _ in divisors(factors):
            t = sum(lam % p != 0 for p in factors)
            for P in (19, 23, 29, 31, 37, 41):
                if P*W % 4 != 1:
                    continue
                c, count = nearest_shift(P, W, lam, t)
                check((c*c-P*W) % 4 == 0, "integrality at two")
                checked += 1
                skipped += int(count > 0)
                below += int(c*c < P*W)
                above += int(c*c > P*W)
    check(min(below, above, skipped) > 0, "gaps and both sides tested")
    return {"old_primes": primes, "new_primes": [19, 23, 29, 31, 37, 41],
            "tested": checked, "below": below, "above": above,
            "at_least_one_forbidden_neighbor": skipped}


def valuations():
    count, mismatch = 0, 0
    # A, W, lam are local indicator bits. x is twice the valuation of V.
    for A, W, lam in product(range(2), repeat=3):
        if A*W or lam > W:
            continue
        for vc, x in product(range(4), range(-7, 8)):
            valid = x >= -A-W and x+2*vc >= -A
            check(valid == (x >= -A-W*int(vc > 0)), "exact local intersection")
            prescribed = W*int(vc > 0) == lam
            if prescribed:
                check(valid == (x >= -A-lam), "target type")
            else:
                mismatch += int(valid != (x >= -A-lam))
            count += 1
    check(mismatch > 0, "the gcd restriction matters")
    return {"tests": count, "wrong_gcd_type_mismatches": mismatch,
            "twice_valuation_range": [-7, 7], "valuation_of_c_range": [0, 3]}


def gram_box():
    # Over Q, w=P, a=W=lam=1. The parity condition ensures the coordinates
    # (Z+sqrt(w)*V)/2 are integral. Compare both squared-norm coefficients.
    vectors = list(product(range(-5, 6), repeat=2))
    rows = [(z, v, sum(x*x for x in z), sum(x*y for x, y in zip(z, v, strict=True)),
             sum(y*y for y in v)) for z, v in product(vectors, repeat=2)
            if all((x-y) % 2 == 0 for x, y in zip(z, v, strict=True))]
    by_cross = {}
    for z, v, zz, zv, vv in rows:
        by_cross.setdefault(zv, []).append((z, v, zz, vv))
    counts = Counter()
    for w, c, g in product((5, 13, 17, 21, 29, 33, 41, 65), (1, 3, 5, 7, 9), (0, 1, 2, 4, 5)):
        check(w % 4 == c*c % 4 == 1, "odd integral model")
        strict = max(1, g)*abs(c*c-w) < w
        counts["parameter_triples"] += 1
        for z, v, zz, vv in by_cross.get(c*g, []):
            if zz+w*vv != (c*c+w)*g:
                continue
            D = vv-g
            det = zz*vv-(c*g)**2
            check(det == D*((c*c-w)*g-w*D) >= 0, "Gram determinant")
            check(w*abs(D) <= g*abs(c*c-w), "exact deviation bound")
            proportional = all(x == c*y for x, y in zip(z, v, strict=True))
            check(proportional == (D == 0), "forced proportionality")
            if strict:
                check(proportional, "recovery in strict range")
                counts["strict_recoveries"] += 1
            counts["matching_outputs"] += 1
            counts["nonzero_D_outside_strict_range"] += int(D != 0)
            counts["nonzero_D_at_deviation_bound"] += int(D != 0 and det == 0)
    check(all(counts.values()), "nontrivial Gram cases")
    return {"integer_box": [-5, 5], "rows": 2, "parity_matched_pairs": len(rows),
            "w": [5, 13, 17, 21, 29, 33, 41, 65], "c": [1, 3, 5, 7, 9],
            "g": [0, 1, 2, 4, 5], "counts": dict(counts)}


def extra_denominator():
    # Four times the two sums, in the basis 1,sqrt(1205), are compared exactly.
    P, W, c = 241, 5, 35
    w = P*W
    check(prime(P) and abs(c*c-w) < P and gcd(c, W) == W, "bad gcd only")
    target = [c*c+w, 2*c]
    competitor = [5*(7**2*W+P), 5*2*7]
    check(target == competitor and (W-P)//4 == -59, "five equal integral roots")
    return {"P": P, "W": W, "lambda": 1, "c": c, "g": 1, "gcd_c_W": gcd(c, W),
            "four_times_target_coefficients": target,
            "four_times_competitor_coefficients": competitor,
            "competitor": "Five copies of (7*sqrt(5)+sqrt(241))/2 recover five nonintegral 1/sqrt(5)."}


def digest(n):
    return sha256(str(n).encode("ascii")).hexdigest()


def tower():
    # The prefix is generated by individual roots of all primes through 17. One intervening
    # block contains all primes used afterwards in Q. H(g)=1 and R=a*lam.
    q, a, lam = 2*3*5*7*11*13*17, 7, 5
    primes = [p for p in range(29, 20000, 4) if prime(p)]
    Q, j = q, 0
    while Q < q**200:
        Q *= primes[j]
        j += 1
    W = 3*5*11*prod(primes[:80])
    R, C, t = a*lam, a*W, 82
    check(j > 80 and Q % C == 0 and C**3 <= q*Q**2, "old support")
    check(q % R == 0 and Q//q > 4*R, "descent across one gap")
    P, k = 1, j
    while P**2 < Q**3:
        P *= primes[k]
        k += 1
    check(P**2 >= Q**3 and gcd(P, Q) == 1 and P*W % 4 == 1, "fresh primes")
    c, skipped = nearest_shift(P, W, lam, t)
    w, L = P*W, length(t)
    check(L**5 <= Q and R <= q**5 and P >= 16*q**10*L**2*W, "uniform size criterion")
    check(R*abs(c*c-w) < lam*P, "exact recovery")
    check((4*R-1)**2*w < (4*R*c)**2 < (4*R+1)**2*w, "relative shift error")
    check(2*R*W <= lam*Q, "linear output bound")
    # Use another fresh block at the stronger scale P2 >= Q^2/q. This
    # represents the separate boundary example with kappa=1/q, not a next layer.
    P2 = P
    while P2*q < Q**2:
        P2 *= primes[k]
        k += 1
    c2, _ = nearest_shift(P2, W, lam, t)
    check(256*R**2 <= q and (Q//q)*q >= q*q, "input invariant and gap at kappa=1/q")
    check(R*abs(c2*c2-P2*W) < lam*P2 and (32*R*W)**2*q < (lam*Q)**2,
          "boundary recovery and output invariant")
    return {"q": q, "a": a, "lambda": lam, "W": W, "g": 1, "R": R,
            "omega_W_over_lambda": t, "length": L, "intermediate_prime_count": j,
            "construction": ("Starting at 29 take consecutive primes 1 mod 4 until Q>=q^200. "
                             "W=165 times their first 80. Continue with fresh primes to P^2>=Q^3. "
                             "For the second example extend the same fresh block to P2*q>=Q^2."),
            "fresh_count_P": sum(P % p == 0 for p in primes[j:k]), "fresh_count_P2": k-j,
            "Q_bits": Q.bit_length(), "P_bits": P.bit_length(), "P2_bits": P2.bit_length(),
            "forbidden_neighbors_for_P": skipped,
            "decimal_sha256": {key: digest(value) for key, value in
                               (("Q", Q), ("P", P), ("c", c), ("P2", P2), ("c2", c2))}}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite coprime intervals, local valuations, a two-row integer box and "
                      "two explicit size tests. No unrestricted representation search."),
            "intervals": interval_tests(), "centered": centered_tests(),
            "local": valuations(), "gram": gram_box(), "wrong_gcd": extra_denominator(),
            "tower": tower()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
