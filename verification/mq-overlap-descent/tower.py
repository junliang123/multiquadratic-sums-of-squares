"""Finite checks of the chain and two fractional-ideal descent arguments.

Python 3.10+ standard library. Radical dictionaries use squarefree positive
indices and rational coefficients. These tests do not certify infinite towers.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def mersenne(k):
    """Lucas-Lehmer test for the particular Mersenne primes used below."""
    check(k > 2 and prime(k), "Mersenne exponent")
    m, z = 2**k - 1, 4
    for _ in range(k - 2):
        z = (z*z - 2) % m
    check(z == 0, "Lucas-Lehmer residue")
    return m


def proth():
    """Find a small certificate for a large prime equal to 1 modulo 4."""
    for k in range(1, 1024, 2):
        p = k * 2**96 + 1
        for a in (3, 5, 7, 11, 13):
            if pow(a, (p-1)//2, p) == p-1:
                check(k < 2**96 and k % 2 == 1, "Proth size")
                return p, k, a
    raise ArithmeticError("no Proth certificate")


def xor(a, b):
    return a*b // gcd(a, b)**2


def subsets(primes):
    return [prod(p for p, on in zip(primes, bits, strict=True) if on)
            for bits in product((0, 1), repeat=len(primes))]


def rad(d, c=1):
    return {d: F(c)} if c else {}


def add(*args):
    out = {}
    for a in args:
        for d, c in a.items():
            out[d] = out.get(d, 0) + c
    return {d: c for d, c in out.items() if c}


def scale(a, c):
    return {d: b*c for d, b in a.items()} if c else {}


def mul(a, b):
    out = {}
    for e, c in a.items():
        for f, v in b.items():
            h = xor(e, f)
            out[h] = out.get(h, 0) + c*v*gcd(e, f)
    return {d: c for d, c in out.items() if c}


def dot(a, b):
    return add(*(mul(x, y) for x, y in zip(a, b, strict=True)))


def integral_type(x, A, primes):
    """Check sqrt(A)*x integral by expanding sqrt(p)=2*w_p-1.

    All p here are distinct primes congruent to 1 mod 4. The individual
    discriminants are coprime, so the tensor products form an integral basis.
    """
    a = mul(x, rad(A))
    check(all(prod(primes) % d == 0 for d in a), "ambient support")
    for p in primes:
        out = {}
        for e, c in a.items():
            if e % p == 0:
                out[e//p] = out.get(e//p, 0) - c
                c *= 2
            out[e] = out.get(e, 0) + c
        a = out
    return all(c.denominator == 1 for c in a.values())


def old_basis(e, A, old):
    z = rad(A, F(1, A))
    for p in old:
        if e % p == 0:
            z = mul(z, {1: F(1, 2), p: F(1, 2)})
    return z


def recover(y, marker, t, shift):
    moved = {e: 2*c for e, c in y.items() if e % marker == 0}
    t2 = mul(t, t)[1]
    v = scale(mul(moved, t), 1/t2)
    u = add(y, scale(mul(shift, v), -1))
    return u, v


def ideal_tables():
    old, new = (5, 13, 17), (29, 37)
    all_p, H, P = old + new, 65, prod(new)
    check(all(prime(p) and p % 4 == 1 for p in all_p), "tensor primes")
    cases = odd = forward = reverse = half = 0
    omissions = {"no_h": 0, "no_D": 0}
    for A, B, h in product((1, H), subsets(old), subsets(new)):
        D, C = gcd(A, B), xor(A, B)
        t = rad(P*B, F(1, h*D))
        # Here the entire old field is the fixed prefix. For a shorter
        # prefix a shift need not contain all of B/D; see prefix_checks.
        s = F(3*(B//D), 2)
        shift = add(rad(1, s), scale(t, F(1, 2)))
        cases += 1
        for e in subsets(old):
            # At odd primes the scaled monomials give the two lattices.
            u = rad(e, F(1, gcd(A, e)))
            v = rad(e, F(1, gcd(C, e)))
            f = xor(e, P*B)
            target = rad(f, F(1, gcd(A*h, f)))
            check(u == rad(e, F(1, gcd(A*h, e))), "constant type")
            check(mul(t, v) == target, "slope type at every odd prime")
            for factor, key in ((h, "no_h"), (D, "no_D")):
                wrong = scale(t, factor)
                wrong_v = scale(mul(target, wrong), 1/mul(wrong, wrong)[1])
                allowed = integral_type(wrong_v, C, old)
                check(allowed == (factor == 1), "wrong slope inverse")
                omissions[key] += int(not allowed)
            odd += 1
            # Check the full dyadic tensor basis on each input side.
            for u, v in ((old_basis(e, A, old), {}), ({}, old_basis(e, C, old))):
                y = add(u, mul(shift, v))
                check(integral_type(y, A*h, all_p), "forward ideal membership")
                check(recover(y, new[0], t, shift) == (u, v), "forward inverse")
                half += int(any(c.denominator % 2 == 0 for c in y.values()))
                forward += 1
            # Independently test a constant and a moving generator in the
            # output lattice, in the subfield with the single new root sqrt(P).
            low = old_basis(e, A, old)
            high = mul(low, {1: F(1, 2), P: F(1, 2*h)})
            for y in (low, high):
                check(integral_type(y, A*h, all_p), "output test row")
                u, v = recover(y, new[0], t, shift)
                check(integral_type(u, A, old) and integral_type(v, C, old),
                      "reverse ideal membership")
                check(add(u, mul(shift, v)) == y, "reverse inverse")
                reverse += 1
    check(half and all(omissions.values()), "fractional coverage")
    return {"old_primes": old, "new_primes": new, "old_H": H,
            "states_A_B_h": cases, "odd_monomial_pairs": odd,
            "forward_basis_rows": forward, "forward_even_denominators": half,
            "reverse_basis_rows": reverse, "failed_inverse_if_factor_omitted": omissions}


def prefix_checks():
    # The intervening prime 17 lies outside the fixed prefix. On the
    # restricted slope space, the odd numerator 65 is already sufficient.
    prefix = (5, 13)
    all_p = prefix + (17, 29, 37)
    H, B, P = 65, 65*17, 29*37
    good = bad = 0
    for A, h in product((1, H), (1, 29)):
        D, C = gcd(A, B), xor(A, B)
        Cr = gcd(C, H)
        check(H % (B//D) != 0 and H % (gcd(B, H)//D) == 0,
              "prefix divisibility only")
        t = rad(P*B, F(1, h*D))
        shift = add(rad(1, F(H, 2)), scale(t, F(1, 2)))
        for e, f in product(subsets(prefix), repeat=2):
            u, v = old_basis(e, A, prefix), old_basis(f, Cr, prefix)
            y = add(u, mul(shift, v))
            check(integral_type(y, A*h, all_p), "prefix-limited shift")
            check(recover(y, 29, t, shift) == (u, v), "prefix recovery")
            good += 1
        extra = rad(17, F(1, 17))
        check(integral_type(extra, C, all_p) and
              not integral_type(mul(shift, extra), A*h, all_p),
              "same shift can fail without the prior trace restriction")
        bad += 1
    return {"prefix": prefix, "B": B, "2s": H, "outside_prime": 17,
            "restricted_pairs_passed": good, "unrestricted_counterexamples": bad}


def gram_checks():
    p, k, witness = proth()
    P = 29*p
    A0 = 2  # Upper bound on the squared column norms.
    count = comparisons = 0
    largest_error = F(0)
    for A, B, h in product((1, 65), subsets((5, 13, 17)), (1, 29)):
        C, D = xor(A, B), gcd(A, B)
        t = rad(P*B, F(1, h*D))
        t2 = mul(t, t)[1]
        lo = isqrt(t2.numerator // t2.denominator)
        check(lo*lo < t2 < (lo+1)**2, "strict radical bracket")
        step = B//D
        gap = (2*A0*A*C//step + 1)*step
        s = [F(step*(2*(lo//(2*step))+1), 2) + j*gap for j in (0, 1)]
        R = gap + step + 1
        for shift in s:
            check(max(abs(shift-F(u, 2)) for u in (lo, lo+1)) <= R-1,
                  "small branch bound")
        err = 4*A0*R*C*(lo+1+R)/t2
        check(err < 1 and s[1]-s[0] > 2*A0*A*C, "cleared cross and spacing bounds")
        largest_error = max(largest_error, err)
        a, c = rad(A, F(1, A)), rad(C, F(1, C))
        U = [(rad(1), a), (a, rad(1, -1))]
        V = [(c, rad(1)), (rad(1), c)]
        shifts = [add(rad(1, sj), scale(t, F(1, 2))) for sj in s]
        Y = []
        for j in (0, 1):
            for col in (U[j], V[j]):
                check(set(dot(col, col)) == {1} and dot(col, col)[1] <= A0, "column bound")
            col = []
            for u, v in zip(U[j], V[j], strict=True):
                y = add(u, mul(shifts[j], v))
                check(recover(y, p, t, shifts[j]) == (u, v), "large example inverse")
                col.append(y)
            Y.append(col)
        for j, l in product((0, 1), repeat=2):
            x, b = dot(U[j], U[l]), dot(V[j], U[l])
            c, w = dot(U[j], V[l]), dot(V[j], V[l])
            base = add(x, scale(b, s[j]), scale(c, s[l]), scale(w, s[j]*s[l]+t2/4))
            slope = add(b, c, scale(w, s[j]+s[l]))
            check(dot(Y[j], Y[l]) == add(base, scale(mul(t, slope), F(1, 2))),
                  "constant and anti-invariant Gram coefficients")
            cross = add(slope, scale(w, -s[j]-s[l]))
            if j == l:
                check(scale(cross, F(1, 2)) == b == c, "diagonal recovery")
            else:
                rem = add(base, scale(x, -1), scale(w, -s[j]*s[l]-t2/4),
                          scale(cross, -s[l]))
                check(scale(rem, 1/(s[j]-s[l])) == b, "separated cross terms")
            comparisons += 1
        count += 1
    return {"large_prime": p, "proth_k_times_2_to_96_plus_1": k,
            "proth_witness": witness, "states": count, "gram_entries": comparisons,
            "largest_cleared_error_upper": str(largest_error)}


def chain_checks():
    p = [mersenne(k) for k in (7, 13, 521)]
    s = [5, 13, mersenne(61), 19]
    check(len(set(p+s)) == 7 and all(prime(q) for q in (5, 13, 19)), "distinct chain")
    d = [p[j]*s[j]*s[j+1] for j in range(3)]
    R, Q, A = s[2], 4, 2
    old = [1, d[0], d[1], xor(d[0], d[1])]
    check(d[2] % 4 == d[0] % 4 and p[2] > d[1]**2, "chain separation")
    check(Q**2*A < p[1] and F(d[1], R**2) < 1, "trace threshold and tiny weight")
    C0 = isqrt(d[0]) + 11
    C1 = 2*(C0+1)
    check((4*C1*C1*R)**2 < d[2], "chain cleared cross estimate")
    for h in old:
        check(gcd(h, d[2]) == gcd(h, R), "shared prime")
        check(h % R != 0 or h % (R*p[1]) == 0, "older marker")
        for k in old:
            check((R*gcd(h, k)) % (gcd(h, R)*gcd(k, R)) == 0,
                  "one R clears the Gram product")
    cases = tiny = integral = 0
    for b in product(range(-2, 3), repeat=4):
        row = {}
        for h, c in zip(old, b, strict=True):
            row = add(row, rad(h, F(c, Q*gcd(h, R))))
        tr = mul(row, row).get(1, 0)*Q**2
        low = sum(h*c*c for h, c in zip(old, b, strict=True) if h % R)
        high = sum((h//(R*p[1]))*c*c for h, c in zip(old, b, strict=True) if not h % R)
        check(tr == low + F(p[1]*high, R), "chain trace decomposition")
        if tr <= Q**2*A:
            tiny += int(high > 0)
            if tr.denominator == 1:
                check(high == 0, "integral trace eliminates all shared terms")
                integral += 1
        cases += 1
    check(tiny > 0 and integral > 0, "chain examples genuinely use integrality")
    return {"p_mersenne_exponents": [7, 13, 521], "s": s,
            "coefficient_box": [-2, 2], "rows": cases, "Q": Q, "norm_bound": A,
            "small_rows_with_fractional_terms": tiny,
            "small_rows_with_integral_scaled_trace": integral,
            "smallest_fractional_weight_tested": str(F(d[1], R**2))}


def boundaries():
    check(prime(1009) and prime(1013), "balanced new packet")
    h, P = 1013, 1009*1013
    t2 = F(P, h*h)
    check(P > 10**6 and F(99, 100) < t2 < 1, "large packet, small slope")
    # A small fractional element can have every conjugate below 1 in modulus.
    v = rad(5, F(1, 5))
    check(integral_type(v, 5, (5,)) and not integral_type(v, 1, (5,)), "uncleared element")
    check(0 < mul(v, v)[1] < 1, "small conjugates")
    def low_shift(k):
        return mul(v, {1: F(k, 2), 5*29: F(1, 2)})
    check(not integral_type(low_shift(3), 1, (5, 29)) and
          integral_type(low_shift(5), 1, (5, 29)), "odd numerator divisibility")
    # Integral trace alone need not kill the moving terms above the budget.
    R, p, s = 13, 3, 5
    h0 = R*p*s
    col = [rad(h0, F(b, R)) for b in (2, 3)]
    check(dot(col, col) == rad(1, 15) and 15 >= p, "over-budget integral Gram")
    return {"balanced_packet_P": P, "h": h, "t_squared": str(t2),
            "nonintegral_element_square": "1/5",
            "shift_test_for_A_1_B_5_P_29_h_1": {"bad_2s": 3, "good_2s": 5},
            "over_budget": {"p": p, "R": R, "radicand": h0, "numerators": [2, 3],
                            "gram": 15}}


if __name__ == "__main__":
    data = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite tensor-lattice, Gram, and trace tests. No exhaustive search "
                      "for competing representations or proof of an infinite family."),
            "ideal_tables": ideal_tables(), "fixed_prefix": prefix_checks(),
            "gram": gram_checks(),
            "chain": chain_checks(), "boundaries": boundaries()}
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2) + "\n").encode())
    print(data["status"], data["script_sha256"])
