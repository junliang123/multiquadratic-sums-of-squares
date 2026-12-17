"""Exact finite checks for the sign of the shift. Python 3.10+, stdlib only."""
import argparse
from hashlib import sha256
import json
from math import gcd, prod
from pathlib import Path


def check(ok, description):
    if not ok:
        raise ValueError(description)


def odd_part(q):
    while not q % 2:
        q //= 2
    return q


def squarefree_factors(n):
    """Return distinct prime factors, or None on a square divisor."""
    factors = []
    i = 2
    while i*i <= n:
        if n % i == 0:
            factors.append(i)
            n //= i
            if n % i == 0:
                return None
        i += 1 if i == 2 else 2
    if n != 1:
        factors.append(n)
    return factors


def find_labels(q, d, scale, used):
    modulus = 3*odd_part(q)
    start = scale*d
    h = start+(2-start) % modulus
    while h % 4 != 1:
        h += modulus
    for _ in range(100000):
        a, b = h-d, h-4
        if all((a*b*h) % p for p in used):
            factors = [squarefree_factors(z) for z in (a, b, h)]
            if all(factors) and len(set(sum(factors, []))) == len(sum(factors, [])):
                check([prod(f) for f in factors] == [a, b, h], "prime products")
                used.update(sum(factors, []))
                return h, factors
        h += 4*modulus
    raise ValueError("finite label search exhausted")


def gram16(w, c, f, a, b, h, rows):
    # Each row has entries in the basis (1,sqrt(w),sqrt(c),sqrt(f)) divided by 4.
    v = [0]*4
    for x, z, A, B in rows:
        v[0] += x*x+w*z*z+c*A*A+f*B*B
        v[1] += 2*(x*z+h*A*B)
        v[2] += 2*(x*A+b*z*B)
        v[3] += 2*(x*B+a*z*A)
    return v


def verify_case(q, r, scale, used):
    u = 6*q+r
    d = u*u-r*r
    h, factors = find_labels(q, d, scale, used)
    a, b = h-d, h-4
    w, c, f = a*b, a*h, b*h
    step = 2*odd_part(q)
    check(q >= 100 and r in (0, 1) and h >= 100*d >= 36000000, "sizes")
    check(d % (12*q) == 0 and h % (3*odd_part(q)) == 2, "residues")
    check(all(z % 4 == 1 for z in (a, b, h, w, c, f)), "integral half sums")
    check(gcd(a*b*h, q) == 1 and gcd(a, b) == gcd(a, h) == gcd(b, h) == 1,
          "pairwise coprimality")
    check(w < c < f and c*f == w*h*h and c*w == f*a*a and w*f == c*b*b,
          "three relative products")
    check(99*h <= 100*a and a*a < w and 4*w < (a+b)**2,
          "strict square-root bounds")
    check((2*h-4-d)**2 > 4*w and (h-2-d)**2 < w,
          "d/4 < e_plus < d/2")
    check((h-2-2*d)**2 < w and 4*80*q < d and 1+d < q**6,
          "negative sign and spacing for squared norm at most ten")
    check(4*((h+2*d)**2+w)+16 < 9*w and 36*d*d+16 < 49*d*d,
          "all-branch and small-branch bounds")
    check((f-c)**2 < 4*c*d*d and 100*d*d < c and 38*d < h,
          "two integral contractions")
    check((d+4)**2 > 4*(4*d+32), "negative sign excludes every nonprincipal pair")

    def standard(m):
        return [(2*(h+m), 2, 0, 0), (4*r, 0, 0, 0)]

    other = [(0, 0, 2, 2), (4*u, 0, 0, 0)]
    left = gram16(w, c, f, a, b, h, standard(0))
    right = gram16(w, c, f, a, b, h, other)
    check(left == right == [4*(h*h+w)+16*r*r, 8*h, 0, 0],
          "all Gram coefficients of the positive counterexample")
    check(gram16(w, c, f, a, b, h, standard(-2*d)) != right, "same witness no longer works")
    check((h-a)*(h-b) == 4*d, "compensation constant")
    norm16 = (h*h+w+4*r*r)**2-4*h*h*w
    check(norm16 % 16 == 0 and w % 3 == 2 and h % 3 == 2, "norm and residue inputs")
    if r:
        check((norm16//16) % 3 == 2, "nonsquare norm")
    else:
        check(norm16 == (h*h-w)**2, "single square norm")
    counts = {"negative": 0, "positive": 0, "ruled_out": 0, "remaining": 0}
    for m in range(-2*d, 2*d+1, step):
        # e=(j-sqrt(w))/2. Compare exact squares. No floating point.
        j = h+m-2
        check(j > 0 and j % step == odd_part(q) and j*j != w, "odd half shift")
        negative = j*j < w
        counts["negative" if negative else "positive"] += 1
        check(4*((h+m)**2+w)+16*r*r < 9*w, "global bound for this m")
        check(3*d >= h+m-a and -3*d < h+m-h, "small branch for this m")
        # Coefficient of ||A||^2 in 16 (||R||^2 - ||X||^2).
        # Store as (constant, sqrt(w) coefficient). 16 times the
        # residual energy term contributes -(c+f-2*h*sqrt(w)).
        constant = -(j*j+w)+2*(j*h+w)-(c+f)
        radical = 2*j-2*(j+h)+2*h
        check((constant, radical) == (4*d-(m-2)**2, 0), "negative-shift identity")
        # Independent expansion of ||x-jz||^2 after x*z=4(h+m)-hK,
        # z*z=4-K, A=B, and x*x=4(h+m)^2+16r^2+(w-c-f)K.
        check(w-c-f+2*j*h-j*j == constant, "direct constant comparison")
        check(4*(h+m)**2+16*r*r-8*j*(h+m)+4*j*j == 16*(1+r*r),
              "direct intercept")
        excluded = constant+16*(1+r*r) < 0
        counts["ruled_out" if excluded else "remaining"] += 1
        if negative:
            check(2*(2-m) > d+4 and excluded, "negative shift passes strict exclusion")
        if m == 0:
            check(not negative and not excluded and 16*(1+r*r)+4*constant == 16*u*u,
                  "positive branch of the alternative representation")
        if m == -2*d:
            check(negative and excluded, "selected negative shift")
    check(min(counts.values()) > 0, "both sides and both test outcomes")
    return {"q": q, "r": r, "scale": scale, "u": u, "d": d, "h": h, "a": a, "b": b,
            "prime_factors_a_b_h": factors, "w": w, "c": c, "f": f,
            "two_s_plus": h-2, "two_s_minus": h-2-2*d, "positive_gram_times_16": left,
            "norm_mod_3": (norm16//16) % 3, "window": counts}


def first_grid(q, r, used):
    u = 6*q+r
    d = u*u-r*r
    h, factors = find_labels(q, d, d+1, used)
    a, b = h-d, h-4
    w = a*b
    check(h > d*d and gcd(a*b*h, q) == 1 and h % 4 == 1,
          "first-grid label constraints")
    check(4*((h+2*d)**2+w)+16 < 9*w and 36*d*d+16 < 49*d*d and 38*d < h,
          "first-grid size bounds")
    check(gram16(w, a*h, b*h, a, b, h, [(2*h, 2, 0, 0), (4*r, 0, 0, 0)])
          == gram16(w, a*h, b*h, a, b, h, [(0, 0, 2, 2), (4*u, 0, 0, 0)]),
          "first-grid positive witness")
    j = h-2
    check(0 < 2*j-d-4 and (2*j-d-4)**2 < 4*w < (2*j-d)**2,
          "positive offset strictly between d/4 and d/4+1")
    negative = []
    for step in (1, odd_part(q)):
        m = -d-2*step
        j_neg = j+m
        check(abs(m) <= 2*d and (m-2)**2 > 4*d+16*(1+r*r),
              "negative-grid exclusion")
        check(j_neg > 0 and j_neg % (2*step) == j % (2*step) == step,
              "two grid points")
        check((2*j_neg+d)**2 < 4*w < (2*(j_neg+2*step)+d)**2,
              "last negative grid point before threshold")
        negative.append({"step": step, "two_s": j_neg})
    return {"q": q, "r": r, "u": u, "d": d, "h": h, "a": a, "b": b,
            "prime_factors_a_b_h": factors, "threshold": d//4,
            "two_s_positive": j, "negative_choices": negative}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    used = {2, 3, 5, 7, 101}
    cases = [verify_case(q, r, scale, used) for q in (105, 202)
             for r in (0, 1) for scale in (100, 1000)]
    totals = {key: sum(item["window"][key] for item in cases) for key in cases[0]["window"]}
    check(totals["positive"]+totals["negative"] == totals["ruled_out"]+totals["remaining"],
          "consistent counts")
    result = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
              "scope": ("Exact examples and checks of algebraic inequalities for a finite "
                        "shift grid. No enumeration of all competing rows or proof of "
                        "the infinite family by computation. The stronger asymptotic "
                        "root-size cutoff from the transfer is not required or tested."),
              "positive_gram_coordinates": ["1", "sqrt(w)", "sqrt(c)", "sqrt(f)"],
              "window_totals": totals, "cases": cases,
              "first_grid_examples": [first_grid(105, r, used) for r in (0, 1)]}
    target = source.with_suffix(".json")
    encoded = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(target.read_bytes() == encoded, "stored output or script hash changed")
    else:
        target.write_bytes(encoded)
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
