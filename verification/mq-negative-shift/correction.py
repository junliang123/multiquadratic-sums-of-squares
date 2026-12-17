"""Finite exact checks for mq-shift-correction.md. Python 3.10+ standard library."""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def factors(n):
    out = []
    p = 2
    while p*p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    return out+([n] if n > 1 else [])


def squarefree(n):
    ps = factors(n)
    return len(ps) == len(set(ps))


def xor(a, b):
    return a*b//gcd(a, b)**2


# Sparse rational sums in the positive squarefree radical basis.
def root(d, value=1):
    return {d: F(value)} if value else {}


def const(a):
    return root(1, a)


def add(*terms):
    result = {}
    for term in terms:
        for d, c in term.items():
            result[d] = result.get(d, 0)+c
    return {d: c for d, c in result.items() if c}


def scale(x, a):
    return {d: c*a for d, c in x.items()} if a else {}


def mul(x, y):
    return add(*(root(xor(d, e), a*b*gcd(d, e)) for d, a in x.items() for e, b in y.items()))


def square(x):
    return mul(x, x)


def positive(x, D):
    """Exact sign of a + b sqrt(D), with D nonsquare."""
    check(set(x) <= {1, D}, "quadratic sign input")
    a, b = x.get(1, 0), x.get(D, 0)
    if a >= 0 and b >= 0:
        return bool(a or b)
    if a <= 0 and b <= 0:
        return False
    if a > 0:
        return a*a > D*b*b
    return a*a < D*b*b


def integral_by_conjugates(x, pivots):
    # Product of T - sigma(x), keeping every coefficient in the full basis.
    poly = [const(1)]
    for signs in product((1, -1), repeat=len(pivots)):
        sx = {d: a*prod(s for s, p in zip(signs, pivots) if d % p == 0) for d, a in x.items()}
        nxt = [{} for _ in range(len(poly)+1)]
        for k, coeff in enumerate(poly):
            nxt[k] = add(nxt[k], scale(mul(coeff, sx), -1))
            nxt[k+1] = add(nxt[k+1], coeff)
        poly = nxt
    return poly[-1] == const(1) and all(set(a) <= {1} and a.get(1, F(0)).denominator == 1
                                         for a in poly)


def strict_family():
    blocks = []
    used = 1
    for x in range(5, 5000, 12):
        block = x, x+2, x+6
        if gcd(used, prod(block)) != 1 or not all(map(squarefree, block)):
            continue
        check(all(gcd(a, b) == 1 for a, b in combinations(block, 2)), "coprime labels")
        used *= prod(block)
        blocks.append(block)
        if len(blocks) == 5:
            break
    check(len(blocks) == 5, "five groups")
    # Local codes 1 and 2 are the generators ab and ac. The character
    # restriction to the two simultaneous involutions is their binary XOR.
    choices = [(1, a*b, a*c, b*c) for a, b, c in blocks]
    classes = Counter()
    seen, witnesses = set(), set()
    checks = 0
    for pattern in product(range(4), repeat=len(blocks)):
        v, character = 1, 0
        for k, local in enumerate(pattern):
            character ^= local
            v *= choices[k][local]
        seen.add(v)
        classes[character] += 1
        for block, local in zip(blocks, pattern):
            if not local:
                continue
            labels = [a for a in block if v % a == 0]
            check(len(labels) == 2, "two active labels")
            third, = set(block)-set(labels)
            for first, second in (labels, labels[::-1]):
                d = second*third
                witnesses.add(d)
                for p in factors(first):
                    check(v % p == 0 and d % p and F(xor(d, v), v) == F(third, second)
                          <= F(11, 5), "cheap one-pivot witness")
                    checks += 1
    check(len(seen) == 1024 and classes == {j: 256 for j in range(4)}, "index four")
    check(witnesses <= seen, "witness membership")
    Wlist = [c[1] for c in choices]
    W = Wlist[0]
    check(all(w % 4 == 3 for w in Wlist), "uncorrected residue")
    check(all(gcd(w, W) == 1 and w*W % 4 == 1 for w in Wlist[1:]), "corrected residue")
    # With squared limit ratio r, sqrt(W*r) is rational exactly when the
    # integer W*numerator(r)*denominator(r) is a square.
    bad = {}
    for r in (F(1), F(5, 7), F(7, 5), F(17, 19), F(19, 17), F(2), F(41, 43)):
        vals = []
        for w in Wlist:
            z = w*r.numerator*r.denominator
            if isqrt(z)**2 == z:
                vals.append(w)
        check(len(vals) <= 1, "unique squarefree bad value")
        bad[str(r)] = vals
    check(bad["5/7"] == bad["7/5"] == [35] and bad["1"] == [], "both orientations")
    return {"blocks": blocks, "character_sizes": dict(sorted(classes.items())),
            "distinct_classes": len(seen), "one_pivot_checks": checks,
            "distinct_local_witnesses": len(witnesses), "bad_values_by_squared_ratio": bad}


def resonances():
    counts = Counter()
    cases = []
    for W in (1, 35):
        good = []
        for a in range(41, 500, 4):
            b, c = W*a+4, W*a+6
            if (all(map(squarefree, (a, b, c))) and gcd(W, a*b*c) == 1 and
                    gcd(a, b*c) == gcd(b, c) == 1):
                good.append(a)
        check(len(good) >= 8, "resonant blocks")
        for a in good[:8]:
            b, c = W*a+4, W*a+6
            D = W*a*b
            r = root(D)
            check(D % 4 == 1 and isqrt(D)**2 != D, "corrected radicand")
            check(square(add(const(c), r)) ==
                  add(square(add(root(W*a*c), root(b*c))), const(12)), "actual two representations")
            counts["distinct_scalar_identities"] += 1
            for g in ((1, W) if W != 1 else (1,)):
                q = isqrt(D)//(W*g)
                u = W*(q if q % 2 else q-1)
                check(u > 0 and (u*g)**2 < D < ((u+2*W)*g)**2, "maximal small shift")
                e = add(const(F(u, 2)), scale(r, -F(1, 2*g)))
                X, Z = c-u*g, 2*g
                check(0 < X < 6+2*g*W and positive(add(const(X), scale(e, 2*g)), D),
                      "input can pay the small offset")
                check(positive(scale(e, -1), D) and positive(add(e, const(W)), D), "negative e")
                Delta = Z**2
                delta = scale(add(const(c), scale(r, -1)), 2*g)
                check(positive(delta, D), "nonnegative excess")
                check(add(delta, scale(e, -Delta)) == const(X*Z), "cross coefficient")
                counts["shift_cases"] += 1
                if a == good[0]:
                    cases.append({"W": W, "a": a, "b": b, "c": c, "g": g, "2s": u,
                                  "X_first": X, "Z_first": Z, "Delta": Delta})
                for eps in ((1, -1) if W > 1 else (1,)):
                    old_sign = {d: (-v if eps < 0 and d % 5 == 0 else v)
                                for d, v in root(W).items()}
                    A = old_sign
                    # l_ac=1 and l_bc=sqrt(W). The sign eps belongs in both
                    # the limiting relation and the branch cross term.
                    check(A == scale(root(W), eps), "signed alignment")
                    check(scale(square(A), F(4*g*g, W)) == const(Delta), "leading term")
                    alt_delta = add(scale(mul(root(W), A), F(2*c*g*eps, W)),
                                    scale(r, -F(Delta, 2*g)))
                    check(alt_delta == delta, "signed excess")
                    minus_cost = square(add(mul(root(a*c), A), root(b*c, -eps)))
                    rhs = add(const(X*X), scale(square(e), -Delta), scale(mul(e, delta), 2),
                              scale(minus_cost, -1))
                    check(rhs == const(12), "negative-branch identity")
                    counts["signed_identity_checks"] += 1
                    if eps < 0:
                        wrong = square(add(mul(root(a*c), A), root(b*c, -1)))
                        check(wrong != minus_cost, "omitting the old embedding sign must fail")
                        counts["negative_sign_controls"] += 1
                    for branch, sign_c in product((1, -1), repeat=2):
                        sign_f = branch*eps*sign_c
                        actual = add(scale(mul(root(a*c), A), sign_c), root(b*c, sign_f))
                        check(add(square(actual), const(12)) == square(add(const(c), scale(r, branch))),
                              "all extensions of an old embedding")
                        counts["branch_checks"] += 1
    return {"counts": dict(sorted(counts.items())), "first_examples": cases}


def large_shifts(W):
    # A single independent word permits testing large translations without
    # assuming that asymptotic thresholds for the general lemma are known.
    factors_w = [p for p in range(13, 250) if p % 4 == 1 and factors(p) == [p]][:16]
    if W != 1:
        factors_w.append(11)
    w = prod(factors_w)
    D = w*W
    check(D % 4 == 1 and gcd(W, w) == 1, "large block corrected")
    r = root(D)
    N, h, width = 100, 2, 16
    D0 = 2**(h+1)*W*W
    B1 = max(D0*isqrt(N), 8*W*N, 1)+1
    B2 = (width+1)*(B1+W)
    columns = []
    for j, g in enumerate((1, 1, 1, W, W, W)):
        if not columns:
            upper = isqrt(D)//g-2*B1
        else:
            old_g, old_u, *_ = columns[-1]
            # floor strictly below old_u - 2*B1 + (1/g-1/old_g)*sqrt(D).
            dx = g-old_g
            upper = old_u-2*B1-isqrt(dx*dx*D)//(g*old_g)-1
        q = upper//W
        u = W*(q if q % 2 else q-1)
        s, t = F(u, 2), scale(r, F(1, g))
        e = add(const(s), scale(t, -F(1, 2)))
        check(s > 8*W*N and u % (2*W) == W, "large shift grid")
        check(positive(add(e, const(B2)), D) and positive(add(const(-B1), scale(e, -1)), D),
              "negative shift size")
        check((u*u*g*g-D) % 4 == 0, "2-adic congruence")
        other = W//g
        X = root(g, F(j+1, g))
        Z = root(other, F(8-j, other))
        check(square(X)[1] <= N and square(Z)[1] <= N, "input norm")
        check((g*square(X)[1]).denominator == (other*square(Z)[1]).denominator == 1, "types")
        mult = add(const(s), scale(t, F(1, 2)))
        Y = add(X, mul(mult, Z))
        tau = {d: (-a if d % factors_w[0] == 0 else a) for d, a in Y.items()}
        T = scale(mul(add(Y, scale(tau, -1)), t), F(g*g, D))
        R = add(Y, scale(mul(mult, T), -1))
        check(T == Z and R == X, "two-way recovery")
        # g Y^2 may involve both the old and the new radicals.
        gy = scale(square(Y), g)
        pivots = [factors_w[0]]+([5] if W == 35 else [])
        check(integral_by_conjugates(gy, pivots), "output type")
        columns.append((g, u, e, s, t, X, Z, Y))
    comparisons = 0
    for first, second in combinations(columns, 2):
        g, _, e, s, t, X, Z, Y = first
        k, _, f, p, v, U, V, Q = second
        ratio = F(g, k)
        check(0 < ratio <= 1 and scale(t, ratio) == v, "ordered slopes")
        check(positive(add(e, scale(f, -1), const(-B1)), D), "strict offset spacing")
        check(p+ratio*s > 8*W*N and p-ratio*s < -8*W*N, "both mixed gaps")
        alpha, beta, chi, delta = mul(X, U), mul(Z, U), mul(X, V), mul(Z, V)
        mixed = add(beta, scale(chi, ratio), scale(delta, p+ratio*s))
        predicted = add(alpha, scale(beta, s), scale(chi, p), scale(delta, s*p+F(D, 4*g*k)),
                        scale(mul(t, mixed), F(1, 2)))
        check(predicted == mul(Y, Q), "mixed coefficient identity")
        comparisons += 1
    return {"W": W, "w_primes": factors_w, "B1": B1, "B2": B2,
            "twice_shifts": [row[1] for row in columns], "mixed_checks": comparisons}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "scope": ("Exact finite examples of the correction, old signs, negative shifts "
                        "and small-offset competitors. No certification of infinite limits, "
                        "rigidity, or uniqueness over all totally real extensions."),
              "index_four": strict_family(), "small_offsets": resonances(),
              "large_offsets": [large_shifts(W) for W in (1, 35)]}
    out = script.with_suffix(".json")
    saved = (json.dumps(report, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(saved == out.read_bytes(), "source hash or saved record differs")
    else:
        out.write_bytes(saved)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
