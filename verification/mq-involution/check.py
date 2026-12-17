"""Finite checks of the integral involution and the forced-square argument."""
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json


def check(test, reason):
    if not test:
        raise ValueError(reason)


# Integral basis 1, r=sqrt(3), b=sqrt(2), h=(b+br)/2.
# Its discriminant is 12*8*24, the product of the quadratic discriminants.
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
R = (0, 1, 0, 0)
B = (0, 0, 1, 0)
H = (0, 0, 0, 1)


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(n, x):
    return tuple(n*a for a in x)


def sub(x, y):
    return add(x, scale(-1, y))


def mul(x, y):
    a, b, c, d = x
    i, j, k, l = y
    return (a*i + 3*b*j + 2*c*k + c*l + d*k + 2*d*l,
            a*j + b*i + c*l + d*k + d*l,
            a*k + c*i - b*k - c*j + b*l + d*j,
            a*l + d*i + 2*b*k + 2*c*j + b*l + d*j)


def sq(x):
    return mul(x, x)


def tau(x):
    a, b, c, d = x
    return (a, b, -c, -d)


def sigma(x):
    a, b, c, d = x
    return (a, -b, c+d, -d)


def split(x):
    plus = add(x, tau(x))
    minus = sub(x, tau(x))
    check(all(a % 2 == 0 for a in plus + minus), "nonintegral projection")
    return tuple(a//2 for a in plus), tuple(a//2 for a in minus)


def roots(bound):
    # T(x^2) = a^2 + 3b^2 + c^2 + d^2 + (c+d)^2.
    m = isqrt(bound)
    rows = []
    for x in product(range(-m, m+1), repeat=4):
        a, b, c, d = x
        energy = a*a + 3*b*b + c*c + d*d + (c+d)**2
        if energy > bound:
            continue
        check(energy == sq(x)[0], "trace form")
        p, q = split(x)
        check(add(p, q) == x and sq(p)[0] + sq(q)[0] == energy, "orthogonal split")
        check(tau(sq(x)) == sq(tau(x)) and sigma(sq(x)) == sq(sigma(x)), "actions")
        rows.append(x)
    return sorted(rows, key=lambda x: (sq(x)[0], x))


def enumerate_sums(rows, bound):
    # Nonzero roots modulo sign. Indices are nondecreasing, with repetitions.
    options = [(x, sq(x)) for x in rows if x > ZERO]
    sums = defaultdict(list)

    def visit(first, target, path):
        sums[target].append(path)
        for i in range(first, len(options)):
            x, square = options[i]
            if square[0] + target[0] > bound:
                break
            visit(i, add(target, square), path + (x,))

    visit(0, ZERO, ())
    return sums


def small_examples():
    bound = 10
    rows = roots(bound)
    check(mul(B, H) == add(ONE, R) and sq(H) == add(scale(2, ONE), R), "half basis")
    check(split(H) == (ZERO, H) and add(H, sigma(H)) == B, "projection distinction")
    sums = enumerate_sums(rows, bound)
    cases = []
    for name, old, t, s_root, forced in [
            ("opposite", tau, ONE, ONE, True),
            ("small_layer", tau, ONE, sub(ONE, R), False),
            ("same_sign", sigma, B, ZERO, False)]:
        check(old(t) == t and old(s_root) == s_root, "old layer data")
        minimum = min(sq(x)[0] for x in rows if old(x) != x)
        check(old(H) != H and sq(H)[0] == minimum, "least outside trace")
        new = add(H, t)
        target = add(sq(s_root), sq(new))
        check(target[0] <= bound and old(target) != target, "target outside layer")
        reps = sums[target]
        check(reps and all(new in path for path in reps) == forced, "forced square")
        cases.append({"name": name, "old_field": "Q(sqrt(3))" if old == tau else "Q(sqrt(2))",
                      "z": H, "minimum": minimum, "t": t, "S": sq(s_root),
                      "target": target, "forced": forced, "representations": reps})
    return {"basis": ["1", "sqrt(3)", "sqrt(2)", "(sqrt(2)+sqrt(6))/2"],
            "trace_bound": bound, "integral_roots_including_zero": len(rows),
            "roots_with_odd_h_coordinate": sum(x[3] % 2 for x in rows),
            "distinct_sums_including_zero": len(sums),
            "root_multisets_including_empty": sum(map(len, sums.values())), "cases": cases}


def large_prime_example():
    # Over the preceding field, w=(1+sqrt(149))/2 has relative discriminant
    # 149, squarefree since 149 is unramified. Thus 1,w is an integral basis.
    # Write a root as a+w*b. Four times its trace cost is
    # T((2a+b)^2) + 149*T(b^2). The target is 1+(w+sqrt(2))^2.
    p = 149
    check(all(p % q for q in range(2, isqrt(p)+1)), "prime")
    k = (p-1)//4
    constant, linear = add(ONE, sq(B), scale(k, ONE)), add(ONE, scale(2, B))
    budget = 4*constant[0] + 2*linear[0]
    check(p > 16*3**2 and p <= budget < 2*p, "one new root")
    # Nonconstant target forces exactly one b != 0. Enumerate 2a+b first.
    values = roots(budget-p)
    old_sums = enumerate_sums(values, (budget-p)//4)
    answers = []
    candidates = 0
    minimum = None
    for b in roots(budget//p):
        if b <= ZERO:
            continue
        for v in values:
            if any(j % 2 for j in sub(v, b)):
                continue
            a = tuple(j//2 for j in sub(v, b))
            cost = sq(v)[0] + p*sq(b)[0]
            if cost > budget:
                continue
            candidates += 1
            minimum = cost if minimum is None else min(minimum, cost)
            if mul(v, b) != linear:
                continue
            rest = sub(constant, add(sq(a), scale(k, sq(b))))
            for path in old_sums.get(rest, ()):
                answers.append({"a": a, "b": b, "old_roots": path})
    check(minimum == 150 and answers == [{"a": B, "b": ONE, "old_roots": (ONE,)}],
          "large-prime forced square")
    return {"p": p, "w": "(1+sqrt(149))/2", "new_root_form": "a+w*b",
            "C": 3, "target": "1+(sqrt(2)+w)^2", "four_times_trace": budget,
            "four_times_minimum": minimum, "new_roots_up_to_sign": candidates,
            "representations": answers}


def elimination():
    # sigma fixes c,t,Delta. The free parameters give both signs of c and t
    # under tau, as well as zero and nonzero leading coefficients.
    counts = defaultdict(int)
    for c0, t0, i, j, k, l in product((ONE, B), (ONE, B), range(1, 4),
                                      range(1, 4), range(-3, 4), (-3, -2, -1, 1, 2, 3)):
        c, t = scale(i, c0), scale(j, t0)
        f, g = scale(k, B), scale(l, mul(R, B if c0 == t0 else ONE))
        z = add(mul(t, f), mul(c, g))
        v = add(mul(c, f), mul(t, g))
        delta = sub(sq(add(c, v)), sq(add(t, z)))
        check(sigma(delta) == delta and sigma(z) != z, "old difference")
        plus, minus = split(delta)
        a = sub(sq(t), sq(c))
        check(scale(2, sub(mul(c, v), mul(t, z))) == minus, "mixed component")
        constant4 = sub(sq(minus), scale(4, mul(sq(c), add(a, plus))))
        check(add(scale(4, mul(a, sq(z))), scale(4, mul(mul(t, minus), z)),
                  constant4) == ZERO, "eliminant")
        disc = add(sq(minus), scale(4, mul(a, add(a, plus))))
        beta = sub(mul(t, v), mul(c, z))
        check(scale(4, sq(beta)) == disc, "bounded auxiliary square")
        check(scale(2, mul(a, z)) == sub(scale(2, mul(c, beta)), mul(t, minus)),
              "linear recovery")
        for x, s in ((z, c), (v, t)):
            check(sq(mul(a, sub(x, sigma(x)))) == mul(sq(s), disc), "discriminant")
        check(all(j % 3 == 0 for j in disc), "odd inertia")
        check((a == ZERO) == (delta == ZERO), "degenerate case")
        counts["zero_leading" if a == ZERO else "nonzero_leading"] += 1
        counts["nonzero_mixed"] += int(minus != ZERO)
    return dict(counts)


if __name__ == "__main__":
    script = Path(__file__).resolve()
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "small_field": small_examples(), "large_prime": large_prime_example(),
              "elimination": elimination()}
    script.with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS", result["script_sha256"])
