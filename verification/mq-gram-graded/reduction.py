"""Conditional second moments for gram-polynomial-reduction.md. Python 3.10+."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def dot(a, b):
    check(len(a) == len(b), "dot dimension")
    return sum(x*y for x, y in zip(a, b))


def add(a, b, c=1):
    check(len(a) == len(b), "vector dimension")
    return tuple(x+c*y for x, y in zip(a, b))


def tr(a):
    return tuple(zip(*a))


def mv(a, x):
    return tuple(dot(row, x) for row in a)


def mul(a, b):
    return tr(tuple(mv(a, col) for col in tr(b)))


def gram(a):
    return mul(tr(a), a)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def sub(a, b):
    check(len(a) == len(b), "matrix dimension")
    return tuple(add(x, y, -1) for x, y in zip(a, b))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def projection_cost(a, d):
    return trace(mul(tr(d), mul(a, d)))


def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i*x*determinant(tuple(row[:i]+row[i+1:] for row in a[1:]))
               for i, x in enumerate(a[0]))


def orthogonal(rows):
    out = []
    for row in rows:
        v = row
        for z in out:
            v = add(v, z, -F(dot(v, z), dot(z, z)))
        check(dot(v, v) and all(dot(v, z) == 0 for z in out), "orthogonalization")
        out.append(v)
    return tuple(out)


def coin(q):
    lo = q.numerator//q.denominator
    f = q-lo
    if not f:
        return [(lo, F(1))]
    return [(lo, 1-f), (lo+1, f)]


def independent_round(a):
    for choices in product(*(coin(q) for q in a)):
        point = tuple(z for z, prob in choices)
        p = F(1)
        for z, prob in choices:
            p *= prob
        yield point, p


def backward_round(target, basis, gs):
    law = {target: F(1)}
    for b, star in reversed(list(zip(basis, gs))):
        new = defaultdict(F)
        for residual, mass in law.items():
            q = F(dot(residual, star), dot(star, star))
            opts = coin(q)
            check(sum(p*(q-z) for z, p in opts) == 0, "conditional centering")
            check(sum(p*(q-z)**2 for z, p in opts) <= F(1, 4), "conditional variance")
            for z, p in opts:
                new[add(residual, b, -z)] += mass*p
        law = dict(new)
    check(sum(law.values()) == 1, "kernel mass")
    return law


def signed_assignments(x, xp):
    # Each old row may even be omitted. Checking just the first column
    # excludes all maps with disjoint signed sums.
    count = 0
    for assignment in product(range(-len(xp), len(xp)+1), repeat=len(x)):
        value = [0]*len(xp)
        for label, row in zip(assignment, x):
            if label:
                value[abs(label)-1] += row[0]*(1 if label > 0 else -1)
        check(tuple(value) != tr(xp)[0], "unexpected signed map")
        count += 1
    return count


def nearest_counterexample():
    # X = X' = D is one column of nine ones. The first row is protected.
    size, goal = 9, 4
    a = (F(goal, size),)*size
    unit = eye(size)
    gs = orthogonal([add(v, unit[-1], -1) for v in unit[:-1]])
    p2 = max(F(dot(z, z)) for z in gs)
    check(p2 == 2 and max(a) < F(1, 2), "unique nearest integer")
    final = F(0)
    linear = F(0)
    mass = F(0)
    for y0, prob in independent_round(a):
        excess = goal-sum(y0)
        corrected = add(y0, unit[0], excess)
        check(sum(corrected) == goal, "scalar inner product")
        eps = add(corrected, a, -1)
        linear += prob*excess**2
        final += prob*dot(eps, eps)
        mass += prob
    nearest = add(unit[0], a, -F(1, goal))
    nearest_cost = goal**2*dot(nearest, nearest)
    budget = (size+p2*size)/2
    check(mass == 1 and linear <= F(size, 4) < goal**2, "first moment comparison")
    check(final <= budget < nearest_cost, "nearest correction cost")
    return dict(trials=2**size, projection_nearest=goal**2, projection_random=str(linear),
                nearest_cost=str(nearest_cost), expected_cost=str(final), budget=str(budget))


def build():
    x = ((6, 1), (1, -1), (2, 1), (3, 0), (4, 0))
    protected = x[:3]
    xp = protected+((5, 0),)
    n, out, r = len(x), len(xp), len(x[0])
    d = eye(3)+((0, 1, 1), (1, 0, -1))
    j = eye(3)+((0, 0, 0),)
    check(mul(d, protected) == x and mul(tr(j), xp) == protected, "protection")
    check(max(abs(determinant(a)) for a in combinations(x, r)) ==
          abs(determinant(protected[:2])) == 7, "maximal minor")
    # The two omitted rows represent plus/minus x[2] modulo the first two.
    # Thus no omitted row extends the distinct-subset-sums family.
    check(determinant((x[0], x[2])) % 7 != 0, "nontrivial quotient class")
    check(gram(x) == gram(xp) == ((66, 7), (7, 3)), "identical Gram")
    attempts = signed_assignments(x, xp)
    lift = tr(((0, 0, 0, -1, 1), (1, 0, 0, 6, -6)))
    basis = ((1, -1, -2, -3, 2), (0, -1, -1, 1, 0), (-1, 0, 1, 0, 1))
    check(mul(tr(x), lift) == eye(r), "integer right inverse")
    check(all(mv(tr(x), b) == (0, 0) for b in basis), "integer kernel")
    check(abs(determinant(tr(lift)+basis)) == 1, "full kernel basis")
    gs = orthogonal(basis)
    lengths2 = [F(dot(g, g)) for g in gs]
    p2 = max(lengths2)
    inv = ((F(3, 149), F(-7, 149)), (F(-7, 149), F(66, 149)))
    check(mul(inv, gram(x)) == eye(r), "Gram inverse")
    gamma = mul(xp, mul(inv, tr(x)))
    pl, pk = gram(gamma), sub(eye(n), gram(gamma))
    check(mul(gamma, x) == xp and pl == mul(x, mul(inv, tr(x))), "partial isometry")
    check(trace(mul(j, mul(tr(d), tr(gamma)))) == r, "cross trace")
    y = (1, 0, 0, -1, 1)
    goal = mv(tr(x), y)
    a = (F(1, 2), F(1, 3), F(5, 6), F(2, 5))
    check(mv(tr(xp), a) == goal == (7, 1), "real target")
    check(mv(tr(xp), add(a, mv(gamma, y), -1)) == (0, 0), "orthogonal shift")
    # Replacing a lift by the same lift plus very long integral kernel
    # combinations must not change the law for this fixed basis.
    extra = mv(tr(basis), (100003, -77777, 12345))
    cl, ck = projection_cost(pl, d), projection_cost(pk, d)
    f2 = trace(gram(d))
    check(cl+ck == f2 and min(cl, ck) > 0, "two nonzero projections")
    first = branches = 0
    mass = lin = ker = total = final = scalar_cross = F(0)
    mean = (F(0),)*out
    lin_exact = F(0)
    min_final = None
    uncorrected = 0
    for i, unit in enumerate(eye(out)):
        coefficient = mv(tr(d), mv(tr(gamma), unit))
        fraction = a[i] % 1
        lin_exact += dot(coefficient, coefficient)*fraction*(1-fraction)
    for y0, p in independent_round(a):
        first += 1
        xi = add(a, y0, -1)
        delta = add(goal, mv(tr(xp), y0), -1)
        if any(delta):
            uncorrected += 1
        w0 = mv(lift, delta)
        lw, kw = mv(pl, w0), mv(pk, w0)
        check(lw == mv(tr(gamma), xi), "forced L component")
        law = backward_round(kw, basis, gs)
        check(law == backward_round(add(kw, extra), basis, gs), "lift independence")
        check(all(sum(prob*e[i] for e, prob in law.items()) == 0 for i in range(n)),
              "conditional kernel mean")
        # In the orthonormal GS frame, all off-diagonal covariances vanish.
        for i, g in enumerate(gs):
            for h in gs[:i]:
                check(sum(prob*dot(g, e)*dot(h, e) for e, prob in law.items()) == 0,
                      "conditional mixed moment")
            check(sum(prob*dot(g, e)**2 for e, prob in law.items())
                  <= lengths2[i]**2/4, "conditional GS variance")
        dl = mv(tr(d), lw)
        lin += p*dot(dl, dl)
        conditional_cost = F(0)
        for e, conditional in law.items():
            branches += 1
            weight = p*conditional
            mass += weight
            check(mv(pk, e) == e, "kernel remainder")
            w = add(lw, e)
            check(all(z.denominator == 1 for z in w) and mv(tr(x), w) == delta,
                  "integral corrected lift")
            dk = mv(tr(d), e)
            correction = mv(tr(d), w)
            yp = add(y0, mv(j, correction))
            check(mv(tr(xp), yp) == goal and all(z.denominator == 1 for z in yp),
                  "exact integer target")
            eps = add(yp, a, -1)
            check(mv(tr(xp), eps) == (0, 0), "perpendicular error")
            check(eps == add(mv(j, correction), xi, -1), "error identity")
            mean = add(mean, eps, weight)
            conditional_cost += conditional*dot(dk, dk)
            total += weight*dot(correction, correction)
            scalar_cross += weight*dot(dl, dk)
            cost = dot(eps, eps)
            final += weight*cost
            if min_final is None or cost < min_final:
                min_final = cost
        check(conditional_cost <= p2*ck/4, "conditional kernel budget")
        ker += p*conditional_cost
    check(mass == 1 and not any(mean), "total mass and final mean")
    check(lin == lin_exact <= cl/4, "first-stage covariance")
    check(ker > 0 and scalar_cross == 0 and total == lin+ker, "two-stage decomposition")
    joint_bound = (cl+p2*ck)/4
    loose = (1+p2)*f2/4
    bound = joint_bound+F(out-2*r, 4)
    check(total <= joint_bound <= p2*f2/4 <= loose, "correction comparison")
    check(final <= bound, "final estimate with trace correction")
    check(first == 16 and branches > first, "nontrivial branching")
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "nearest_first_round_counterexample": nearest_counterexample(),
        "model": {
            "X": x, "X_prime": xp, "protected_rows": 3, "D": d,
            "signed_assignments_ruled_out": attempts,
            "gram": gram(x), "target": [str(z) for z in a],
            "target_inner_products": goal, "kernel_gs_lengths_squared": list(map(str, lengths2)),
        },
        "distribution": {
            "first_round_branches": first, "first_round_requires_correction": uncorrected,
            "joint_branches": branches, "mass": str(mass),
            "projected_D_norms_squared": [str(cl), str(ck)],
            "L_cost": str(lin), "kernel_cost": str(ker), "mixed": str(scalar_cross),
            "correction_cost": str(total), "projection_bound": str(joint_bound),
            "main_correction_bound": str(p2*f2/4), "main_final_bound": str((out+p2*f2)/2),
            "coarse_bound": str(loose), "expected_squared_error": str(final),
            "final_bound": str(bound), "minimum_squared_error": str(min_final),
            "final_mean": list(map(str, mean)),
        },
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    raw = (json.dumps(build(), indent=2, sort_keys=True)+"\n").encode("utf-8")
    path = Path(__file__).with_suffix(".json")
    if args.check:
        check(path.read_bytes() == raw, "record mismatch")
    else:
        path.write_bytes(raw)
    print("PASS")


if __name__ == "__main__":
    main()
