"""Exact finite checks for mq-under-four-thirds.md. Python 3.10+.

Each comparison is in Q(rho), rho^2+rho=3. The tests are on normalized
weights and logarithmic bounds, without generating a number field tower.
"""

from collections import Counter
from fractions import Fraction as F
from functools import total_ordering
from hashlib import sha256
import json
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


@total_ordering
class Q:
    """a + b rho with exact ordering by the sign of 2a-b + b sqrt(13)."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, other):
        z = lift(other)
        return Q(self.a+z.a, self.b+z.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, other):
        return self+(-lift(other))

    def __rsub__(self, other):
        return lift(other)+(-self)

    def __mul__(self, other):
        z = lift(other)
        return Q(self.a*z.a+3*self.b*z.b, self.a*z.b+self.b*z.a-self.b*z.b)

    __rmul__ = __mul__

    def __eq__(self, other):
        z = lift(other)
        return (self.a, self.b) == (z.a, z.b)

    def __lt__(self, other):
        z = self-other
        x, y = 2*z.a-z.b, z.b
        if not y:
            return x < 0
        if y > 0:
            return x < 0 and x*x > 13*y*y
        return x <= 0 or x*x < 13*y*y


def lift(x):
    return x if isinstance(x, Q) else Q(x)


rho = Q(0, 1)
c = rho*F(1, 3)
g = F("1.302")
cap = F(2, 3)


def block(row, region_sizes):
    """The first atom is the mark. Consecutive remaining atoms form X,Y,Z."""
    check(max(row) == row[0] and sum(region_sizes) < len(row), "mark")
    den, previous = sum(row), 1
    parts, light = [], []
    for size in region_sizes:
        indices = set(range(previous, previous+size))
        previous += size
        sides, sums = [set(), set()], [0, 0]
        for i in sorted(indices):
            ix = int(sums[0] > sums[1])
            sides[ix].add(i)
            sums[ix] += row[i]
        check(abs(sums[0]-sums[1]) <= row[0], "greedy")
        parts.append(indices)
        light.append(sides[int(sums[0] > sums[1])])
    X, Y, Z = parts
    A, B, U = X | Z, Y | Z, X | Y | Z
    offsets = (set(), A, B, A ^ B)
    R = set.union(*light)

    def mass(S):
        return F(sum(row[i] for i in S), den)

    def weights(S):
        return [mass(S ^ C) for C in offsets]

    x = weights(R)
    p, M = F(row[0], den), mass(U)
    check(x[0] == min(x) and max(x)+min(x) <= M <= 1-p, "initial extremes")
    check(sum(x) == 2*M and sum(sorted(x)[2:]) <= M+p <= 1, "initial pair and total")
    check(max(x) <= min(cap, (1+p)/2), "initial max")
    return R, U, light, offsets, mass, weights, M, x


def invariant(y, scale, a, d):
    # y is the updated numerator. a=A0/L and d=D0/L before the step.
    H, second, _, l = sorted(y, reverse=True)
    check(H <= cap*scale and l <= c*scale-a, "single bounds")
    check(H+l <= scale-d and sum(y) <= 2*scale-2*d, "absolute deficits")
    if H >= F(".65")*scale:
        check(H+second <= F("1.001")*scale, "two largest")
        return 1
    return 0


def step(spec, old, beta, a, terminal=False):
    R, union, light, offsets, mass, weights, M, x = spec
    R = R.copy()
    d, scale = 3*a, 1+beta
    invariant(old, Q(1), a, d)
    U, _, u3, u = sorted(old, reverse=True)
    target = c*scale-a
    xh, xl = max(x), min(x)
    large = old.index(U)
    small = 3-old[::-1].index(u)
    third = sorted(range(4), key=lambda i: -old[i])[2]
    count = 0
    if terminal and beta > F("1.5"):
        if beta > 2:
            mode, ix, j = "terminal_above_two", x.index(xh), 1
        else:
            mode, ix, j = "terminal_to_two", x.index(xh), small
    elif xh > F(".625"):
        mode, ix, j = "large_x", x.index(xh), small
    elif beta > 2*U:
        if u+beta*xl > target:
            while u+beta*min(x) > target:
                i = x.index(min(x))
                atom = min(R ^ offsets[i])
                R ^= {atom}
                x = weights(R)
                check(min(x)+max(x) <= M, "flip invariant")
                count += 1
            check(max(x) < F(".566"), "last flip")
            mode, ix, j = "flip", x.index(min(x)), small
        elif U+beta*xh < beta:
            mode, ix, j = "ordinary", x.index(xl), small
        elif u3 < beta*(1-xh):
            mode, ix, j = "large_to_third", x.index(xh), third
        else:
            mode, ix, j = "large_to_small", x.index(xh), small
    else:
        check(beta <= F(4, 3) and U >= F(".651"), "large old entry")
        if M <= F(5, 6):
            mode = "low_union"
        elif sorted(x)[1] <= F(".48"):
            mode = "already_two"
        elif M <= F(".96"):
            mode = "complement"
            R = union-R
        else:
            mode = "transfer"
            biggest = max(light, key=mass)
            check(mass(biggest) > F(".12"), "one heavy region")
            chosen = set()
            for atom in sorted(biggest):
                chosen.add(atom)
                if mass(chosen) >= F(".04"):
                    break
            check(F(".04") <= mass(chosen) < F(".08"), "transfer size")
            R -= chosen
        x = weights(R)
        check(min(x) <= F(".48") and (M <= F(5, 6) or sorted(x)[1] <= F(".48")),
              "light labels")
        ix, j = x.index(min(x)), large
    shift = ix ^ j
    final = weights(R ^ offsets[shift])
    check(final == [x[i ^ shift] for i in range(4)], "one group translation")
    check(max(final) <= cap and sum(final) == 2*M, "updated block mass")
    y = [u0+beta*xi for u0, xi in zip(old, final)]
    check(max(y) < beta, "simultaneous strict comparison")
    if terminal:
        # Labels 0 and 2 have first bit zero.
        check(max(y[0], y[2]) < F(".6")*scale, "asymmetric last step")
        return mode, count, 0
    return mode, count, invariant(y, scale, a, d)


def sample_blocks():
    cases = [
        ((1,)*3, (1, 1, 0)), ((2, 2, 2, 1, 1), (1, 1, 2)),
        ((1,)*20, (7, 7, 5)), ((1,)*20, (8, 8, 2)),
        ((1,)*100, (33, 33, 33)), ((1,)*101, (50, 50, 0)),
        ((1,)*30, (0, 0, 29)), ((4, 3, 2, 1), (0, 2, 1)),
        ((1,), (0, 0, 0)), ((1,)*7, (1, 2, 3)),
    ]
    blocks = [block(row, sizes) for row, sizes in cases]
    profiles = [(cap, F(".33"), F(".32"), F(".30")),
                tuple(map(F, (".652", ".346", ".34", ".32"))),
                tuple(map(F, (".60", ".53", ".42", ".30"))),
                tuple(map(F, (".60", ".50", ".49", ".30"))),
                tuple(map(F, (".50", ".49", ".48", ".42"))),
                tuple(map(F, (".43", ".43", ".43", ".43")))]
    counts, last = Counter(), Counter()
    flips = repeated = 0
    for cost, L in ((0, 20000), (9, 200000), (100, 1200000)):
        a = F(cost+1, L)
        endpoint = rho-F(cost, L)
        for beta in (endpoint, Q(F(4, 3)), Q(F("1.5")), Q(2), Q(3), Q(100)):
            check(g <= beta and beta >= endpoint, "input exponents")
            for idx, spec in enumerate(blocks):
                for k, profile in enumerate(profiles):
                    j = (idx+k+cost) % 4
                    old = profile[j:]+profile[:j]
                    mode, n, hi = step(spec, old, beta, a)
                    counts[mode] += 1
                    flips += n
                    repeated += hi
                    mode2, _, _ = step(spec, old, beta, a, terminal=True)
                    last[mode2] += 1
    check(len(counts) == 9 and len(last) == 11 and repeated and flips, "all branches")
    return {"general": dict(counts), "terminal": dict(last), "flipped_atoms": flips,
            "updated_max_at_least_0.65": repeated}


def prefix_and_costs():
    check(rho*(1+rho) == 3 and c*(1+rho) == 1 and g < rho < F("1.303"),
          "exact endpoint")
    check(F(".434") < c < F(".435"), "exact c bounds")
    check(F(".5")+F(".08")/(1+g)**8 < F(".501"), "first eight or more")
    check((cap-F(".62"))*(1+g)**9 > 40, "denominator deficit")
    tested = moves = 0
    for cost, L in ((0, 20000), (10, 200000), (500, 10000000)):
        a, d = F(1+cost, L), F(3+3*cost, L)
        beta = rho-F(cost, L)
        check(c-a < beta*F(1, 3) and 1-d < c*(1+beta)-a, "absorbing fixed kappa")
        check(F(".16")-1 <= -d, "omitted marks in units of log q")
        # An endpoint failure if the fixed cost is ignored.
        if cost:
            check(c+beta*cap > beta and 1 > c*(1+beta), "negative control")
        old = (F(".5002"), F(".4994"))*2
        check(old[0]+old[1] <= 1-d, "prefix prior")
        for b in (beta, Q(2), Q(100)):
            target = c*(1+b)-a
            for n in (1, 2, 3, 11, 31, 100, 1024):
                light = (n-1)//2
                while old[1]+b*F(light, n) > target:
                    light -= 1
                    moves += 1
                x = [F(n-1-light, n), F(light, n)]*2
                y = [ui+b*xi for ui, xi in zip(old, x)]
                check(max(y) < b and max(y) <= F(".62")*(1+b), "special common split")
                invariant(y, 1+b, a, d)
                tested += 1
    return {"common_split_tests": tested, "moves": moves,
            "negative_control": "For positive cost at beta=rho-cost/L, omitting the "
                                "absolute deficits reverses both endpoint comparisons."}


def estimates():
    check((F(".5")+g*F(".375"))/(1+g) < F(".43"), "large-x mean")
    check((cap+g*F(".625"))/(1+g) < F(".65"), "reset max")
    check((cap+g*F(".48"))/(1+g) < F(".562"), "large-u max on matched label")
    check((F(".35")+cap*F(4, 3))*F(3, 7) < F(".562"), "other labels")
    check((F(".35")+F(".48")*F(4, 3))*F(3, 7) < F(".426"), "second light label")
    check(F(".6")+F(".42")/1000 <= F(".601"), "last denominator")
    check((g-F(".601")-cap)/2 > F(".017") and g/2-F(".601") == F(".050"),
          "recovery exponents")
    check((cap+g/2)/(1+g) < F(".58"), "geometric height")
    check(1+1000*(F(".6")-g/2) == -50, "auxiliary shift")
    for q in (100, 101, 100000):
        check(4*(F(1, q**8)+F(1, q**35)) < 1, "recovery error")
        check(8 < q**17 and 64 < q**17 and 3 < q**50, "heights and auxiliary error")
    return {"geometric_exponent_at_1.302": str((cap+g/2)/(1+g)),
            "common_deficit_lower_ratio": str((cap-F(".62"))*(1+g)**9),
            "recovery_q_exponents": [-8, -35], "auxiliary_q_exponent": -50}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": "Finite normalized block profiles, rational and quadratic comparisons. "
                     "No unrestricted tower or optional algorithm is checked.",
            "endpoint": "rho^2+rho=3, rho>0", "prefix": prefix_and_costs(),
            "estimates": estimates(), "steps": sample_blocks()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode())
    print(data["status"], data["script_sha256"])
