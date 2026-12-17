"""Finite exact checks of the two auxiliary multipliers and the exponent bounds."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json


def require(condition):
    if not condition:
        raise ArithmeticError("Finite test failed")


def partitions(n, cap, slots):
    if not n:
        yield ()
    elif slots:
        for a in range(min(n, cap), 0, -1):
            if slots*a >= n:
                for rest in partitions(n-a, a, slots-1):
                    yield (a,)+rest


def choose(s, mass, minimum, maximum):
    if minimum <= 0:
        return 0
    bitset = s
    result = 0
    while bitset:
        bit = bitset & -bitset
        if mass[bit] >= minimum:
            result = bit
            break
        bitset ^= bit
    if not result:
        while s and mass[result] < minimum:
            result |= s & -s
            s &= s-1
    require(minimum <= mass[result] <= maximum)
    return result


def masks():
    counts = dict(partitions=0, special=0, marked=0, ordinary=0, second_used=0,
                  second_flipped=0, first_pair_heavier=0, second_pair_heavier=0)
    extreme = [F(0), F(0)]
    for total in range(1, 13):
        # Multiply by six to clear all small rational cutoffs.
        n = 6*total
        for parts in partitions(total, total, 7):
            counts["partitions"] += 1
            size = 1 << len(parts)
            mass = [0]*size
            for s in range(1, size):
                mass[s] = mass[s & (s-1)] + 6*parts[(s & -s).bit_length()-1]
            heavy = 3*parts[0] >= total
            allowed = [s for s in range(size) if
                       (not (s & 1) if heavy else mass[s] <= n//2)]
            if heavy:
                require(mass[size-2] <= 2*n//3)
                counts["marked"] += 1
                extreme[1] = max(extreme[1], F(mass[size-2], n))
            for B in allowed:
                first = choose(B, mass, mass[B]-n//2, n//2)
                worst = max(mass[first], mass[B ^ first])
                require(2*worst <= n)
                extreme[0] = max(extreme[0], F(worst, n))
                counts["special"] += 1
                if heavy:
                    continue
                split = choose(B, mass, mass[B]-n//3, n//3)
                for A in allowed:
                    outside = A & ~B
                    x = mass[outside]
                    # W2 matters only on the outside part and only for x>1/3.
                    w = outside if 3*x > n else 0
                    while True:
                        flipped = 2*mass[w] < x and 3*x > n
                        pool = outside ^ w if flipped else w
                        second = choose(pool, mass, x-n//3, n//3)
                        y = mass[second]
                        first = split ^ (A & B) if x-y >= y else split
                        require(first & ~B == second & ~pool == second & B == 0)
                        combined = first | second
                        worst = max(mass[combined], mass[combined ^ A],
                                    mass[combined ^ B], mass[combined ^ A ^ B])
                        require(3*worst <= 2*n)
                        if worst*extreme[1].denominator > n*extreme[1].numerator:
                            extreme[1] = F(worst, n)
                        counts["ordinary"] += 1
                        counts["second_used"] += int(second != 0)
                        counts["second_flipped"] += int(flipped)
                        counts["first_pair_heavier"] += int(x-y > y)
                        counts["second_pair_heavier"] += int(x-y < y)
                        if not w:
                            break
                        w = (w-1) & outside
    counts["largest_permitted_fractions"] = list(map(str, extreme))
    return counts


def local():
    # a = output indicator, j = divisor removed, w = old part of radical.
    cases = 0
    for a, j, w in [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 0, 0)]:
        for v in range(-12, 13):
            # v equals twice the local valuation. U'=a_j V'.
            require(((v+2*j >= -a) and (v >= -(a+w))) == (v >= -(a+j)))
            cases += 1
    return cases


def bounds():
    # Exact upper bounds on base-2 logarithms. A sum of two terms is
    # bounded using 1+max. Each test uses the lowest allowed block growth.
    counts = 0
    for d in (1, 2, 3, 10, 100, 1000):
        eps, delta = F(1, d), F(1, 10*d)
        for extra in (0, 1, 3):
            q = F(100*d)
            Q = (200*d+extra)*q
            P = (2+eps)*Q
            require(2+(1+delta)*q < (1+eps/2)*q)
            require(2+(1+delta-F(2, 3))*q-(2+eps)*q/6 < 0)
            require(3+15*q-eps*Q/2 < 0)
            require(2+15*q < delta*(P+Q))
            C = (q+2*Q)/3
            M = 1+C
            err = 3+5*q+M+max((q+C-P)/2, M+q-P)
            require(err < 0 and 2+q+2*C <= P+Q)
            require(2+(1+delta)*(P+Q) < 2*(P+Q))
            counts += 1
    return counts


if __name__ == "__main__":
    path = Path(__file__)
    record = {"status": "PASS", "script_sha256": sha256(path.read_bytes()).hexdigest(),
              "scope": "Integer weight partitions of totals up to 12 in at most seven parts. "
                       "Auxiliary intersections, local valuations and symbolic log bounds "
                       "only. These computations do not verify the infinite theorems.",
              "masks": masks(), "local_intersections": local(), "power_cases": bounds()}
    path.with_suffix(".json").write_bytes((json.dumps(record, indent=2)+"\n").encode())
    print(json.dumps(record, indent=2))
