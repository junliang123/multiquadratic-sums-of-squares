"""Exact origin and rotation tests. Python 3.10+, standard library only."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path


def check(ok, reason):
    if not ok:
        raise AssertionError(reason)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def crt(congruences):
    value, modulus = 0, 1
    for residue, p in congruences:
        check(gcd(modulus, p) == 1, "coprime CRT steps")
        value += modulus * ((residue - value) * pow(modulus, -1, p) % p)
        modulus *= p
    return value


def gcd_cases():
    def progression(t, first_twice_n, step, count):
        check(first_twice_n > 0 and first_twice_n % (2 * step) == step,
              "positive odd multiple of W")
        divisors = [gcd(first_twice_n + 2 * step * i, t) for i in range(count)]
        span = (count - 1) * step
        return dict(modulus=t, first_twice_n=first_twice_n, step=step,
                    span=span, small_span=(2 * span)**15 <= t,
                    gcds=divisors,
                    bad_indices=[i for i, g in enumerate(divisors) if g**5 > t**2])

    p, q = 100003, 100019
    check(prime(p) and prime(q), "two distinct primes")
    first = crt([(1, 2), (0, p), (-2, q)])
    sharp = progression(p * q, first, 1, 3)
    check(sharp["small_span"] and sharp["bad_indices"] == [0, 1], "two bad")
    check(sharp["gcds"] == [p, q, 1], "coprime third point")

    # Dropping the size restriction can allow three bad positions.
    large = progression(9, 3, 1, 7)
    check(not large["small_span"] and large["bad_indices"] == [0, 3, 6],
          "three bad outside the size range")

    # None of the twenty positions is coprime, but all pass the weaker test.
    ps = [n for n in range(101, 200, 2) if prime(n)][:20]
    check(len(ps) == 20, "twenty primes")
    first = crt([(3, 6)] + [(-6 * i, p) for i, p in enumerate(ps)])
    composite = progression(prod(ps), first, 3, len(ps))
    check(composite["small_span"] and composite["gcds"] == ps and
          not composite["bad_indices"], "no coprime origin")
    return dict(two_bad=sharp, three_outside_range=large, no_coprime=composite)


def local_checks():
    horizontal = triples = 0
    for t in range(3, 100, 2):
        for b in range(-10, 11):
            g = gcd(b, t)
            # Horizontal after rotation iff the original first coordinate is 0.
            h = next(i for i in range(1, t + 1) if (i * b) % t == 0)
            check(h == t // g, "minimal horizontal numerator")
            if g**5 <= t**2:
                check(h**10 >= t**6, "horizontal length >= T^(1/10)")
            horizontal += 1
            for step in (1, 2, 3, 5):
                values = [b + 2 * step * i for i in range(7)]
                for triple in combinations(values, 3):
                    gs = [gcd(z, t) for z in triple]
                    common = prod(gcd(x, y) for x, y in combinations(gs, 2))
                    span_twice = triple[-1] - triple[0]
                    check(prod(gs) <= lcm(*gs) * common <= t * span_twice**3,
                          "three-point product")
                    triples += 1
    return dict(horizontal_minima=horizontal, triple_products=triples)


def rotation(row):
    # Re-center by one quarter of the old radius, then rotate by L.
    k = row["radius"] // 4
    b = row["twice_center"] + 2 * k
    check(gcd(b, row["a"]) == 1 and b % 2 == 1, "permitted first shift")
    rotated = []
    slopes = []
    for item in row["vectors"]:
        t = item["modulus"]
        u, h = item["vector"]
        check((2 * u + row["twice_center"] * h) % t == 0, "source congruence")
        check(16 * max((u - j*h)**2 + h*h for j in (-row["radius"], row["radius"]))
              < 9 * t, "source interval by convexity")
        x = u - k * h
        check((2 * x + b * h) % t == 0 and gcd(x, h) == 1, "translated vector")
        check(5 * abs(x) >= row["radius"] * abs(h), "avoid the vertical")
        slopes.append(Fraction(x, h))
        rotated.append((h, -x, t))
    (a, d, _), (c, e, _) = rotated
    check(a*e - c*d == row["determinant"] != 0, "distinct directions")
    after = [Fraction(x, y) for x, y, _ in rotated]
    check(after == [-1 / r for r in slopes], "negative reciprocals")
    width = abs(after[1] - after[0])
    check(0 < width <= Fraction(10, row["radius"]), "small diameter")

    def norm_squared(j):
        return max(Fraction((x + j*y)**2 + y*y, t) for x, y, t in rotated)

    # U_j L is the shear at position -j. Convexity covers the real prefix.
    last = 0
    while norm_squared(last + 1) < 1:
        last += 1
    check(last > 0 and norm_squared(0) < 1, "nonempty prefix")
    for j in range(last + 1):
        a1, a2 = [Fraction(x + j*y, y) for x, y, _ in rotated]
        check(abs(a1 - a2) == width, "diameter under any common translation")
    return dict(old_positions=row["shifts"], first_shift=k, twice_n=b,
                before=[str(r) for r in slopes], after=[str(r) for r in after],
                diameter=str(width), diameter_reciprocal_floor=int(1 / width),
                last_below_one=last,
                max_squared_length=str(max(norm_squared(0), norm_squared(last))),
                first_excluded_squared_length=str(norm_squared(last + 1)))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    source = script.resolve().parents[1] / "mq-three-lattices" / "geometry.json"
    data = source.read_bytes()
    rows = json.loads(data)["examples"]
    check(len(rows) == 4, "source example count")
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  source_sha256=sha256(data).hexdigest(),
                  scope="Finite gcd and lattice geometry checks only. No tests of admissibility.",
                  local=local_checks(), boundary=gcd_cases(),
                  rotations=[rotation(row) for row in rows])
    raw = (json.dumps(result, indent=2) + "\n").encode("utf-8")
    out = script.with_suffix(".json")
    if args.check:
        check(out.read_bytes() == raw, "byte-for-byte comparison")
    else:
        out.write_bytes(raw)
    print("PASS", result["local"], len(result["rotations"]))


if __name__ == "__main__":
    main()
