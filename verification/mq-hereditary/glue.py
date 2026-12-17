"""Exact checks of the two conjugate lifts, their matching and gap examples."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def odd_origin(w):
    m = isqrt(w)
    m -= 1-m % 2
    check(m*m < w < (m+2)**2 and w % 4 == 1, "odd origin")
    return m


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def gram(x, z):
    return dot(x, x), dot(x, z), dot(z, z)


def delta(x, y):
    return tuple(a-b for a, b in zip(x, y))


def cross(A, h, first, second):
    x1, z1 = first
    x2, z2 = second
    dx, dz = delta(x1, x2), delta(z1, z2)
    t = tuple(2*a+h*b for a, b in zip(dx, dz))
    return dot(t, t)-A*dot(dz, dz), dot(x1, z2)-dot(x2, z1)


def old_certificate(A, h, Q):
    check(prime(A) and A % 4 == 1 and 0 < h <= odd_origin(A) and h % 2,
          "prime old block")
    d = (A-h*h)//4
    check(h > 2*Q and d*(h-2*Q)**2 > Q*Q*(d+1)**2, "old recovery bound")
    return d


class Ring:
    # Coordinates in the basis 1, sqrt(A), sqrt(B), sqrt(AB).
    def __init__(self, A, B):
        self.weights = (1, A, B, A*B)

    def mul(self, x, y):
        z = [0]*4
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        z[i ^ j] += a*b*self.weights[i & j]
        return tuple(z)

    @staticmethod
    def integral(x):
        # Sufficient certificate in the tensor product of the two quadratic orders.
        a, b, c, d = x
        return all(v.denominator == 1 for v in (a-b-c+d, 2*b-2*d, 2*c-2*d, 4*d))

    @staticmethod
    def flip(x, mask):
        return tuple(-a if (i & mask).bit_count() % 2 else a for i, a in enumerate(x))

    def scalar(self, x, y):
        return tuple(sum(row) for row in zip(*(self.mul(a, b) for a, b in zip(x, y))))


def const(value):
    return (value, 0, 0, 0)


def linear(a, x, b, y):
    return tuple(a*i+b*j for i, j in zip(x, y))


def placement(A, h, factors, start):
    B = prod(factors)
    check(B > 1 and B % 4 == 1 and gcd(A, B) == 1, "new block")
    check(len(set(factors)) == len(factors) and all(prime(p) for p in factors),
          "new squarefree support")
    m = odd_origin(A*B)
    K = start+((m-h)//2-start) % A
    n = m-2*K
    check(start <= K < start+A and n > 0 and (n-h) % (2*A) == 0, "placement")
    return B, m, K, n


def lift(A, h, B, n, first, second, matched):
    x, z = first
    X, Z = second
    check(gram(x, z) == gram(X, Z) and cross(A, h, first, second) == (0, 0),
          "old constraints")
    check((n-h) % (2*A) == 0, "residue")
    ring = Ring(A, B)
    root_a, root_b, root_w = (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    plus, minus, V, W, Y, target = [], [], [], [], [], []
    half = F(1, 2)
    for x1, z1, x2, z2 in zip(x, z, X, Z):
        u = (x1+half*h*z1, half*z1, 0, 0)
        v = (x2+half*h*z2, -half*z2, 0, 0)
        plus.append(u)
        minus.append(v)
        T = delta(u, v)
        wi = linear(F(1, A), ring.mul(T, root_a), 0, const(0))
        vi = linear(1, linear(1, u, 1, v), -h, wi)
        U = linear(1, vi, n, wi)
        y = linear(half, U, half, ring.mul(root_b, T))
        V.append(vi)
        W.append(wi)
        Y.append(y)
        target.append((x1+half*n*z1, 0, 0, half*z1))
        check(ring.flip(vi, 2) == vi and ring.flip(wi, 2) == wi, "outside B")
        check(ring.mul(root_a, wi) == T, "scaled slope")
        check(linear(1, y, 1, ring.flip(y, 2)) == U, "trace over the new block")
        check(ring.mul(root_b, T) == delta(y, ring.flip(y, 2)), "skew part")
        check(all(ring.integral(c) for c in (u, v, y, U, T, linear(half, U, half, T),
                                              linear(half, U, -half, T))),
              "integral lifts")
        check(linear(2, y, -1, ring.mul(root_w, wi)) == U, "partial recovery")
    x2, xz, z2 = gram(x, z)
    check(ring.scalar(V, V) == const(4*x2) and ring.scalar(V, W) == const(2*xz)
          and ring.scalar(W, W) == const(z2), "partial Gram")
    check(ring.scalar(Y, Y) == ring.scalar(target, target), "actual square sum")
    check(ring.scalar(plus, minus) == const(x2+h*xz+(h*h-A)*F(z2, 4)), "cross norm")
    check(all(ring.flip(v, 1) == (a+half*h*b, half*b, 0, 0)
              for v, a, b in zip(minus, X, Z)), "negative branch reflection")
    full = all(v == const(2*a) and w == const(b) for v, w, a, b in zip(V, W, x, z))
    check(full == matched, "matching decision")
    if not matched:
        check(any(ring.flip(w, 1) != w for w in W), "slope is outside the old field")
    return [[str(c) for c in row] for row in Y]


def enumeration(A, h, Q, protected):
    d = old_certificate(A, h, Q)
    check(A > h*h+8*Q and (A-h*h-8*Q)**2 >= 32*h*h*Q or not protected,
          "improved gap")
    vectors = [v for v in product((-1, 0, 1), repeat=3) if dot(v, v) <= Q]
    groups = defaultdict(list)
    for x, z in product(vectors, repeat=2):
        groups[gram(x, z)].append((x, z))
    B, m, K, n = placement(A, h, (10009,), 0)
    pairs = cross_symmetric = norm_equal = compatible = unexpected = direct = 0
    for group in groups.values():
        for first, second in product(group, repeat=2):
            pairs += 1
            norm_error, symmetry_error = cross(A, h, first, second)
            norm_equal += int(norm_error == 0)
            cross_symmetric += int(symmetry_error == 0)
            if not norm_error and not symmetry_error:
                compatible += 1
                unexpected += int(first != second)
                if first != second or direct < 10:
                    lift(A, h, B, n, first, second, first == second)
                    direct += 1
    check(compatible == len(vectors)**2+unexpected, "all identical pairs counted")
    check((unexpected == 0) == protected, "finite protected and unprotected examples")
    return dict(A=A, h=h, Q=Q, d=d, B=B, K=K, n=n, m=m, signed_vectors=len(vectors),
                ordered_same_gram_pairs=pairs, symmetric_only_test=cross_symmetric,
                norm_only_test=norm_equal, compatible=compatible, distinct=unexpected,
                lifted_checks=direct)


def example(A, h, Q, left, right, primes, start):
    d = old_certificate(A, h, Q)
    B, m, K, n = placement(A, h, primes, start)
    check(max(gram(*left)[::2]) <= Q, "bounded input")
    actual = lift(A, h, B, n, left, right, False)
    return dict(A=A, h=h, Q=Q, d=d, old_offset=(odd_origin(A)-h)//2,
                new_primes=primes, B=B, m=m, offset_lower_bound=start,
                K=K, n=n, j=(n-h)//(2*A), first=left, second=right,
                competitor_in_radical_basis=actual)


def empty_prefix():
    B = 5*13
    ring = Ring(1, B)
    count = 0
    for a, b, n in product(range(-4, 5), range(-4, 5), range(-9, 10, 2)):
        y = (a+F(b, 2), 0, F(b, 2), 0)
        U = linear(1, y, 1, ring.flip(y, 2))
        W = const(b)
        V = linear(1, U, -n, W)
        check(ring.integral(y) and V == const(2*a+(1-n)*b) and V[0] % 2 == 0,
              "A=1 with odd n")
        count += 1
    return count


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    small = example(29, 5, 1, ((1, 0), (0, 1)), ((-1, 0), (0, -1)), (10009,), 64)
    large = example(1000094002217, 1000007, 201, ((10, -10, 1), (1, 0, 0)),
                    ((-10, 10, -1), (0, 1, 0)), (10009, 10037, 10061, 10093), 10**6)
    check(large["A"] == (large["h"]+40)**2+8 and 40**2 > F(282, 100)**2*201,
          "failure above 2.82 times sqrt(Q)")
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Finite lift tests and exact counterexamples, not a search over all fields.",
                  enumeration=[enumeration(*case) for case in ((173, 9, 1, True),
                               (1237, 29, 2, True), (29, 5, 1, False))],
                  empty_prefix_checks=empty_prefix(), counterexamples=[small, large])
    raw = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == raw, "byte comparison")
    else:
        output.write_bytes(raw)
    print("PASS", sum(x["ordered_same_gram_pairs"] for x in result["enumeration"]))


if __name__ == "__main__":
    main()
