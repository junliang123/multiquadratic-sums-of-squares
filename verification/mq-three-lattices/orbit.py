"""Exact finite checks for affine orbit slices, Python 3.10+ standard library."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import gcd, isqrt, lcm
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


@dataclass(frozen=True)
class R:
    """a + b sqrt(2), with exact comparisons and floor."""
    a: F = F(0)
    b: F = F(0)

    def __post_init__(self):
        object.__setattr__(self, "a", F(self.a))
        object.__setattr__(self, "b", F(self.b))

    def __add__(self, other):
        z = cast(other)
        return R(self.a+z.a, self.b+z.b)

    __radd__ = __add__

    def __neg__(self):
        return R(-self.a, -self.b)

    def __sub__(self, other):
        return self+(-cast(other))

    def __mul__(self, other):
        z = cast(other)
        return R(self.a*z.a+2*self.b*z.b, self.a*z.b+self.b*z.a)

    __rmul__ = __mul__

    def inverse(self):
        n = self.a*self.a-2*self.b*self.b
        return R(self.a/n, -self.b/n)

    def floor(self):
        c = lcm(self.a.denominator, self.b.denominator)
        a, b = int(c*self.a), int(c*self.b)
        root = isqrt(2*b*b)
        if b < 0:
            root = -root-1
        return (a+root)//c

    def positive(self):
        if self.a == 0:
            return self.b > 0
        if self.b == 0 or self.a*self.b > 0:
            return self.a > 0
        return (self.a > 0) == (self.a*self.a > 2*self.b*self.b)


def cast(x):
    return x if isinstance(x, R) else R(x)


def reduce_row(row, basis):
    work = list(map(F, row))
    for j in sorted(basis):
        if work[j]:
            work = [u-work[j]*v for u, v in zip(work, basis[j])]
    return work


def insert(row, basis):
    reduced = reduce_row(row, basis)
    if not any(reduced):
        return False
    p = next(j for j, x in enumerate(reduced) if x)
    v = [x/reduced[p] for x in reduced]
    for j, old in basis.items():
        basis[j] = [x-old[p]*y for x, y in zip(old, v)]
    basis[p] = v
    return True


def monomial_coefficients(k, n, alpha):
    # Every monomial of total degree <= 2 in k,n, along the whole line.
    position = [1, k, *n]
    slope = [R(), R(1), *alpha]
    rows = [[], [], []]
    for i, j in combinations_with_replacement(range(len(position)), 2):
        x, y = position[i], position[j]
        p, q = slope[i], slope[j]
        rows[0].append(x*y)
        rows[1].append(x*q+y*p)
        rows[2].append(p*q)
    return rows


def shear_coefficients(matrix, offset, slope):
    # Coefficients of U_(offset + slope t) C U^T, ordered 11,12,22.
    a, b, c = matrix
    return [(a+2*offset*b+offset*offset*c, b+offset*c, c),
            (2*slope*(b+offset*c), slope*c, R()),
            (slope*slope*c, R(), R())]


def check_gram(k, n, alpha, matrices):
    # B_j = diag(1/sqrt(alpha_j),sqrt(alpha_j)). Its action uses only R.
    for a, b, c in matrices:
        check(a.positive() and (a*c-b*b).positive(), "positive definite input")
    residual = [list(z) for z in shear_coefficients(matrices[0], k, R(1))]
    for y, a, matrix in zip(n, alpha, matrices[1:]):
        for row, (u, v, f) in zip(residual, shear_coefficients(matrix, y, a)):
            row[0] = row[0]-u*a.inverse()
            row[1] = row[1]-v
            row[2] = row[2]-f*a
    check(residual[0][0].positive(), "positive horizontal residual")
    check(all(x == R() for x in sum(residual, [])[1:]), "all other coefficients vanish")


def check_color(q, base, noise):
    # The two conjugate rows are q*base +/- sqrt(2)*noise.
    # Compare all maximal minors after cancelling the common factor.
    minors = [q*(base[i]*noise[j]-base[j]*noise[i])
              for i, j in combinations(range(len(base)), 2)]
    pivot = next(x for x in minors if x)
    ratios = [F(x, pivot) for x in minors]
    D = max(abs(q*a)+2*abs(b) for a, b in zip(base, noise))
    check(all(max(abs(x.numerator), x.denominator) <= 2*D*D for x in ratios),
          "rational minor height")
    check(gcd(*minors) > 0, "rank two")
    return ratios


def model(label, W, alpha, fvec, mixed, fsum, rank, take):
    base = [100, mixed, fsum]
    noise = [0, 1, 0]
    for j, f in enumerate(fvec):
        base += [10, 0, f]
        noise += [0, int(j == 0), 0]
    pivot_color = check_color(1, base, noise)
    samples, basis, pivots = [], {}, []
    rounded_changes = 0
    for k in range(W, 5000, W):
        n = [(a*k).floor() for a in alpha]
        residual = [R(x)-k*a for x, a in zip(n, alpha)]
        check(all((r+1).positive() and not r.positive() for r in residual), "exact floor")
        if not take(k, n):
            continue
        check(sum(f*r for f, r in zip(fvec, residual)) == R(mixed), "affine slice")
        check(sum(f*a for f, a in zip(fvec, alpha)) == R(fsum), "vertical identity")
        for a, y in zip(alpha, n):
            t = R(F(11, 7), F(2, 5))
            height_square = a.inverse()
            check((R(y)+t*a)*height_square-(R(k)+t) == y*height_square-k,
                  "upper triangular sign")
        rounded_changes += int(any(R((a*(k+W)).floor()) != y+W*a for a, y in zip(alpha, n)))
        rows = monomial_coefficients(k, n, alpha)
        if insert(rows[0], basis):
            pivots.append(k)
        samples.append((k, n, rows))
        if len(samples) == 48:
            break
    check(len(samples) == 48 and len(basis) == rank, "sample dimension")
    check(rounded_changes > 0, "line and rounding are different operations")
    for index, (k, n, rows) in enumerate(samples):
        # Verify both rational coordinates of every coefficient vector.
        # This tests the annihilator assertion for all real quadratics on
        # the sample without listing a basis of quadratic equations.
        check(not any(reduce_row(rows[0], basis)), "constant monomial vector")
        for row in rows[1:]:
            for component in ("a", "b"):
                check(not any(reduce_row([getattr(x, component) for x in row], basis)),
                      "linear and quadratic line coefficients")
        q = 2+index % 5
        check(check_color(q, base, noise) == pivot_color, "same conjugate span")
        for sign in (-1, 1):
            z = [R(q*a, sign*b) for a, b in zip(base, noise)]
            check_gram(k, n, alpha, [z[i:i+3] for i in range(0, len(z), 3)])
    # A row from any sampled point can be inserted at any basis position.
    for k in pivots:
        n = [(k*a).floor() for a in alpha]
        for q in range(2, 7):
            for sign in (-1, 1):
                z = [R(q*a, sign*b) for a, b in zip(base, noise)]
                check_gram(k, n, alpha, [z[i:i+3] for i in range(0, len(z), 3)])
    return {"name": label, "W": W, "samples": len(samples), "basis_positions": pivots,
            "total_monomials": len(samples[0][2][0]), "rank": len(basis),
            "line_coefficient_reductions": 5*len(samples), "conjugate_span_rank": 2,
            "minor_ratios_per_row_pair": len(pivot_color),
            "exact_matrix_checks": 2*len(samples)+10*len(pivots),
            "changed_if_refloored_at_W": rounded_changes}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    examples = [
        model("rational", 5, [R(F(1, 2)), R(F(2, 3))], [2, 3], -2, 3, 3,
              lambda k, n: k % 6 == 5),
        model("irrational", 6, [R(0, 1), R(F(1, 3), 2), R(3, -1)], [1, 3, 7], -7, 22, 6,
              lambda k, n: n[1] == 2*n[0]+k//3),
        model("mixed", 3, [R(1), R(0, 1), R(3, -1)], [2, 1, 1], -1, 5, 6,
              lambda k, n: n[0] == k and n[1]+n[2] == 3*k-1),
    ]
    result = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "scope": ("Exact finite Q(sqrt(2)) checks of floors, evaluation spans, "
                        "conjugate minors and shear polynomials. No verification of infinite "
                        "orbit density, arbitrary colorings or representation transfer."),
              "examples": examples}
    path = Path(__file__).with_suffix(".json")
    encoded = (json.dumps(result, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == encoded, "record or script bytes changed")
    else:
        path.write_bytes(encoded)
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
