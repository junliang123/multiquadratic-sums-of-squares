"""Finite exact checks for the conjugate linear gap. Python 3.10+.

The examples use columns of 1,sqrt(2),sqrt(3),sqrt(6) and a common
denominator sqrt(q). All comparisons use integers or fractions.
"""

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


RAD = (1, 2, 3, 6)
SIGNS = tuple(tuple((-1)**((g & i).bit_count()) for i in range(4))
              for g in range(4))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def det(rows):
    if not rows:
        return 1
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in rows[1:]])
               for j, x in enumerate(rows[0]) if x)


def minor(rows, cols):
    return det([tuple(row[i] for i in cols) for row in rows])


def sqrt2_nonnegative(a, b):
    """Sign of a+b*sqrt(2), with no numerical approximation."""
    if b >= 0:
        return a >= 0 or 2*b*b >= a*a
    return a >= 0 and a*a >= 2*b*b


def sqrt2_square(a, b):
    return a*a+2*b*b, 2*a*b


@lru_cache(None)
def nonzero_minimum(coeff, k2, width):
    # The coefficients are the integer numerators of the fixed form.
    k = isqrt(k2)
    best = None
    for size in range(1, width+1):
        for indices in combinations(range(len(coeff)), size):
            c = [coeff[i] for i in indices]
            for v in product(range(-k, k+1), repeat=size):
                t = abs(dot(c, v))
                if t and (best is None or t < best):
                    best = t
    assert best is not None
    return best


def check_basis(rows, channels, q, h, coeff, denominator, exhaustive_mu=False):
    # Full-rank rows are the rational coefficient vectors. Select embeddings
    # giving an invertible sign minor. Multiplying the embedding rows by
    # sqrt(q) only changes the common scalar in the Pluecker vector.
    r, m = len(rows), len(rows[0])
    signs = next(tuple(SIGNS[g] for g in choice) for choice in combinations(range(4), r)
                 if minor([SIGNS[g] for g in choice], channels))
    dsign = minor(signs, channels)
    weights = [RAD[i] for i in channels]
    for col in zip(*rows):
        assert sum(w*t*t for w, t in zip(weights, col)) <= q*h*h
    minors = {j: minor(rows, j) for j in combinations(range(m), r)}
    common = gcd(*minors.values())
    assert common > 0
    primitive = {j: t//common for j, t in minors.items()}
    assert gcd(*primitive.values()) == 1
    k2 = (r*q*h*h)**r
    # The signed determinant changes only by a factor +/-1 on conjugation.
    delta2 = F(dsign**2*prod(weights)*common**2, q**r)
    assert delta2*q**r >= 1
    for j, p in primitive.items():
        assert p*p <= k2
        assert delta2*p*p <= (r*h*h)**r
    # Orthogonality of the sign matrix computes the exact mean square.
    final = [dot(row, coeff) for row in rows]
    rms2 = F(sum(w*t*t for w, t in zip(weights, final)), q*denominator**2)
    if not any(final):
        assert rms2 == 0
        return False
    assert rms2 > 0
    found = False
    for jj in combinations(range(m), r-1):
        z = [minor(rows, jj+(i,))//common for i in range(m)]
        assert sum(t != 0 for t in z) <= m-r+1
        assert max(t*t for t in z) <= k2
        augmented = [tuple(row[i] for i in jj)+(v,) for row, v in zip(rows, final)]
        linear = dot(z, coeff)
        assert det(augmented) == common*linear
        if linear:
            found = True
            value2 = F(linear**2, denominator**2)
            assert value2*delta2 <= (r*h*h)**(r-1)*r*rms2
            assert rms2*k2 >= h*h*value2
    assert found
    if exhaustive_mu:
        mu = nonzero_minimum(coeff, k2, m-r+1)
        assert rms2*k2 >= F(h*h*mu**2, denominator**2)
    # The stronger rational norm bound holds even for the mean square.
    assert rms2 >= F(1, q*denominator**2)
    return True


def small_matrices():
    counts = [0, 0, 0]
    exact_zero = nonzero = algebraic = 0
    coeff = (2, 3, -5)
    for entries in product((-1, 0, 1), repeat=6):
        x, y = entries[:3], entries[3:]
        if not any(entries):
            counts[0] += 1
            continue
        independent = any(minor([x, y], cols) for cols in combinations(range(3), 2))
        counts[1+int(independent)] += 1
        for q in (1, 2, 3):
            if independent:
                positive = check_basis([x, y], (0, 1), q, 2, coeff, 5, True)
            else:
                # Here (x+y*sqrt(2)) is a single integer vector multiplied
                # by lambda=1,sqrt(2),1+sqrt(2),or 1-sqrt(2).
                v = x if any(x) else y
                coeffs = [next(k for k in (-1, 0, 1) if tuple(k*t for t in v) == row)
                          for row in (x, y)]
                a, b = coeffs
                assert abs(a*a-2*b*b) >= 1
                positive = bool(dot(v, coeff))
                rms2 = F((a*a+2*b*b)*dot(v, coeff)**2, 25*q)
                mu = nonzero_minimum(coeff, 4*q, 3)
                assert not positive or rms2*4*q >= F(4*mu*mu, 25)
            nonzero += int(positive)
            exact_zero += int(not positive)

            # A fixed algebraic form (sqrt(2),1,-1-sqrt(2)) shares the
            # quadratic field of the entries. Its signs must not move.
            ax, bx = x[1]-x[2], x[0]-x[2]
            ay, by = y[1]-y[2], y[0]-y[2]
            residuals = [(ax+2*s*by, bx+s*ay) for s in (1, -1)]
            if any(a or b for a, b in residuals):
                # Formula (5), degree=2, E=1, A<=5, H<=3, D=sqrt(q).
                squares = [sqrt2_square(a, b) for a, b in residuals]
                assert any(sqrt2_nonnegative(225*q*a-1, 225*q*b) for a, b in squares)
                algebraic += 1
    assert nonzero+exact_zero == 3*(3**6-1)
    return dict(matrices_by_rank=counts, denominators_squared=[1, 2, 3],
                rational_nonzero=nonzero, rational_zero=exact_zero,
                algebraic_nonzero=algebraic, finite_mu_tables=nonzero_minimum.cache_info().currsize)


def higher_rank():
    # Channels 0,1,2,3 represent 1,sqrt(2),sqrt(3),sqrt(6).
    pool = [(2, 0, 1, 3, -1), (0, 2, -1, 0, 2),
            (1, 2, 3, 1, 1), (2, -1, 1, 0, 0)]
    count = 0
    for r in (3, 4):
        for factor, q in product((1, 2, 7), (1, 2, 6, 9)):
            rows = [tuple(factor*t for t in row) for row in pool[:r]]
            assert check_basis(rows, tuple(range(r)), q, 12*factor, (1, 3, 2, -5, 7), 11)
            count += 1
    return count


def relative_field():
    # L=Q(sqrt(2),sqrt(3)), F_0=Q(sqrt(2)), u=(1,sqrt2,sqrt3,sqrt6)/2.
    # Delta0=-2*sqrt(3)/4 and Delta1=-2*sqrt(6)/4. After clearing
    # denominators, the product of all four linear factors is 144 (T^2-2)^2.
    def poly_mul(p, q):
        out = [0]*(len(p)+len(q)-1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                out[i+j] += a*b
        return out

    h, q, r, degree = 2, 4, 2, 2
    k = r*q*h*h
    f = [-2, 0, 1]
    paired_factors = [-24, 0, 12]
    assert poly_mul(paired_factors, paired_factors) == [144*t for t in poly_mul(f, f)]
    assert max(map(abs, f)) <= (2*k)**degree
    delta0_squared = F(12, 16)
    assert delta0_squared * q**(r*degree)*(r*h*h)**(r*(degree-1)) >= 1
    tests = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if not any((a, b, c, d)):
            continue
        # The old-field average is ((a+b sqrt2)^2+3(c+d sqrt2)^2)/4.
        x = sqrt2_square(a, b)
        y = sqrt2_square(c, d)
        z = y if c or d else x
        bound = [k**(2*degree)*(s+3*t)-q*h*h*v for s, t, v in zip(x, y, z)]
        assert sqrt2_nonnegative(*bound)
        tests += 1
    # (-sqrt2,1,0,0) vanishes for both extensions fixing the old field,
    # but flipping sqrt2 gives a residual with squared modulus 2.
    assert sqrt2_square(0, 0) == (0, 0) and sqrt2_square(0, -1) == (2, 0)
    return dict(nonzero_relative_forms=tests, ratio_minimal_polynomial=f,
                product_polynomial=poly_mul(paired_factors, paired_factors),
                whole_field_extra_squared_residual=2)


def boundaries():
    equalities = 0
    for e, d in product(range(1, 10), repeat=2):
        assert F(1, e)*F(1, d) == F(1, e*d)
        equalities += 1
    # For t_k=2-2*cos(2*pi/2^k), t_2=2 and t_(k-1)=t_k(4-t_k).
    # The smaller branch lies in [0,2], giving t_k <= t_(k-1)/2.
    # Evaluate the exact polynomial recurrence at the two bracketing points.
    for k in range(2, 16):
        bound = F(2, 2**(k-2))
        lo = F(0)
        # The geometric upper bound can cross a second preimage of 2.
        # Bracket the first crossing by comparing while the iterate stays <=2.
        t = bound
        for _ in range(k-2):
            if t >= 2:
                break
            lo, t = lo*(4-lo), t*(4-t)
        assert lo == 0 and t >= 2
    return dict(rational_equalities=equalities, small_positive_embedding_upper_bound=str(bound))


if __name__ == '__main__':
    script = Path(__file__)
    out = dict(status='PASS', script_sha256=sha256(script.read_bytes()).hexdigest(),
               scope='Finite exact examples only. No enumeration over fields of unbounded degree.',
               binary=small_matrices(), higher_rank_cases=higher_rank(),
               relative=relative_field(), boundaries=boundaries())
    raw = json.dumps(out, indent=2)+'\n'
    script.with_suffix('.json').write_bytes(raw.encode('utf-8'))
    print(raw, end='')
