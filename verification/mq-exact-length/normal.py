"""Finite checks of simultaneous specialization, normality and trace separation.

Run with Python 3.10 or newer. All calculations are integral. For each example
we start from the rows of I_m and multiply the columns by a unimodular matrix
U. In any totally real integer ring a column of squared norm one is a signed
unit vector by the normalized trace bound. Thus the input rigidity for every
subset follows from its reduction to a diagonal 0/1 matrix. This program checks
that reduction and the finite hypotheses of the specialization argument. It
does not enumerate representations over algebraic integer rings.
"""

from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def certified_prime(bound, residue):
    """Certify p=1+c*3^h. Each prime divisor must be 1 mod 3^h."""
    h, power = 1, 3
    while power <= bound:
        h += 1
        power *= 3
    for c in range(4 if residue == 1 else 2, min(200000, power), 4):
        p = 1 + c * power
        if pow(2, p - 1, p) != 1:
            continue
        if gcd(pow(2, (p - 1) // 3, p) - 1, p) != 1:
            continue
        # For every prime factor l of p, ord_l(2) divides p-1 but
        # not (p-1)/3. Hence 3^h divides l-1 and l > sqrt(p).
        require(p == 1 + c * 3**h and power**2 > p, "prime certificate")
        require(p > bound and p % 4 == residue, "prime size or residue")
        return {"prime": p, "c": c, "exponent": h, "base": 2}
    raise ArithmeticError("no prime certificate within search range")


def transpose(a):
    return [list(col) for col in zip(*a)]


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in transpose(b)] for row in a]


def determinant(a):
    """Exact fraction-free elimination, including row exchanges."""
    a = [row[:] for row in a]
    n, sign, previous = len(a), 1, 1
    for j in range(n - 1):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            sign = -sign
        for i in range(j + 1, n):
            for l in range(j + 1, n):
                num = a[j][j] * a[i][l] - a[i][j] * a[j][l]
                value, rem = divmod(num, previous)
                require(rem == 0, "nonintegral Bareiss division")
                a[i][l] = value
            a[i][j] = 0
        previous = a[j][j]
    return sign * a[-1][-1]


def transform(m):
    # U has columns e_2,...,e_m,v, v=(1,2,4,...). In particular the
    # last diagonal entries of the subset Grams are distinct base-4 sums.
    eye = [[int(i == j) for j in range(m)] for i in range(m)]
    v = [2**i for i in range(m)]
    u = transpose(eye[1:] + [v])
    inverse = [[-v[i]] + eye[i][1:] for i in range(1, m)] + [eye[0]]
    require(product(u, inverse) == product(inverse, u) == eye, "inverse")
    require(abs(determinant(u)) == 1, "unimodularity")
    leading = []
    for mask in range(1 << m):
        diag = [[int(i == j and (mask >> i) & 1) for j in range(m)]
                for i in range(m)]
        gram = product(product(transpose(u), diag), u)
        reduced = product(product(transpose(inverse), gram), inverse)
        require(reduced == diag, "subset Gram reduction")
        leading.append(gram[-1][-1])
    require(leading[0] == 0 and min(leading[1:]) > 0, "leading positivity")
    require(len(set(leading)) == 1 << m, "last diagonal separates subsets")
    return u, inverse, leading


def stages_for(u, residue, count):
    # All subset diagonals are bounded by the full column norms. The same
    # H,D bounds cover every real embedding and every integer 0<=Z<count.
    H = max(sum(a*a for a in col) for col in transpose(u))
    q = len(u) // 2
    stages = []
    while q:
        shifts = [(j + 1) * (2 * H + 1) for j in range(q)]
        require(all(b - a > 2 * H for a, b in combinations(shifts, 2)),
                "separation of shifts")
        delta_bound = 1 if residue == 1 else 2  # delta=1 or sqrt(3)
        D = 2 + delta_bound + max(shifts) + count - 1
        cert = certified_prime((8 * H * D)**2, residue)
        p = cert["prime"]
        floor = isqrt(p) // 2
        require((2*floor)**2 < p < (2*floor + 2)**2, "half floor")
        # 1 + |t^-| <= 2 + |delta|/2 + shift + Z on both auxiliary branches.
        require(all(4 + delta_bound + 2*(c + count - 1) <= 2*D
                    for c in shifts), "negative branch")
        upper = isqrt(p) + 1
        require(p > (8*H*D)**2 and 4*H*D*(upper + D) < p,
                "branch gap and Gram discrepancy")
        new_H = H * (upper + D)**2
        stages.append(dict(cert, H=H, D=D, shifts=shifts,
                           half_floor=floor, next_H=new_H))
        H, q = new_H, q // 2
    return stages


# A polynomial key (j,mask) denotes Z^j times the product of the square
# roots whose bits are set. Coefficients are ordinary Python integers.
def add(*polys):
    result = {}
    for poly in polys:
        for key, a in poly.items():
            result[key] = result.get(key, 0) + a
    return {key: a for key, a in result.items() if a}


def multiply(left, right, weights):
    out = {}
    for (l, i), a in left.items():
        for (r, j), b in right.items():
            key = (l + r, i ^ j)
            out[key] = out.get(key, 0) + a*b*weights[i & j]
    return {key: a for key, a in out.items() if a}


def coordinate_polynomials(poly, dimension, top):
    return [[poly.get((j, i), 0) for j in range(top + 1)]
            for i in range(dimension)]


def evaluate(polys, value):
    out = []
    for coeffs in polys:
        entry = 0
        for a in reversed(coeffs):
            entry = value*entry + a
        out.append(entry)
    return out


def example(b, residue):
    m = n = 2**b
    auxiliary = int(residue == 3)
    dimension = 2**(b + auxiliary)
    count = 1 + 2*b*(dimension * 2**n + 4**n)
    u, inverse, leading = transform(m)
    stages = stages_for(u, residue, count)
    primes = [stage["prime"] for stage in stages] + ([3] if auxiliary else [])
    require(len(set(primes)) == b + auxiliary, "independent square classes")
    require(all(p % 4 == residue for p in primes), "prime congruences")
    weights = [1] * dimension
    for i in range(dimension):
        for j, p in enumerate(primes):
            if i & (1 << j):
                weights[i] *= p

    rows = [[{(0, 0): a} if a else {} for a in row] for row in u]
    for level, stage in enumerate(stages):
        q = len(stage["shifts"])
        require(all(len(row) == 2*q for row in rows), "stage arity")
        factors = []
        for shift in stage["shifts"]:
            # Twice t_{level,j}, including the common variable translate Z.
            factors.append({
                (0, 0): 2*(stage["half_floor"] + shift) + 1 - auxiliary,
                (1, 0): 2,
                (0, 1 << level): 1,
                **({(0, 1 << b): 1} if auxiliary else {}),
            })
        rows = [[add(row[j], row[j], multiply(factors[j], row[q+j], weights))
                 for j in range(q)] for row in rows]
    roots = [row[0] for row in rows]  # 2^b times each actual root
    squares = [multiply(v, v, weights) for v in roots]
    denominator = 4**b
    sums = []
    for mask in range(1 << n):
        poly = add(*(squares[i] for i in range(n) if mask & (1 << i)))
        coords = coordinate_polynomials(poly, dimension, 2*b)
        require(all(j <= 2*b for j, _ in poly), "degree bound")
        if mask:
            for j, coeffs in enumerate(coords):
                degree = 2*b - j.bit_count()
                chosen = (j & (m-1)).bit_count()
                expected = leading[mask] * denominator
                if j & (1 << b):
                    expected = expected * (2*b - chosen) // 2
                require(coeffs[degree] == expected > 0 and
                        not any(coeffs[degree + 1:]), "coordinate leading term")
        sums.append(coords)

    signs = [[(-1)**((i & j).bit_count()) for j in range(dimension)]
             for i in range(dimension)]
    require(abs(determinant(signs)) == dimension**(dimension // 2),
            "character table")
    digest = sha256()
    sample = None
    # A stronger optional condition is normality even for each difference.
    # Test it separately. The general proof may use a larger translation set.
    separating_translates = 0
    first_separating = None
    for z in range(count):
        traces = []
        coordinates = [set() for _ in range(dimension)]
        for mask, coords in enumerate(sums):
            vector = evaluate(coords, z)
            for seen, value in zip(coordinates, vector, strict=True):
                seen.add(value)
            trace, rem = divmod(dimension * vector[0], denominator)
            require(rem == 0, "integral trace")
            traces.append(trace)
            if mask:
                # The conjugate matrix in the radical basis is the sign
                # matrix with column j scaled by vector[j]/denominator.
                require(all(vector), "normal basis at integer translate")
                if z == 0:
                    conjugates = [[a*s for a, s in zip(vector, row)]
                                  for row in signs]
                    require(determinant(conjugates) != 0, "conjugate determinant")
            digest.update((f"{z},{mask}," + ",".join(map(str, vector)) + "\n").encode())
        require(len(set(traces)) == 1 << n, "distinct absolute traces")
        if all(len(seen) == 1 << n for seen in coordinates):
            separating_translates += 1
            if first_separating is None:
                first_separating = z
        if z == 0:
            sample = {"Z": z, "absolute_traces_by_subset_mask": traces,
                      "root_numerators": [
                          evaluate(coordinate_polynomials(v, dimension, b), z)
                          for v in roots]}

    require(first_separating is not None, "normal differences at some translate")
    return dict(b=b, m=m, n=n, residue_mod_four=residue, basis_primes=primes,
                auxiliary_prime=3 if auxiliary else None, field_degree=dimension,
                transform=u, inverse=inverse, last_diagonal_by_subset_mask=leading,
                stages=stages, translates_inclusive=[0, count-1],
                normal_basis_checks=(2**n-1)*count,
                translates_with_all_nonzero_subset_differences_normal=separating_translates,
                first_translate_with_all_differences_normal=first_separating,
                all_traces_distinct_at_each_translate=True,
                direct_conjugate_determinants_at_zero=2**n-1,
                root_denominator=2**b, square_sum_denominator=denominator,
                ordered_sum_numerator_sha256=digest.hexdigest(), sample=sample)


if __name__ == "__main__":
    cases = [example(b, r) for b in (1, 2) for r in (1, 3)]
    script = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  basis="Bit masks in basis_primes order, auxiliary prime last.",
                  certificate="h=exponent, prime=1+c*3^h, base^(prime-1)=1 mod prime, "
                              "gcd(base^((prime-1)/3)-1,prime)=1, prime<3^(2h).",
                  digest_format="UTF-8 lines Z,subset_mask,coordinates in increasing "
                                "mask order, comma-separated, LF terminator.",
                  cases=cases)
    script.with_suffix(".json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS", result["script_sha256"])
