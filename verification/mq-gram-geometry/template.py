"""Exact finite checks for fixed-template Gram lifting. Python 3.10+."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def zeros(n, m):
    return [[0]*m for _ in range(n)]


def eye(n, scalar=1):
    a = zeros(n, n)
    for i in range(n):
        a[i][i] = scalar
    return a


def tr(a):
    return list(map(list, zip(*a, strict=True)))


def mul(a, b):
    require(len(a[0]) == len(b), "matrix dimensions")
    rows = [[(j, x) for j, x in enumerate(row) if x] for row in b]
    c = zeros(len(a), len(b[0]))
    for u, v in zip(a, c):
        for i, x in enumerate(u):
            if x:
                for j, y in rows[i]:
                    v[j] += x*y
    return c


def gram(a):
    return mul(tr(a), a)


def sandwich(x, a):
    return mul(tr(x), mul(a, x))


def combine(a, b, ka=1, kb=1):
    return [[ka*x+kb*y for x, y in zip(u, v, strict=True)]
            for u, v in zip(a, b, strict=True)]


def height(a):
    return max(max(map(abs, row)) for row in a)


def det(a):
    a = [row[:] for row in a]
    q = 1
    for i in range(len(a)-1):
        require(a[i][i] != 0, "nonzero leading pivots in examples")
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                z = a[i][i]*a[j][k]-a[i][k]*a[j][i]
                require(z % q == 0, "Bareiss division")
                a[j][k] = z//q
        q = a[i][i]
    return a[-1][-1]


def near(a, b):
    # Nearest integer to a/b, with ties towards +infinity, even for a < 0.
    return (2*a+b)//(2*b)


def params(n, delta, b, d, root):
    # Exact ceil tests without evaluating fractional powers.
    require(b % 2 == 0 and (b-2)**3 < n**delta <= b**3, "base")
    require((root-1)**8 < n**(8+delta) <= root**8, "square size")
    require((d-1)*delta >= 3*(12+delta), "digit count")


def maps(n, b, d):
    p = n*(d-1)
    t, k, h = zeros(n*d, n), zeros(p, n*d), zeros(n*d, p)
    for a in range(n):
        for i in range(d):
            t[a*d+i][a] = b**i
            if i < d-1:
                k[a*(d-1)+i][a*d+i:a*d+i+2] = [b, -1]
            # The right inverse H for K chooses zero in the first digit.
            for j in range(i):
                h[a*d+i][a*(d-1)+j] = -b**(i-j-1)
    require(mul(k, t) == zeros(p, n) and mul(k, h) == eye(p), "kernel splitting")
    lead = [[int(j == a*d) for j in range(n*d)] for a in range(n)]
    require(mul(lead, t) == eye(n) and mul(lead, h) == zeros(n, p), "leading digits")
    require(combine(mul(t, lead), mul(h, k)) == eye(n*d), "integral block inverse")
    return t, k, h


def digits(x, b, d, centered):
    if not centered:
        return [x]+[0]*(d-1)
    y, a = [], abs(x)
    for _ in range(d-1):
        a, v = divmod(a, b)
        if 2*v > b:
            a += 1
            v -= b
        y.append(v)
    return [v if x >= 0 else -v for v in y+[a]]


def adjust(ds, js, den, b, d):
    # ds, js are the numerators of D_star, J with common denominator den.
    p = len(ds)
    e, out = zeros(p, p), zeros(p, p)
    side = d-1
    order = sorted((i % side+j % side, i, j) for i in range(p) for j in range(i, p))
    ties = 0
    for _, i, j in order:
        x, y = i % side, j % side
        # Columns in the expanded matrix have a further last digit per block.
        ii, jj = i+i//side, j+j//side
        u = js[ii][jj]
        if x:
            u -= b*e[i-1][j]
        if y:
            u -= b*e[i][j-1]
        if x and y:
            u += e[i-1][j-1]
        out[i][j] = out[j][i] = near(b*b*ds[i][j]-u, b*b*den)
        e[i][j] = e[j][i] = den*out[i][j]-ds[i][j]
        residual = u+b*b*e[i][j]
        require(2*abs(residual) <= b*b*den, "triangular step")
        ties += 2*abs(residual) == b*b*den
    require(height(e) <= den, "rounding error")
    return out, e, ties


def represent(a):
    # Off-diagonal entries use signed pairs. Greedy square splitting on the
    # strictly positive diagonal remainder gives explicit full column rank.
    n, rows, margins = len(a), [], []
    require(a == tr(a), "symmetric")
    for i, row in enumerate(a):
        left = row[i]-sum(abs(x) for j, x in enumerate(row) if i != j)
        require(left > 0, "strict diagonal dominance")
        margins.append(left)
        while left:
            v = [0]*n
            v[i] = isqrt(left)
            rows.append(v)
            left -= v[i]**2
        for j in range(i+1, n):
            if row[j]:
                v = [0]*n
                v[i], v[j] = 1, (1 if row[j] > 0 else -1)
                rows.extend([v]*abs(row[j]))
    require(gram(rows) == a, "integer Gram decomposition")
    return rows, min(margins)


def peak(a):
    u = height(a)
    return next(dict(row=i+1, column=j+1, value=x)
                for i, row in enumerate(a) for j, x in enumerate(row) if abs(x) == u)


def sparse(a):
    return [[i+1, j+1, x] for i, row in enumerate(a)
            for j, x in enumerate(row) if i <= j and x]


def lift(a, delta, b, d, root, centered):
    n, m = len(a[0]), root**2
    require(len(a) == n and det(a) != 0, "full-rank shortest square input")
    params(n, delta, b, d, root)
    p = n*(d-1)
    g = gram(a)
    require(height(g) <= n**11, "input height")
    t, k, h = maps(n, b, d)
    s = sum(b**(2*i) for i in range(d))
    require(gram(t) == eye(n, s), "orthogonal reduction columns")
    y = [[v for x in row for v in digits(x, b, d, centered)] for row in a]
    require(mul(y, t) == a, "digit reduction")
    # Work over Q with one denominator s for Ybar, Z and s^2 for Gram terms.
    # Z = (Y-Ybar)H is unique because K has full row rank.
    bar = mul(a, tr(t))
    w = combine(y, bar, s, -1)
    z = mul(w, h)
    require(mul(z, k) == w and height(z) < s, "kernel projection")
    den = s*s
    z2 = gram(z)
    # An elementary sufficient test of the selected sample's norm bound.
    require(max(sum(map(abs, row)) for row in z2)*4 <=
            den*(n+4*p*isqrt(n)), "Z Gram row sum")
    ds = combine(eye(p), z2, den*m, -1)
    cross = mul(tr(bar), w)
    js = combine(gram(bar), combine(cross, tr(cross)))
    require(den > height(js), "small rational J")
    require(combine(gram(y), gram(w), den, -1) == js, "J expansion")
    center = eye(p, m)
    f0 = sandwich(k, center)
    require(gram([[root*x for x in row] for row in k]) == f0, "template Gram")
    direct = [[near(x, den) for x in row] for row in ds]
    require(2*height(combine(direct, ds, den, -1)) <= den, "nearest rounding")
    require(den % 2 == 1, "unique nearest entries")
    f_near = combine(gram(y), sandwich(k, direct))
    r_near = combine(f_near, f0, 1, -1)
    require(combine(r_near, sandwich(k, combine(direct, ds, den, -1)), den, -1)
            == js, "direct rational identity")
    require(sandwich(t, f_near) == g, "direct pullback")
    direct_rows, _ = represent(direct)
    require(gram(y+mul(direct_rows, k)) == f_near, "direct complete representation")
    correction, error, ties = adjust(ds, js, den, b, d)
    require(error == combine(correction, ds, den, -1), "error denominator")
    rows, margin = represent(correction)
    require(2*margin >= m, "D at least M/2 by diagonal dominance")
    require(len(rows) <= 24*p*(2*p-1).bit_length(), "finite row budget")
    f = combine(gram(y), sandwich(k, correction))
    delta_f = combine(f, f0, 1, -1)
    require(combine(delta_f, sandwich(k, error), den, -1) == js, "identity (4)")
    require(2*height(delta_f) <= b*b, "full radius including final digits")
    v = y+mul(rows, k)
    require(gram(v) == f and sandwich(t, f) == g, "complete Gram and pullback")
    require(mul(v, t) == a+zeros(len(rows), n), "rowwise pullback")
    # [Y;K][T H] = [A YH; 0 I]. Together with the exhibited full-rank rows
    # for D and det(A) nonzero this also certifies that F is positive definite.
    require(mul(y+k, [r+u for r, u in zip(t, h)]) ==
            [r+u for r, u in zip(a, mul(y, h))]+[([0]*n)+r for r in eye(p)],
            "block rank certificate")
    changed = combine(correction, direct, 1, -1)
    report = dict(n=n, delta=delta, b=b, d=d, M=m, p=p, A=a,
                  digits="centered" if centered else "leading",
                  input_determinant=det(a), input_height=height(g),
                  max_abs_Z=str(Fraction(height(z), s)),
                  max_abs_J=str(Fraction(height(js), den)),
                  max_abs_E=str(Fraction(height(error), den)),
                  D_minus_M_I_upper=sparse(combine(correction, center, 1, -1)),
                  changed_from_nearest_upper=sparse(changed),
                  triangular_ties=ties, diagonal_margin=margin,
                  nearest_radius=height(r_near), nearest_peak=peak(r_near),
                  radius=height(delta_f), radius_limit=b*b//2, peak=peak(delta_f),
                  expanded_height=height(f), displayed_rows=len(v))
    return report, delta_f, r_near


def rigid():
    b, d = 6, 22
    n = r = 2*b+1
    a = eye(r)
    for i in range(r-1):
        a[-1][i] = -1
    for i in range(r):
        a[i][-1] = b//2 if i < 2 else 0
    g = gram(a)
    require(all(g[i][j] == 1+(i == j) for i in range(r-1) for j in range(r-1)),
            "norm-two supports and pairings")
    require([row[-1] for row in g] == [b//2]*2+[0]*(r-3)+[b*b//2], "rigid column")
    # After fixing {0,1},{0,2}, each other support contributes at most one
    # new point. Five coordinates therefore include every four-support type.
    first = [{0, 1}, {0, 2}]
    possible = [set(x) for x in combinations(range(5), 2)
                if all(len(set(x) & u) == 1 for u in first)]
    extensions = [(u, v) for u, v in combinations(possible, 2) if len(u & v) == 1]
    require({1, 2} in possible and extensions and
            all(0 in u & v for u, v in extensions), "common support in every quadruple")
    # Signs at the common point agree. After row sign changes and permutations
    # the first r-1 columns become e_i-e_r. The last entry t of x+t*1 has
    # t^2 <= g[-1][-1]; this finite loop contains all integral possibilities.
    bound = isqrt(g[-1][-1])
    feasible = []
    for t in range(-bound, bound+1):
        z = [row[-1]+t for row in a]
        require(all(z[i]-z[-1] == g[i][-1] for i in range(r-1)), "paired coordinates")
        rest = g[-1][-1]-sum(x*x for x in z)
        require(rest == -r*t*t-2*b*t, "remaining coordinates")
        if rest >= 0:
            feasible.append([t, rest])
    require(feasible == [[0, 0]], "unique shift")
    # Lifts of each residue mod b are exhausted mod b^2 by b choices.
    residues = {((b//2+b*i)**2+(b//2+b*j)**2) % (b*b)
                for i in range(b) for j in range(b)}
    require(residues == {b*b//2} and
            all((b*i)**2 % (b*b) == 0 for i in range(b)), "forced diagonal residue")
    report, diff, _ = lift(a, 2, b, d, 25, False)
    col = (r-1)*d
    require(abs(diff[col][col]) == b*b//2 == height(diff), "radius attained")
    report["rigidity"] = dict(four_support_extensions=len(extensions),
                               shift_range=[-bound, bound], feasible=feasible,
                               diagonal_residue=sorted(residues), modulus=b*b,
                               low_column=col+1, diagonal_error=diff[col][col])
    return report


def build():
    mixed, diff, _ = lift([[-21, 30], [9, -23]], 8, 8, 9, 4, True)
    require(min(map(min, diff)) < 0 < max(map(max, diff)), "both signs in lift")
    a = [[3, -9, 20], [14, 16, -8], [21, -11, 5]]
    example, diff, old = lift(a, 4, 6, 13, 6, True)
    require(old[0][1] == 19 and diff[0][1] == -17 and
            height(old) > 18 >= height(diff), "strict failure under independent rounding")
    example["off_diagonal_1_2"] = dict(direct=old[0][1], triangular=diff[0][1])
    return dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                scope="Exact finite lifts only, no asymptotic threshold or shortest lifted length.",
                indices="one-based", rigid=rigid(), mixed=mixed, overshoot=example)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    path = Path(__file__).with_suffix(".json")
    raw = (json.dumps(build(), indent=2, sort_keys=True)+"\n").encode()
    if parser.parse_args().check:
        require(path.read_bytes() == raw, "record mismatch")
    else:
        path.write_bytes(raw)
    print("PASS")
