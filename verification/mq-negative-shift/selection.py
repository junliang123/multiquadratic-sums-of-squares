"""Finite tests of simultaneous rank plateaux and the separated shift argument."""
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt, prod
import json
from pathlib import Path


def ranks(rows):
    basis = {}
    for x in rows:
        while x and x.bit_length() in basis:
            x ^= basis[x.bit_length()]
        if x:
            basis[x.bit_length()] = x
    return len(basis)


def det(m):
    if len(m) == 1:
        return m[0][0]
    return sum((-1)**j * a * det([r[:j] + r[j+1:] for r in m[1:]])
               for j, a in enumerate(m[0]))


def plateau():
    n = 4
    bands = set(range(2 * n + 1))
    masks = [set(a) for j in range(n + 1) for a in combinations(sorted(bands), j)]
    totals = [0] * 10
    for first, second in product(masks, repeat=2):
        stable = bands - first - second
        assert stable
        totals[min(stable)] += 1
    assert totals[8] > 0
    # An independent test of the Cramer bound for row spans. Even matrices
    # of determinant 1 can be far from orthogonal. The inverse is bounded
    # via minors, not by assuming an orthogonal choice of algebraic rows.
    tests = 0
    vectors = list(product((-1, 0, 1), repeat=3))
    for flat in product((-1, 0, 1), repeat=9):
        m = [flat[j:j+3] for j in range(0, 9, 3)]
        d = det(m)
        if not d:
            continue
        for v in vectors:
            numer = [det(m[:j] + [v] + m[j+1:]) for j in range(3)]
            assert max(map(abs, numer)) <= 6
            assert all(v[k] * d == sum(numer[j] * m[j][k] for j in range(3))
                       for k in range(3))
            tests += 1
    return dict(dimension=n, chains=len(masks), pairs=sum(totals),
                first_common_stable_band_counts=totals, cramer_rows=tests)


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n) + 1))


def pick(start):
    p = start + (3 - start) % 4
    while not prime(p):
        p += 4
    return p


def offsets():
    # c=pb, w=pa, f=ab.  The square of the j-th discrepancy is
    # b(2a B - n d)^2 / (4a), where n=2s and B,d are integers.
    # Here the feasible list is relaxed to this one inequality.
    a = pick(10**7)
    b = pick(a + 4)
    level = 16**4
    eps = 16**3
    p = pick(16 * a + 24 * level)
    assert (4*a + 2*level)**2 < p*a < (4*a + 4*level)**2
    assert a < b and 4 * level + 16 * eps < a
    tip = isqrt(p * a)
    choices = {}
    valid = 0
    for n in range(tip - 4*level, tip - 2*level + 2):
        if n % 2 == 0 or not (n + 2*level)**2 <= p*a <= (n + 4*level)**2:
            continue
        valid += 1
        for d in range(1, 5):
            for y in (n*d // (2*a), n*d // (2*a) + 1):
                if b * (2*a*y - n*d)**2 <= 4*a*eps*eps:
                    choices.setdefault((y, d), []).append(n)
    assert choices and valid > len(set(sum(choices.values(), [])))
    # Cross-multiply at the two extrema of each feasible interval.
    # Affinity gives the same inequality between the endpoints.
    checked = 0
    for (y, d), (z, e) in product(choices, repeat=2):
        for n, m in product((min(choices[y, d]), max(choices[y, d])),
                            (min(choices[z, e]), max(choices[z, e]))):
            error = 2*a*(y*e-z*d) - (n-m)*d*e
            assert b*error**2 <= 4*a*eps**2*(d+e)**2
            assert abs(error) + abs(n-m)*d*e < 2*a
            assert y*e == z*d
            assert abs(n-m) <= 4*eps
            checked += 1
    all_n = sorted(set(sum(choices.values(), [])))
    return dict(primes=[p, a, b], band=level, residual=eps, odd_grid=valid,
                feasible=len(all_n), twice_shift_diameter=all_n[-1]-all_n[0],
                twice_shift_bound=4*eps, cross_products=checked)


def identity():
    checks = 0
    for w in (77, 209, 437):
        for num in range(1, 30, 2):
            for x, z, a, u in product(range(-3, 4), repeat=4):
                # Subtract 2s times the radical coefficient from the
                # constant coefficient, scaled by four.
                constant = 4*x*x+4*num*x*z+(num*num+w)*z*z-4*u*u-w*a*a
                radical = 2*x*z+num*z*z-2*a*u
                assert constant-2*num*radical == (
                    4*x*x+(w-num*num)*(z*z-a*a)-(2*u-num*a)**2)
                checks += 1
    return checks


def halving():
    # Every four-dimensional support having a distinguished point can
    # be translated to contain 0. Work simultaneously on all such sets.
    functionals = [sum(1 << j for j in range(16)
                       if (i & j).bit_count() % 2 == 0)
                   for i in range(1, 16)]
    steps = [0] * (1 << 16)
    histogram = [0] * 5
    for mask in range(1, 1 << 16, 2):
        if mask != 1:
            kept = min((mask & q for q in functionals), key=int.bit_count)
            assert 0 < kept.bit_count() <= mask.bit_count() // 2
            steps[mask] = steps[kept] + 1
            assert 1 << steps[mask] <= mask.bit_count()
        histogram[steps[mask]] += 1
    return histogram


def block(k, base):
    # These small samples use a moderate pivot. The infinite construction
    # uses larger primes only for a comparison with a previous criterion.
    T = 1000 + 200*k
    labels = [pick(T), pick(T+60), pick(T+120)]
    assert max(labels) < 2*T
    for j in range(1, k+1):
        q = pick((base**j)*T)
        assert q < 2*(base**j)*T
        labels.append(q)
    p = pick(100*max(labels))
    w = p*labels[0]
    labels.insert(0, p)
    n = len(labels)
    words = {m: prod(a for i, a in enumerate(labels) if m >> i & 1)
             for m in range(1, 1 << n) if not m.bit_count() % 2}
    short = sorted((value, m) for m, value in words.items() if m & 1)
    assert all(2*x >= w for x, _ in short)
    # A new direction can change the rank only at a word threshold.
    basis = {}
    thresholds = 0
    for size, m in short:
        d = m ^ short[0][1]
        while d and d.bit_length() in basis:
            d ^= basis[d.bit_length()]
        if d:
            basis[d.bit_length()] = d
        vectors = list(basis.values())
        gram = [sum(((u & v).bit_count() % 2) << j
                    for j, u in enumerate(vectors)) for v in vectors]
        r = ranks(gram)
        if base == 4:
            assert (1 << (2*r))*w <= 128*max(size, w)
        if base == 2 and size >= (2**k)*2*w:
            assert r >= k+1
        thresholds += 1
    assert len(set(labels)) == n
    if base == 2:
        # The pivot times any single additional label occurs by this cost.
        assert all(words[1 | (1 << j)] <= (1 << (k+1))*w for j in range(1, n))
        assert r >= k+1
    switches = 0
    for m, d in words.items():
        for i in range(n):
            if m >> i & 1:
                alt = [j for j in (1, 2, 3) if j != i and m != (1 << i | 1 << j)]
                assert alt
                y = (1 << i | 1 << alt[0])
                assert words[y] <= 2*d and not ((m ^ y) >> i & 1)
                assert gcd(words[m ^ y], labels[i]) == 1
                switches += 1
    return dict(base=base, extra_labels=k, dimension=n-1, pivot=p, words=len(words),
                thresholds=thresholds, switches=switches, rank_at_end=r)


if __name__ == "__main__":
    assert __debug__
    here = Path(__file__)
    out = dict(status="PASS", script_sha256=sha256(here.read_bytes()).hexdigest(),
               plateau=plateau(), offsets=offsets(), identities=identity(),
               halving=halving(), blocks=[block(k, base) for base in (2, 4)
                                         for k in (1, 3, 5, 7, 9)])
    data = json.dumps(out, indent=2, sort_keys=True) + "\n"
    here.with_suffix(".json").write_bytes(data.encode())
    print(data, end="")
