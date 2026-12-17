"""Exact finite tests of the Walsh constants, shrinking masks and pivot pairs."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import json


def transform(values):
    a = values.copy()
    width = 1
    while width < len(a):
        for start in range(0, len(a), 2 * width):
            for i in range(start, start + width):
                x, y = a[i], a[i + width]
                a[i], a[i + width] = x + y, x - y
        width *= 2
    return a


def binary_rank(rows):
    basis = {}
    for x in rows:
        while x and x.bit_length() in basis:
            x ^= basis[x.bit_length()]
        if x:
            basis[x.bit_length()] = x
    return len(basis)


def spectra(k=6):
    pairs = list(combinations(range(k), 2))
    size = 1 << k
    points = list(range(size))
    products = [sum(((x >> i & 1) & (x >> j & 1)) << t
                    for t, (i, j) in enumerate(pairs)) for x in points]
    histogram = Counter()
    pairings = 0
    for m in range(1 << len(pairs)):
        rows = [0] * k
        for t, (i, j) in enumerate(pairs):
            if m >> t & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        r = binary_rank(rows)
        assert r % 2 == 0
        histogram[r] += 1
        sign = [1 - 2 * ((v & m).bit_count() % 2) for v in products]
        wt = transform(sign)
        loss = 1 << (r // 2)
        assert {abs(w) for w in wt} <= {0, size // loss}
        assert sum(map(abs, wt)) == size * loss
        assert sum(w != 0 for w in wt) == 1 << r
        # Test the integral convolution and pairing on a deterministic
        # list of old-field integer vectors with exact auxiliary weights.
        if m % 31:
            continue
        z = [((m * (x + 1) + x * x + 2) % 13) - 6 for x in points]
        a = [s * val for s, val in zip(sign, transform(z))]
        weights = [1 + (x * 13 + m) % 17 for x in points]
        expected = [sum(wt[t] * z[t ^ e] for t in points) for e in points]
        assert transform(a) == expected
        assert all(y * loss % size == 0 for y in expected)
        y = [v * loss // size for v in expected]
        x = transform([j * w for j, w in zip(a, weights)])
        # x is scaled by size. Test both sides of the absolute pairing.
        least = min(w for j, w in zip(a, weights) if j)
        inner = sum(j * h for j, h in zip(x, y))
        assert max(map(abs, x)) * sum(map(abs, y)) >= inner
        assert inner * loss >= least * size * sum(v * v for v in y) > 0
        pairings += 1
    return dict(dimension=k, ranks=dict(sorted(histogram.items())),
                spectra=sum(histogram.values()), integer_pairings=pairings)


def xor(a, b):
    return a * b // gcd(a, b) ** 2


def cost(d, s):
    return Fraction(d, gcd(d, s) ** 2)


def span(words):
    current = [1]
    for v in words:
        current += [xor(v, x) for x in current]
    assert len(set(current)) == len(current)
    return current


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def pivot_tests():
    triples = [(53, 61, 73), (89, 97, 101), (109, 113, 137), (149, 157, 173)]
    labels = [x for group in triples for x in group]
    assert all(prime(x) and x % 4 == 1 for x in labels)
    # For this finite model the pivots are chosen by a smaller rule.
    # We compute the actual full minima directly, without using growth.
    old, masks, pivots = 1, [], []
    for i, (a, b, c) in enumerate(triples, 1):
        masks.append(old * b)
        old *= a
        p = i * old * b * 4 + 1
        while not prime(p) or p in labels + pivots:
            p += 4
        pivots.append(p)
    words = [s * p for s, p in zip(masks, pivots)]
    pure = list(map(prod, triples))
    domain = span(pure + words)
    all_s, all_w = span(masks), span(words)
    counts = Counter()
    minima = {}
    bad = {}
    slopes = 0
    for u, (s, w) in enumerate(zip(all_s, all_w)):
        p = prod(t for i, t in enumerate(pivots) if u >> i & 1)
        assert s * p == w
        costs = []
        for d in domain:
            if gcd(d, p) > 1:
                continue
            rate = cost(d, s)
            assert rate == Fraction(xor(d, w), w)
            counts[u.bit_count()] += 1
            if d > 1:
                costs.append(rate)
        minima[u] = str(min(costs))
        if u.bit_count() == 1:
            assert min(costs) > 1
        if u.bit_count() == 2:
            i = (u & -u).bit_length() - 1
            a, b, c = triples[i]
            assert gcd(p, pure[i]) == 1
            value = cost(pure[i], s)
            assert value == Fraction(c, a * b) < 1
            bad[u] = str(value)
        for i, a in enumerate(masks):
            if u >> i & 1:
                continue
            f = gcd(a, s)
            t_squared = Fraction(words[i], f * f)
            assert t_squared == cost(words[i], s)
            assert (s * t_squared).denominator == 1
            assert gcd(words[i], p) == 1
            assert t_squared / xor(s, a) == Fraction(pivots[i], s)
            slopes += 1
    return dict(pivots=pivots, cases_by_subset_size=dict(counts),
                minimum_nonempty_cost_by_mask=minima, pair_witnesses=bad,
                slopes=slopes)


def local_ranks():
    tags = [(7, 11, 103), (19, 23, 211), (31, 43, 419),
            (47, 59, 719), (67, 71, 811)]
    flat = sum((list(t) for t in tags), [])
    assert len(set(flat)) == len(flat)
    assert all(p % 4 == 3 and prime(p) for p in flat)

    def rank(words):
        rows = [sum((sum(gcd(x, y) % p == 0 for p in flat) % 2) << i
                    for i, y in enumerate(words)) for x in words]
        return binary_rank(rows)

    w = [a * c for a, c, b in tags]
    v = [b * c for a, c, b in tags]
    global_rank = rank(w + v)
    assert global_rank == 2 * len(tags)
    checks = 0
    for mask in range(1 << len(tags)):
        chosen = [i for i in range(len(tags)) if mask >> i & 1]
        assert rank([v[i] for i in chosen]) == 0
        s = prod(tags[i][1] for i in chosen)
        for d in span(v + [z for i, z in enumerate(w) if i not in chosen]):
            local = prod(Fraction(tags[i][2], tags[i][1]) for i in chosen
                         if d % tags[i][1] == 0)
            rest = prod(p for i, group in enumerate(tags) if i not in chosen
                        for p in group if d % p == 0)
            assert cost(d, s) == rest * local
            assert d == 1 or cost(d, s) > 1
            checks += 1
    return dict(global_rank=global_rank, active_rank=0, cost_checks=checks)


def thinning():
    # In each projection the last two masks agree. Outside it only the
    # earlier product is cleared, even when masks overlap.
    labels = [3, 5, 7, 11]
    universe = span(labels)
    checks = 0
    for q in universe:
        for a in universe:
            for b in universe:
                if gcd(a, q) != gcd(b, q):
                    continue
                for s in universe:
                    j = xor(a, b)
                    total = xor(s, j)
                    assert gcd(total, q) == gcd(s, q)
                    for p in labels:
                        v = lambda n: int(n % p == 0)
                        assert 2 * v(s) - v(total) >= -v(j)
                    checks += 1
    return checks


if __name__ == "__main__":
    assert __debug__
    here = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(here.read_bytes()).hexdigest(),
                  walsh=spectra(), moving_domains=pivot_tests(),
                  local_ranks=local_ranks(), projection_and_clearing=thinning())
    body = json.dumps(result, indent=2, sort_keys=True) + "\n"
    here.with_suffix(".json").write_bytes(body.encode())
    print(body, end="")
