"""Exact finite tests of the coset decomposition and mixed differences."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(test, label):
    if not test:
        raise ValueError(label)


# A radical is stored as {squarefree radicand: coefficient}. Calculations
# are exact; inequalities alone use certified rational outer bounds.
def word(a, b):
    g = gcd(a, b)
    return (a//g)*(b//g)


def combine(*terms):
    out = {}
    for scalar, entry in terms:
        for d, a in entry.items():
            out[d] = out.get(d, 0) + scalar*a
    return {d: a for d, a in out.items() if a}


def times(x, y):
    return combine(*((a*b*gcd(d, e), {word(d, e): 1})
                     for d, a in x.items() for e, b in y.items()))


def lin(*terms):
    return tuple(combine(*((c, v[h]) for c, v in terms))
                 for h in range(len(terms[0][1])))


def norm2(v):
    return combine(*((1, times(x, x)) for x in v))


def upper(x):
    unit = 1 << 64
    total = F(0)
    for d, a in x.items():
        r = isqrt(d*unit*unit)
        if a > 0 and r*r != d*unit*unit:
            r += 1
        total += F(a*r, unit)
    return total


def le(x, limit, label):
    check(upper(x) <= limit, label)


def diff(table, i, j, x=0):
    return lin((1, table[x | i | j]), (-1, table[x | i]),
               (-1, table[x | j]), (1, table[x]))


def signs(mask):
    return (-1)**mask.bit_count()


def pairs(n):
    return list(combinations([1 << i for i in range(n)], 2))


def bernoulli(table, degree, denom):
    # These are finite tests at rational t, not a proof of Bernstein's bound.
    n = (len(table)-1).bit_length()
    centered = [lin((1, row), (-1, table[0])) for row in table]
    energies = [norm2(row) for row in centered]
    for x, u in enumerate(energies):
        le(u, 4*x.bit_count()*denom, "centered norm")
    for h in range(1, 9):
        t = F(h, 9)
        prob = lambda x, size: t**x.bit_count()*(1-t)**(size-x.bit_count())
        second = []
        for i, j in pairs(n):
            avg = lin(*((prob(x, n-2), diff(table, i, j, x))
                        for x in range(1 << n) if not x & (i | j)))
            second.append(norm2(avg))
        energy = combine(*((prob(x, n), u) for x, u in enumerate(energies)))
        excess = combine((-1, energy), *((t*t*(1-t)**2, v) for v in second))
        le(excess, 0, "second-order Bessel")
        le(energy, 4*n*t*denom, "Bernoulli energy")
    at_zero = combine(*((1, norm2(diff(table, i, j))) for i, j in pairs(n)))
    bound = 4*n*(2*degree-1)**2
    le(at_zero, bound*denom, "origin derivative bound")
    return {"dimension": n, "degree": degree, "tested_t": "1/9 through 8/9",
            "mixed_energy_upper": str(upper(at_zero)/denom), "bound": bound}


def product_rule(table, mask):
    twisted = [lin((signs(x & mask), row)) for x, row in enumerate(table)]
    for i, j in pairs((len(table)-1).bit_length()):
        a, b = signs(i & mask), signs(j & mask)
        rhs = lin((a*b, diff(table, i, j)),
                  (a*(b-1), lin((1, table[i]), (-1, table[0]))),
                  (b*(a-1), lin((1, table[j]), (-1, table[0]))),
                  ((a-1)*(b-1), table[0]))
        check(diff(twisted, i, j) == rhs, "mixed product rule")
    return twisted


def abstract_test():
    # Scalar entries with radicand 1 give ordinary rational cube polynomials.
    table = []
    for x in range(32):
        a, b, c, d, e = [(x >> i) & 1 for i in range(5)]
        table.append(({1: 1+a+b*c-d*e}, {1: 2-b+c*d*e}, {1: a*b-e}))
    for mask in range(32):
        product_rule(table, mask)
    return {"product_rule_instances": 32*10, "bessel": bernoulli(table, 3, 4)}


def nearest_sqrt(a, b=1):
    k = isqrt(a//b)
    return k + int(4*a > b*(2*k+1)**2)


def rotate(v, u, d, length, pairs_):
    check(u*u+d == length*length, "integer rotation parameters")
    out = list(v)
    for i, j in pairs_:
        out[i] = combine((u, v[i]), (1, times({d: 1}, v[j])))
        out[j] = combine((u, v[j]), (-1, times({d: 1}, v[i])))
    check(norm2(out) == combine((length**2, norm2(v))), "rotation identity")
    return tuple(out)


def field_test():
    blocks = [(3, 19), (5, 23), (7, 29), (11, 31)]
    n = len(blocks)
    primes = sum((list(b) for b in blocks), [])
    check(len(set(primes)) == 2*n and all(p > 2 and all(p % q for q in range(2, isqrt(p)+1))
          for p in primes), "distinct odd primes")
    ds = [prod(b) for b in blocks]
    D = max(ds)
    check(min(ds) >= 4*n, "size condition")
    m = [nearest_sqrt(d) for d in ds]
    a = [nearest_sqrt(16*D, d) for d in ds]
    roots = tuple({1: t*k, d: t} for t, k, d in zip(a, m, ds))
    y = rotate(roots, 13, ds[0]*ds[1], 82, ((0, 1), (2, 3)))
    h = prod(p for p, q in blocks)
    y = rotate(y, 1, h, 34, ((0, 2), (1, 3)))
    L = 82*34
    check(norm2(y) == combine((L*L, norm2(roots))), "scaled sum")
    denom = 64*L*L*D   # All vectors below have the common scale 8*L*sqrt(D).
    cube = range(1 << n)
    anchors = (1, word(h, ds[0]))
    support = sorted(set().union(*(set(v) for v in y)))
    check(set(anchors) <= set(support), "anchors must occur")
    words = [prod(d for i, d in enumerate(ds) if x >> i & 1) for x in cube]
    lookup = {word(e, w): (c, j) for c, e in enumerate(anchors) for j, w in enumerate(words)}
    check(len(lookup) == len(anchors)*len(words) and set(support) <= lookup.keys(), "cosets")
    k = max(1, max(lookup[d][1].bit_count() for d in support))
    tables = []
    for c in range(len(anchors)):
        # The coordinates x_i=0 mean negative signs on sqrt(d_i).
        tables.append([tuple({d: b*signs(lookup[d][1] & ~x) for d, b in v.items()
                              if lookup[d][0] == c} for v in y) for x in cube])
    direct = [sum((table[x] for table in tables), ()) for x in cube]
    u = norm2(direct[0])
    le(u, F(denom, 32), "negative corner")
    bessel = bernoulli(direct, k, denom)

    def flip(d, selected):
        return (-1)**sum(d % p == 0 for p in selected)

    def embed(selected):
        return tuple({d: b*flip(d, selected) for d, b in v.items()} for v in y)

    # Directly average the 2^8 real embeddings by their prescribed signs.
    bases = []
    for x in cube:
        fiber = [tuple(p for i, p in enumerate(primes) if w >> i & 1)
                 for w in range(1 << len(primes))
                 if all(((w >> (2*i)) & 3).bit_count() % 2 == 1-(x >> i & 1)
                        for i in range(n))]
        check(len(fiber) == 1 << n, "fiber size")
        if x == 0:
            bases = fiber
        for v in fiber:
            actual = embed(v)
            predicted = lin(*((flip(e, v), table[x]) for e, table in zip(anchors, tables)))
            check(actual == predicted, "coset values")
            check(norm2(actual) == norm2(direct[x]), "pointwise squared length")

    # Integer weights floor(log2(p/4)), clipped to at least one for p>=5.
    # The estimates below use these rational probabilities, not exact logs.
    weights = [(0 if p == 3 else max(1, p.bit_length()-3)) for p in primes]
    probabilities = []
    for j in range(n):
        s, t = weights[2*j:2*j+2]
        probabilities.append((F(s, s+t), F(t, s+t)))
    influences = {d: sum(prob for row, b in zip(probabilities, blocks)
                         for prob, p in zip(row, b) if d % p == 0) for d in support}
    q = max(F(1), *(influences[e] for e in anchors))
    Q = max(influences.values())
    check(k <= 2*Q, "degree by expected flips")
    expectation = {}
    total = F(0)
    max_anchor = 0
    for choice in product(range(2), repeat=n):
        selected = [b[i] for b, i in zip(blocks, choice)]
        prob = prod(row[i] for row, i in zip(probabilities, choice))
        total += prob
        masks = [sum(1 << i for i, p in enumerate(selected) if e % p == 0) for e in anchors]
        if prob:
            max_anchor = max(max_anchor, *(mask.bit_count() for mask in masks))
        twisted = [product_rule(table, mask) for table, mask in zip(tables, masks)]
        for i, j in pairs(n):
            energy = combine(*((1, norm2(diff(t, i, j))) for t in twisted))
            raw = {}
            for base in bases:
                values = {x: embed(set(base) ^ {p for h, p in enumerate(selected) if x >> h & 1})
                          for x in (0, i, j, i | j)}
                raw = combine((1, raw), (1, norm2(diff(values, i, j))))
            check(raw == combine((len(bases), energy)), "conditional mixed second moment")
            expectation = combine((1, expectation), (prob, energy))
    check(total == 1 and max_anchor == n, "choice distribution and large anchor")
    first = 4*(4*n*(2*k-1)**2 + 16*n*q)
    rhs = combine((first*denom, {1: 1}), (32*q*q, u))
    last = 64*n*k*k + 65*n*q
    le(combine((1, expectation), (-1, rhs)), 0, "expected mixed energy")
    le(rhs, last*denom, "simplified bound")
    return {"blocks": blocks, "d": ds, "m": m, "a": a, "L": L,
            "support": support, "anchors": anchors, "k": k,
            "embeddings": len(bases)*len(cube), "conditional_mixed_moments": len(cube)*len(pairs(n)),
            "product_rule_instances": len(cube)*len(tables)*len(pairs(n)),
            "probabilities": [[str(x) for x in row] for row in probabilities],
            "max_anchor_flips_positive_probability": max_anchor, "q": str(q), "Q": str(Q),
            "u_upper": str(upper(u)/denom), "bessel": bessel,
            "expected_mixed_energy_upper": str(upper(expectation)/denom),
            "first_bound_upper": str(upper(rhs)/denom), "last_bound": str(last)}


def family_tests():
    # Exact GF(2) checks for both examples. No search for minimum length.
    n, X = 6, 4096
    labels = [p for p in range(X+1, 2*X, 4)
              if all(p % q for q in range(2, isqrt(p)+1))]
    edges = list(combinations(range(2*n+1), 2))
    check(len(labels) >= len(edges) + 2*n*n, "enough primes")
    stars = [{labels[j] for j, edge in enumerate(edges) if i in edge}
             for i in range(2*n+1)]
    private = [s.difference(set().union(*(stars[j] for j in range(n) if i != j)))
               for i, s in enumerate(stars[:n])]
    check(all(len(s) == n+1 for s in private), "private edges")
    D = max(map(prod, stars[:n]))
    for h in private:
        check(prod(h)**5 >= D*4**(5*len(h)), "private log mass")

    def relations(words):
        count = 0
        for I in range(1 << len(words)):
            w = set()
            for i, s in enumerate(words):
                if I & (1 << i):
                    w ^= s
            count += not w
        return count

    check(relations(stars) == 2, "only the empty and full cuts")
    offset = len(edges)
    blocks = [set(labels[offset+i*n:offset+(i+1)*n]) for i in range(2*n)]
    cyclic = [set() for _ in range(n)]
    for j, block in enumerate(blocks):
        for h in range(2+j//n):
            cyclic[(j+h) % n] |= block
    check(all(len(s) == 5*n and prod(s) % 4 == 1 for s in cyclic), "cyclic products")
    check(all(sum(p in s for s in cyclic) in (2, 3) for p in set.union(*cyclic)),
          "no private primes")
    check(relations(cyclic) == 1, "independent cyclic words")
    for i in range(n):
        for p, q in product(blocks[(i+1) % n], blocks[n+i]):
            moved = [j for j, s in enumerate(cyclic) if (p in s) != (q in s)]
            check(moved == [i], "paired flip")
    return {"n": n, "prime_interval": [X, 2*X],
            "clique_edges": len(edges), "clique_rank": 2*n,
            "private_per_selected_vertex": n+1, "cyclic_rank": n,
            "cyclic_labels": 2*n*n, "paired_flips_tested": n**3}


if __name__ == "__main__":
    script = Path(__file__).resolve()
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "abstract_cube": abstract_test(), "multiquadratic": field_test(),
              "families": family_tests()}
    script.with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS", result["script_sha256"])
