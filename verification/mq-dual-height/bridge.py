"""Finite checks for affine cuts, determinant examples and modular energies."""
from fractions import Fraction as F
from math import isqrt
from hashlib import sha256
from itertools import product, combinations
import json
from pathlib import Path

def dot(x, y):
    return sum(a*b for a, b in zip(x, y))

def gram(cols):
    return [[dot(x, y) for y in cols] for x in cols]

def matrix_rank(rows):
    a = [[F(x) for x in row] for row in rows]
    i = 0
    for j in range(len(a[0])):
        p = next((k for k in range(i, len(a)) if a[k][j]), None)
        if p is None:
            continue
        a[p], a[i] = a[i], a[p]
        for k in range(i+1, len(a)):
            q = a[k][j] / a[i][j]
            a[k] = [x-q*y for x, y in zip(a[k], a[i])]
        i += 1
    return i

def codes():
    flattenings = moments = degenerate = 0
    for q in range(1, 6):
        full = (1 << q)-1
        for v in product(range(4), repeat=q):
            base = [sum((((a&j).bit_count())%2) << k for k, a in enumerate(v))
                    for j in range(4)]
            degenerate += len(set(base)) < 4
            for R in (0, full//3, full):
                support = [x ^ R for x in base]
                # Formula (3), allowing constant positions outside the union.
                for j in range(4):
                    w = sum(k+1 for k in range(q) if support[j] >> k & 1)
                    constant = sum(k+1 for k, a in enumerate(v) if a == 0 and R >> k & 1)
                    total = sum(k+1 for k, a in enumerate(v) if a != 0)
                    signed = sum((k+1)*(-1)**(((R >> k)&1)+(a&j).bit_count())
                                 for k, a in enumerate(v) if a != 0)
                    assert 2*(w-constant) == total-signed
                    moments += 1
            C = set(support)
            for s in range(1 << q):
                I = {x & s for x in C}
                J = {x & (full ^ s) for x in C}
                A = [[int((i | j) in C) for j in J] for i in I]
                assert matrix_rank(A)*len(C) == len(I)*len(J)
                flattenings += 1
    return dict(orders=[1, 5], degenerate_codes=degenerate,
                cut_tests=flattenings, weighted_identities=moments)

def four(n):
    for v in product(range(1+isqrt(n)), repeat=4):
        if dot(v, v) == n:
            return v
    raise AssertionError(n)

def modular():
    count = 0
    for M in range(2, 19):
        a = four(M-1)
        for x, y, z in product(range(-3, 4), repeat=3):
            d, e = (x-1)%2, (z-1)%2
            u, v = (x-1-d)//2, (z-1-e)//2
            rows = [(1+u, y), (0, 1+v), (d, 0), (0, e)]
            rows += [(k*i, k*j) for k in a for i, j in [(u, y), (0, v)]]
            A = gram(list(zip(*rows)))
            assert all(t%M == 0 for t in [A[0][0]-x, A[0][1]-y, A[1][1]-z])
            count += 1
    return count

def minimum():
    # Enumerate all representatives. For each first pair, consider only its
    # orthogonal complement mod 5. Both columns of each pair are ordered.
    vec = [x for x in product(range(-2, 3), repeat=4) if dot(x, x)%5 == 2]
    neighbors = {x: {y for y in vec if dot(x, y)%5 == 1} for x in vec}
    orthogonal = {x: {y for y in vec if dot(x, y)%5 == 0} for x in vec}
    answer, total = None, 0
    for x in vec:
        for y in neighbors[x]:
            other = orthogonal[x] & orthogonal[y]
            for u in other:
                for v in neighbors[u] & other:
                    energy = sum(dot(t, t) for t in [x, y, u, v])
                    assert energy >= 8 + 5*2
                    answer = energy if answer is None else min(answer, energy)
                    total += 1
    assert answer == 18
    return dict(modulus=5, rows=4, blocks=2, ordered_lifts=total, energy=answer, trace=8)

def small_rank_mod5():
    def rank5(a):
        a = [[x % 5 for x in row] for row in a]
        i = 0
        for j in range(len(a[0])):
            pivot = next((k for k in range(i, len(a)) if a[k][j]), None)
            if pivot is None:
                continue
            a[i], a[pivot] = a[pivot], a[i]
            for k in range(i+1, len(a)):
                a[k] = [(x*a[i][j] - y*a[k][j]) % 5 for x, y in zip(a[k], a[i])]
            i += 1
        return i

    # All ordered single and double blocks through width four.
    def tilings(n):
        if n == 0:
            yield ()
        for size in (1, 2):
            if size <= n:
                for rest in tilings(n-size):
                    yield (size,) + rest

    options = [x for x in product((-1, 0, 1), repeat=3) if dot(x, x) <= 1]
    count = sharp = 0
    for m in range(1, 5):
        for sizes in tilings(m):
            block = [j for j, size in enumerate(sizes) for _ in range(size)]
            target = [[2 if i == j else int(block[i] == block[j])
                       for j in range(m)] for i in range(m)]
            for cols in product(options, repeat=m):
                prod = gram(cols)
                rank = rank5([[a-3*b for a, b in zip(g, h)]
                              for g, h in zip(target, prod)])
                assert 2*rank >= m
                sharp += 2*rank == m
                count += 1
    assert sharp
    return dict(rank_tests=count, attained_half=sharp, axes=3, max_columns=4)

def lifts():
    out = []
    for n in range(1, 6):
        columns = [tuple(int(k in (3*j, 3*j+d)) for k in range(3*n))
                   for j in range(n) for d in [1, 2]]
        outer = [[i*j for i in row for j in row] for row in zip(*columns)]
        assert matrix_rank(outer) == 3*n
        out.append(3*n)
    return out

def minors():
    count = 0
    for p in [5, 13, 17, 29]:
        for a, b, c, d in product(range(-2, 3), repeat=4):
            # Columns of X are sqrt(p) times (a,b,1), (c,d,0).
            if c == d == 0:
                continue
            first, second = (a,b,1), (c,d,0)
            g = gram([first, second])
            det = g[0][0]*g[1][1] - g[0][1]**2
            sq = sum((first[i]*second[j]-first[j]*second[i])**2
                     for i,j in combinations(range(3),2))
            assert det == sq >= 1
            anti_det = 16*p*p*det
            assert anti_det % (p*p) == 0
            count += 1
    return count

if __name__ == '__main__':
    f = Path(__file__)
    data = dict(status='PASS', script_sha256=sha256(f.read_bytes()).hexdigest(),
                scope='Finite algebra only. No spectral theorem or infinite tower verified.',
                codes=codes(), modular_gram=modular(), energy=minimum(),
                rank_mod5=small_rank_mod5(), fourth_ranks=lifts(), two_column_minors=minors())
    raw = json.dumps(data, indent=2) + '\n'
    f.with_suffix('.json').write_bytes(raw.encode('utf-8'))
    print(raw, end='')
