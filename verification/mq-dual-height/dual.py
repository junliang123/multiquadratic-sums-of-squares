"""Finite experiments for the double-height transfer. Python >= 3.10."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random

q0 = F(4, 3)
cap = F(2, 3)
c = F('.44')
pair_limit = F('1.002')
rng = Random(20261217)


def limits(u):
    return (max(u) <= cap and min(u) <= c and max(u) + min(u) <= pair_limit
            and sum(u) <= 2 * pair_limit)


def step(weights, y, z, u, b, counts):
    # Index zero is the omitted maximum prime.
    assert max(weights) == weights[0] and 0 not in y | z
    assert limits(u) and max(u) < b / 2 and b >= F('1.33')
    total = sum(weights)
    def size(group):
        return F(sum(weights[i] for i in group), total)
    M = size(y | z)
    p = F(weights[0], total)
    R = set()
    for part in [y-z, z-y, y & z]:
        a, d = set(), set()
        for i in sorted(part):
            if size(a) > size(d):
                a, d = d, a
            a.add(i)
        R.update(min([a, d], key=size))
    def labels():
        return [R, R ^ y, R ^ z, R ^ y ^ z]
    x = list(map(size, labels()))
    assert max(x) <= min(1-p, (1+p)/2, cap)
    assert sum(x) == 2*M and max(x)+min(x) <= M and sum(sorted(x)[-2:]) <= 1
    desc = sorted(range(4), key=u.__getitem__, reverse=True)
    B, a = max(u), min(u)
    H, L = max(x), min(x)
    if a+b*L > c*(1+b):
        counts['toggle'] += 1
        goal = (c*(1+b)-a)/b
        assert goal >= c
        while min(x) > goal:
            last = min(x)
            R ^= {min(labels()[x.index(last)])}
            x = list(map(size, labels()))
            assert min(x) < last and max(x)+min(x) <= M and max(x) <= 1-goal
            counts['single_prime_changes'] += 1
        shift = desc[3] ^ x.index(min(x))
    elif B+b*H < b:
        counts['direct'] += 1
        shift = desc[3] ^ x.index(L)
    else:
        assert H > F(1, 2) and M <= 2*(1-H)
        if u[desc[2]] < b*(1-H):
            counts['third'] += 1
            shift = desc[2] ^ x.index(H)
        else:
            counts['fourth'] += 1
            shift = desc[3] ^ x.index(H)
    new = [(u[j]+b*x[j ^ shift])/(1+b) for j in range(4)]
    assert all(u[j] < b*(1-x[j ^ shift]) for j in range(4))
    assert limits(new) and max(x) <= cap
    counts['steps'] += 1
    return new


def chains():
    counts = Counter()
    triples = [1, 1, 1]
    for nums in [(60, 50, 40, 33), (60, 48, 47, 39), (54, 52, 51, 33)]:
        step(triples, {1}, {2}, [F(a, 100) for a in nums], F('1.33'), counts)
    for n in [31, 61, 91, 1001]:
        step([1]*n, set(range(1, n, 2)), set(range(2, n, 2)),
             [F('.44')]*4, q0, counts)
    for rep in range(80):
        # Simulated first eight levels. First seven use the limiting 1/2 bound.
        early = F(1, 2) + F(1, 6) / F('2.33')**7
        u = [(early+F('1.33')*F(v, 100))/F('2.33') for v in (39, 61, 61, 39)]
        for j in range(48):
            b = rng.choice([q0, F(135, 100), F(3, 2), F(2), F(14)])
            n = rng.choice([3, 4, 7, 13, 21, 32])
            weights = ([1]*n if j % 2 == 0 else
                       sorted([rng.randrange(1, 101) for _ in range(n)], reverse=True))
            A, B = [{i for i in range(1, n) if rng.randrange(3)} for _ in range(2)]
            u = step(weights, A, B, u, b, counts)
    assert all(counts[k] for k in ['toggle', 'direct', 'third', 'fourth'])
    return dict(counts)


def numeric():
    b = F('1.33')
    assert F(1, 2)+F(1, 6)/(1+b) < b/2
    assert F(1, 2)+F(1, 6)/(1+b)**7 < F('.501')
    assert F('.501') < b*(1-F('.61'))
    assert (F('.501')+b*F('.39'))/(1+b) < c
    reserve = (cap-F('.61'))*(1+b)**8
    assert reserve > 49 and reserve-F(1, 3) > 32
    assert c*(1+b) > pair_limit and c < b/3
    assert 1+200*(F('.6')-b/2) == -12
    # Binary logarithms for log(1/kappa), log q, log Q, log P.
    cases = 0
    for cost, extra, far, extra_new in product([0, 2, 21, 300, 2000],
                                              [0, 10, 1000], [200, 3000], [0, 40, 100]):
        small = max(10, 300*cost) + extra
        Q = far*small
        P = q0*Q-cost+extra_new
        assert P >= b*Q
        assert 3-17*small <= -1-F(cost, 2)
        assert 3-17*small + cap*Q + P/2 <= -1-F(cost, 2)+cap*(Q+P)
        assert 2-17*small+cap*Q+P <= Q+P-4
        assert 3-17*small+F(cost, 2) < 0
        assert reserve*small > cost/2
        cases += 1
    return dict(reserve=str(reserve), end_cases=cases,
                min_gap=str(c*(1+b)-pair_limit), third_gap=str(b/3-c))


def norms():
    # N(g) = (||U+sV||^2+w||V||^2)^2-4w((U+sV).V)^2.
    # Here the branch coefficient is s +/- sqrt(w), t=2sqrt(w).
    n = zero = 0
    for w, u, v, x, y in product([2, 3, 5, 13, 41, 97, 113], range(-2, 3),
                                 range(-2, 3), range(-2, 3), range(-2, 3)):
        s = 1
        while s*s < w:
            s += 1
        h, k = u+s*x, v+s*y
        W = h*h+k*k+w*(x*x+y*y)
        R = 2*(h*x+k*y)
        norm = W*W-w*R*R
        N = max(u*u+v*v, x*x+y*y, 1)
        assert 0 <= norm <= (N*2*(2*s+2))**2
        assert norm <= (W + s*abs(R))**2
        n += 1
        zero += int(norm == 0)
    return dict(paired_quadratic_norms=n, zero=zero)


if __name__ == '__main__':
    source = Path(__file__)
    result = dict(status='PASS', script_sha256=sha256(source.read_bytes()).hexdigest(),
                  scope='Toy quadratic norms and rational weight models. No infinite field test.',
                  limits=numeric(), choices=chains(), norms=norms())
    raw = json.dumps(result, indent=2) + '\n'
    source.with_suffix('.json').write_bytes(raw.encode('utf-8'))
    print(raw, end='')
