"""Exact finite checks for the quadratic congruence and prime blocks."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod
from pathlib import Path
import json
import sys


def det(a, b, c):
    return sum(a[i] * (b[(i+1) % 3]*c[(i+2) % 3] -
                       b[(i+2) % 3]*c[(i+1) % 3]) for i in range(3))


def psd(m):
    for u in range(m+1):
        for f in range(m+1):
            r = isqrt(u*f)
            for v in range(-r, r+1):
                if u or f:
                    yield u, v, f


def sieve(m, radius, modulus, twice_center):
    """Enumerate all rational integer witnesses, not just rank-one ones."""
    assert modulus % 2 and 24*m**3*(2*radius+1)**3 < modulus
    witnesses = {}
    trials = 0
    for k in range(-radius, radius+1):
        t = twice_center+2*k
        for u, v, f in psd(m):
            trials += 1
            if (4*u+4*v*t+f*t*t) % modulus:
                continue
            assert f
            row = (u+2*k*v+k*k*f, 2*v+2*k*f, f)
            assert (4*row[0]+2*twice_center*row[1]+twice_center**2*f) % modulus == 0
            witnesses.setdefault(k, set()).add(row)
    rows = sorted(set().union(*witnesses.values()))
    if rows:
        a = rows[0]
        b = next((r for r in rows if any(r[i]*a[2] != a[i]*r[2] for i in (0, 1))), a)
        assert all(det(a, b, r) == 0 for r in rows)
    h = len(witnesses)
    assert h*h <= 120**2*m
    if (twice_center**2+4) % modulus == 0:
        assert set(witnesses) == set(range(-isqrt(m-1), isqrt(m-1)+1))
    if h >= 3:
        assert prod(max(r[2] for r in v) for v in witnesses.values()) * factorial(h-2)**2 <= (100*m)**h
    if twice_center == modulus:
        assert set(witnesses) == set(range(-isqrt(m), isqrt(m)+1))
    return dict(M=m, L=modulus, radius=radius, twice_center=twice_center, trials=trials,
                positions=sorted(witnesses), witnesses=sum(map(len, witnesses.values())),
                distinct_translated_rows=len(rows))


def determinants():
    # No size hypothesis here. Include determinants which are nonzero multiples of L.
    count = nonzero = singular = 0
    example = None
    for L in (3, 5, 7, 9, 15, 35):
        for t in range(1, 2*L, 2):
            rows = set()
            for k in range(-2, 3):
                for u,v,f in psd(2):
                    if not (4*u+4*(t+2*k)*v+(t+2*k)**2*f) % L:
                        rows.add((u+2*k*v+k*k*f, 2*v+2*k*f, f))
            for r in combinations(sorted(rows), 3):
                d = det(*r)
                assert d % L == 0
                count += 1
                if d:
                    nonzero += 1
                    if example is None:
                        example = dict(rows=r, value=d, L=L, twice_center=t)
                else:
                    singular += 1
    assert nonzero and singular
    return dict(count=count, nonzero=nonzero, singular=singular, first_nonzero=example)


def proth_above(n):
    # If p divides a = 1 + t*2^k, the congruence forces 2^k | p-1.
    k = n.bit_length()
    for t in range(1, 1 << k, 2):
        a = 1+(t << k)
        if pow(3, (a-1)//2, a) == a-1:
            assert (1 << k)**2 > a > n and a % 4 == 1
            return a
    raise AssertionError("no prime found")


def composite_directions():
    blocks = []
    for seed in (51, 179, 543):
        q1 = proth_above(seed)
        q2 = proth_above(q1**5)
        p = proth_above((q1*q2)**5)
        # E = 2+sqrt(q1), M_j here denotes B_rho. Record sixth powers.
        e = 3+isqrt(q1)
        a = q1*q2
        assert p > a*e**2 and q2 > q1**5
        weights6 = [Fraction(q1**9, q2**2), Fraction(1, q1**2)]
        assert all(0 < f < 1 for f in weights6)
        assert all((p*q1*q2)//q >= q1 for q in (p,q1,q2))
        blocks.append(dict(primes=[q1,q2,p], E_upper=e,
                           pivot_margin_floor=p//(a*e**2), sieve_summands_pow6=list(map(str, weights6))))
    assert len({p for b in blocks for p in b["primes"]}) == 9
    return blocks


def prepass():
    # Exact primality by trial division for an eight-label block.
    def prime(n):
        return all(n % q for q in range(3, isqrt(n)+1, 2))
    n = 20
    labels = {}
    for size, label in zip((5,5,3,3,1,1,7,9), (1,9,3,5,2,4,6,8)):
        v = next(a for a in range(n**size+1, 2*n**size, 4) if a not in labels and prime(a))
        labels[v] = label
    w = prod(q for q in labels if labels[q] & 1)
    span = {0}
    def get(x):
        return prod(q for q, t in labels.items() if t ^ x in span)
    def remove(x):
        span.update([t ^ x for t in span])
    assert all(get(x)**2 < w for x in (1,3,5,9))
    assert get(8)**2 > w > get(6)**2
    remove(8)
    j = get(1)
    a = w//j
    assert j > a
    remove(1)
    assert get(6) > a and gcd(get(6), a) == 1
    initial = {x: str(Fraction(get(x), a)) for x in (2,4,6)}
    remove(6)
    assert get(2) == get(4) and get(2) % a == 0 and get(2) > a
    final = get(2)//a
    remove(2)
    assert len(span) == 16
    return dict(labels=sorted(labels.items()), main=w, pivot=j, denominator=a,
                initial_scores=initial, last_score=final)


def scaled_gram():
    # Work over Q(sqrt(5)), on anti-vectors with coordinates sqrt(5)*r/5.
    # The old norm and old cross term are integral iff the two residue
    # vectors span a totally isotropic space over F_5.
    checks = moving = 0
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    isotropic = [x for x in product(range(-4,5), repeat=2) if dot(x,x) % 5 == 0]
    for x,y in product(isotropic, repeat=2):
        if dot(x,y) % 5:
            continue
        u,v,f = (dot(x,x)//5, dot(x,y)//5, dot(y,y)//5)
        assert v*v <= u*f
        for t in range(1, 11, 2):
            if any((2*a+t*b) % 5 for a,b in zip(x,y)):
                continue
            assert (4*u+4*t*v+t*t*f) % 5 == 0
            checks += 1
            moving += int(bool(u or f))
    assert moving
    return dict(valid=checks, nontrivial=moving)


def run():
    L = 10**15+37
    centers = [(L,L), (L,L+6), (L,L+1), (10**16+1,2*10**8+10**16+1)]
    return dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                scope="Finite exact models only. The interval theorem and infinite transfer require proof.",
                windows=[sieve(m, 15, l, t) for m in (4,9,16,25) for l,t in centers],
                divisibility=determinants(), scaled=scaled_gram(), blocks=composite_directions(),
                prepass=prepass())


if __name__ == "__main__":
    path = Path(__file__).with_suffix(".json")
    data = run()
    raw = (json.dumps(data, ensure_ascii=False, indent=2)+"\n").encode()
    if sys.argv[1:] == ["--check"]:
        assert path.read_bytes() == raw
    elif not sys.argv[1:]:
        path.write_bytes(raw)
    else:
        raise SystemExit("Use no arguments or --check")
    print(data["status"], sum(w["trials"] for w in data["windows"]), data["divisibility"], data["scaled"])
