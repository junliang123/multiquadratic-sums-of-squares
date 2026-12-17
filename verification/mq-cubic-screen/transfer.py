"""Integer certificates for the two congruences and an explicit three-row transfer."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
import json
import sys


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def sub(u, c, v):
    return tuple(x-c*y for x, y in zip(u, v))


def det(a, b, c):
    return sum(a[j]*(b[(j+1)%3]*c[(j+2)%3]-c[(j+1)%3]*b[(j+2)%3]) for j in range(3))


def gs(rows):
    basis = []
    norms = []
    for a in rows:
        z = a
        for v,h in zip(basis,norms):
            z = sub(z, Q(dot(a,v),h), v)
        basis.append(z)
        norms.append(dot(z,z))
    return basis,norms


def reduce_rows(rows):
    # Only a way to find a basis. The verifier uses no reduction guarantees.
    rows = list(rows)
    k = 1
    while k < 3:
        star, h = gs(rows)
        for j in reversed(range(k)):
            rows[k] = sub(rows[k], round(Q(dot(rows[k],star[j]),h[j])), rows[j])
        mu = Q(dot(rows[k],star[k-1]),h[k-1])
        if h[k] >= (Q(3,4)-mu*mu)*h[k-1]:
            k += 1
        else:
            rows[k],rows[k-1] = rows[k-1],rows[k]
            k = max(k-1,1)
    return rows


def lattice(A, d, t, bound):
    original = [(A,0,0),(-2*t*d,d,0),(t*t,-t,1)]
    basis = reduce_rows(original)
    assert A % d == 0 and abs(det(*basis)) == A*d
    for a,v,f in basis:
        assert (a+2*t*v+t*t*f) % A == (v+t*f) % d == 0
    g1 = dot(basis[0],basis[0])
    g2 = g1*dot(basis[1],basis[1])-dot(basis[0],basis[1])**2
    g3 = (A*d)**2
    heights = [Q(g1),Q(g2,g1),Q(g3,g2)]
    assert heights == gs(basis)[1] and prod(heights) == g3
    assert min(heights) > bound**2
    return dict(A=A, d=d, basis=basis, squared_volumes=[1,g1,g2,g3],
                required_lower_bound=bound,
                certified_factor_floor=isqrt(int(min(heights)))//bound)


def proth(e):
    # An odd prime r dividing n must have 2^k dividing r-1.
    # Two such factors (including multiplicities) would have product > n.
    k = e-16
    for v in range(65537, 131072, 2):
        n = 1+(v << k)
        if pow(3,(n-1)//2,n) == n-1:
            assert n % 4 == 1 and (1 << (2*k)) > n
            return n
    raise AssertionError(e)


def example():
    p,q,J = (proth(e) for e in (112,163,400))
    assert p**10 < q**7 and q**2 < p**3
    assert (p*q)**10 < J**7 and J**2 < (p*q)**3
    w = p*q*J
    t = isqrt(w)+1
    t += 1-t%2
    assert t%2 == 1 and (t-2)**2 < w < t*t and w % 4 == 1
    rows = [(1,1),(2,3),(3,4)]
    assert (rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]) == 1
    assert rows[2] == tuple(x+y for x,y in zip(*rows[:2]))
    G = [tuple(sum(rows[j][a]*rows[j][b] for j in range(3) if mask >> j & 1)
               for a,b in ((0,0),(0,1),(1,1))) for mask in range(8)]
    N = max(max(v) for v in G)
    assert N == 26 and J > (18*N)**2*p*q
    # With offset <=1 the two branches give |Lambda| <= 18*N/sqrt(w).
    certificates = []
    for b,L,kappa in ((p,q,2),(1,p,1)):
        certificates.append(lattice(b*L,b,t,3*16*N*kappa*b))
    coords = []
    for x,y,z in G:
        # Coordinates on (1,sqrt(w)) of four times the sum, y denotes the Gram cross term.
        coords.append((4*x+4*t*y+(t*t+w)*z, 4*y+2*t*z))
    pairs = 0
    for i,j in combinations(range(8),2):
        assert all(x<y for x,y in zip(G[i],G[j]))
        assert all(x<y for x,y in zip(coords[i],coords[j]))
        pairs += 1
    return dict(primes=[p,q,J], w=w, t=t, N=N, rows=rows, subset_grams=G,
                comparisons=pairs, lattice_certificates=certificates)


def identities():
    # Exact exterior coordinates and length interpolation at three points.
    tests = 0
    for d,A in ((1,1),(1,21),(3,21),(5,25),(4,12),(9,81)):
        for x in range(-5,6):
            for a,c,f in product(range(-2,3), repeat=3):
                z = (A*a,d*c,f)
                u,v,w = (z[0]-2*x*z[1]+x*x*z[2],z[1]-x*f,f)
                assert (u+2*x*v+x*x*w)%A == (v+x*w)%d == 0
                r = (A*(1+c),d*(f-1),2*a+1)
                h,i,j = (r[0]-2*x*r[1]+x*x*r[2],r[1]-x*r[2],r[2])
                b12,b13,b23 = (z[k]*r[l]-z[l]*r[k] for k,l in ((0,1),(0,2),(1,2)))
                assert (u*i-v*h,u*j-w*h,v*j-w*i) == (b12-x*b13+x*x*b23,b13-2*x*b23,b23)
                assert b12%(A*d) == b13%A == b23%d == 0
                tests += 1
    return tests


def is_prime(n):
    return n%2 == 1 and all(n%r for r in range(3,isqrt(n)+1,2))


def endpoint():
    # A finite subfamily with single prime labels. No assertion of infinitely many prime examples.
    out = []
    for b in (401,601,809,1009,1201):
        assert is_prime(b) and b%4 == 1
        m = next(k for k in range(3*isqrt(b),4*isqrt(b)+1) if k%2 and k*k >= 9*b)
        assert m*m <= 16*b
        for L in range(1,100*b,4):
            # 41/29 < sqrt(2) < 99/70
            if L**70 <= (2**70)*b**99 or L**29 >= (3**29)*b**41 or not is_prime(L):
                continue
            A = b*L
            for h in range(4,b//10+1,4):
                J = A*m*m+h
                if not is_prime(J):
                    continue
                assert J**70 > A**99 and J%4 == 1
                w = J*A
                seen = []
                for t in range(m*A-isqrt(b),m*A+isqrt(b)+1):
                    if t%2 == 0 or 4*(t-m*A)**2 > b:
                        continue
                    delta = t-m*A
                    assert delta%2 == 0
                    u,v,f = 2*delta**2,-2*delta,2
                    assert max(u,abs(v),f) <= b and u*f == v*v
                    assert (u+2*t*v+t*t*f)%A == (v+t*f)%b == 0
                    assert w > (m*A)**2 and (60*h)**2 < b*(2*m)**2
                    seen.append(t)
                out.append(dict(b=b,L=L,J=J,m=m,h=h,odd_positions=seen))
                break
            if out and out[-1]["b"] == b:
                break
    assert len(out) >= 3
    return out


def run():
    return dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                scope="Finite lattice certificates. No infinite growth or matrix existence test.",
                example=example(), identities=identities(), endpoints=endpoint())


if __name__ == "__main__":
    path = Path(__file__).with_suffix(".json")
    data = run()
    raw = (json.dumps(data, indent=2)+"\n").encode()
    if sys.argv[1:] == ["--check"]:
        assert path.read_bytes() == raw
    elif not sys.argv[1:]:
        path.write_bytes(raw)
    else:
        raise SystemExit("Use no arguments or --check")
    print(data["status"],data["identities"],len(data["endpoints"]),
          sum(len(r["odd_positions"]) for r in data["endpoints"]),
          [r["certified_factor_floor"] for r in data["example"]["lattice_certificates"]])
