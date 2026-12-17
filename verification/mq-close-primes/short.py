"""Exact checks for the short vector argument and primitive counterexamples."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt
from pathlib import Path


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def sf(p):
    return p > 1 and all(p % (j*j) for j in range(2, isqrt(p)+1))


def top(w):
    m = isqrt(w)
    return m - 1 + (m % 2)


def alternative(p, q, u, v, K):
    # Compare both coefficients in the basis 1,sqrt(pq) independently.
    w = p*q
    m = top(w)
    gap = p*u*u - q*v*v
    j = 4*u*v
    t = abs(gap)//j + 1
    x = -j*t - 1
    require(gcd(x, j) == 1 and t*j > abs(gap), "primitive")
    a = x + j*(m-2*K)//2
    b = j//2
    const = (a - (p*u*u + q*v*v))**2 - gap**2
    weight = (m-2*K)*j + 2*x
    require(const > 0 and weight > 0, "nontrivial rival")
    require((a*a + w*b*b, 2*a*b) ==
            (const + weight*(p*u*u + q*v*v), 2*u*v*weight), "coordinates")
    return dict(p=p, q=q, u=u, v=v, gap=gap, m=m, K=K,
                x=x, z=j, constant=const, multiplier=weight)


def lines():
    # The u=v=1 line has gap -4. For u>v take the gap u^2-v^2.
    record = []
    for u in range(1, 13):
        for v in range(1, u+1):
            if gcd(u,v) != 1:
                continue
            t = 10004
            count = 0
            while count < 6 and t <= 30000:
                p = v*v*t+1
                q = u*u*t+1+(4 if u == v else 0)
                if gcd(p,q) == 1 and sf(p) and sf(q):
                    record.append((p,q,u,v))
                    count += 1
                t += 4
            require(count == 6, "squarefree sample")
    for u, v in [(1,1), (2,1), (3,2), (4,3), (7,5)]:
        for t in range(12004, 80000, 4):
            p = v*v*t+1
            q = u*u*t+1+(4 if u == v else 0)
            if prime(p) and prime(q):
                record.append((p,q,u,v))
                break
        else:
            raise ArithmeticError("prime pair missing")
    trials = 0
    for p,q,u,v in record:
        require(1 < p < q and p%4 == q%4 == 1 and gcd(p,q) == 1, "input")
        for K in [0,1,7,21,41,103,233]:
            alternative(p,q,u,v,K)
            trials += 1
    return dict(directions=len(set((u,v) for _,_,u,v in record)),
                pairs=len(record), expansions=trials,
                prime_examples=[alternative(*row, 41) for row in record[-5:]])


def elimination():
    # For a normalized short label, C^2=g/16. Choose a=4A, b=8B
    # and solve ma+b=uv*g. The solutions need not be Gram witnesses.
    total = crosses = large = common = 0
    for u,v in [(1,1),(3,1),(5,2),(8,5),(13,8),(19,6),(31,25),(100,99)]:
        for t in [11,26,51,129]:
            p,q = v*v*t+1, u*u*t+3
            w = p*q
            m = top(w)
            rows = []
            n = u*v
            for a,b in product(range(1,13),range(-20,21)):
                if (m*a+b)%n:
                    continue
                g = (m*a+b)//n
                # 16E via E=D A + (pu^2+qv^2-2muv)g/16.
                E16 = (m*m-w)*a+(p*u*u+q*v*v-2*m*n)*g
                left = 2*n*E16
                right = -2*(p*u-v*m)*(q*v-u*m)*a + 2*(p*u*u+q*v*v-2*n*m)*b
                require(left == right, "eliminate the common weight")
                rows.append((a,b,E16))
                total += 1
            for (a,b,e),(c,d,f) in combinations(rows,2):
                det = a*d-b*c
                require(det%n == 0, "two shifts")
                crosses += 1
                if n > 2*12*20:
                    require(det == 0, "archimedean bound")
                    large += 1
                if not det:
                    require(a*f == c*e, "same quotient E/A")
                    common += 1
    require(large > 0 and common < crosses, "both regimes")
    return dict(identities=total, determinants=crosses,
                large_product=large, equal_ratios=common)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="Two-shift equations on integer samples and actual alternative representations on selected squarefree lines.",
                  elimination=elimination(), lines=lines())
    raw = (json.dumps(result, indent=2)+"\n").encode()
    path = src.with_suffix(".json")
    if args.check:
        require(path.read_bytes() == raw, "record mismatch")
    else:
        path.write_bytes(raw)
    print("PASS", result["elimination"], result["lines"]["expansions"])


if __name__ == "__main__":
    main()
