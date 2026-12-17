"""Complementary pairs of the large sieve examples, via Gaussian gcd."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path
import json


def check(ok):
    if not ok:
        raise ArithmeticError("exact check failed")


def basis(a, b, m):
    # Find a Gaussian divisor of m-2i of norm a, via nearest quotients.
    x, y, c, d = a, 0, m, -2
    while c or d:
        n = c*c+d*d
        u = (2*(x*c+y*d)+n)//(2*n)
        v = (2*(y*c-x*d)+n)//(2*n)
        x, y, c, d = c, d, x-u*c+v*d, y-u*d-v*c
        check(2*(c*c+d*d) <= n)
    if y % 2:
        x, y = -y, x
    check(x*x+y*y == a and y % 2 == 0)
    s, t = y//2, x
    r, u = (t+s*m)//a, (t*m-4*s)//a
    check(r*t-u*s == 1 and gcd(s,t) == 1)
    check(4*r*s+u*t == m and 4*s*s+t*t == a and 4*r*r+u*u == b)
    check(a*r*r-2*m*r*s+b*s*s == 1)
    check(a*r*u-m*(r*t+u*s)+b*s*t == 0)
    check(a*u*u-2*m*u*t+b*t*t == 4)
    return r, u, s, t


def compare(record):
    n, m, w = (record[k] for k in ("n","m","w"))
    ps = sorted(record["f0"]+record["f1"])
    check(w == m*m+4 == prod(ps) and m == 4*n*(n+1)+1)
    check(len(set(ps)) == len(ps) == record["omega"])
    log = sha256()
    # For C=z z^t, check the second equation of (5) and the exact
    # intermediate identities for 2^t sign projection paired by divisors.
    directions = [(1,0),(0,1),(1,1),(2,-1),(3,4)]
    hits = [0]*len(directions)
    count = total = linear = 0
    for bits in product((0,1), repeat=len(ps)):
        a = prod(p for p, flag in zip(ps,bits) if flag)
        b = w//a
        if not 1 < a < b:
            continue
        r, u, s, t = basis(a,b,m)
        log.update(f"{a} {b} {r} {u} {s} {t}\n".encode())
        for j,(x,y) in enumerate(directions):
            c, d = r*x+u*y, s*x+t*y
            check(a*c*c+b*d*d-2*m*c*d == x*x+4*y*y)
            hits[j] += (a*d*d <= 4*(x*x+y*y))
        # Choose mixed columns with just the two characters of this pair.
        # The coefficient of theta is 4cd. Their other coefficient is
        # the value of the reduced form at (x,y).
        x, y = directions[count % len(directions)]
        total += x*x+4*y*y
        linear += 4*(r*x+u*y)*(s*x+t*y)
        count += 1
    check(count == (1 << (len(ps)-1))-1)
    return dict(omega=len(ps), pairs=count, checks=count*len(directions),
                direction_vectors=directions, strip_hits_B2=hits,
                coordinate_sum=[total,str(linear)], sha256=log.hexdigest())


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    path = src.with_suffix(".json")
    data = (src.parent/"sieve.json").read_bytes()
    d = json.loads(data)
    check(d["status"] == "PASS")
    check(d["script_sha256"] == sha256((src.parent/"sieve.py").read_bytes()).hexdigest())
    result = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  sieve_sha256=sha256(data).hexdigest(),
                  scope="Gaussian basis and integer identities on all nontrivial "
                        "pairs from two factorizations certified in sieve.json. "
                        "Not a test of admissibility or a check of all witness spaces.",
                  examples=[compare(rec) for rec in d["examples"]])
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if args.check:
        check(path.read_bytes() == raw)
    else:
        path.write_bytes(raw)
    print("PASS", [(e["pairs"],e["checks"],e["strip_hits_B2"])
                   for e in result["examples"]])


if __name__ == "__main__":
    main()
