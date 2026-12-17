"""Exact checks of the seven positions. Run with Python 3.10 or later."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import gcd, prod
from pathlib import Path


def check(x, reason):
    if not x:
        raise AssertionError(reason)


# Bit values 1, 2, 4 stand for A, B, C.
def partitions(indices, assigned=None):
    if assigned is None:
        assigned = {}
    if not indices:
        yield assigned
        return
    for name in range(max(assigned.values(), default=-1) + 2):
        yield from partitions(indices[1:], {**assigned, indices[0]: name})


def graph():
    count = Counter()
    survivors = []
    for modes in product("isa", repeat=5):
        mark = dict(enumerate(("i", "i", *modes), 1))
        short = [p for p in mark if mark[p] == "s"]
        active = [p for p in mark if mark[p] == "a"]
        other = [p for p in mark if mark[p] == "i"]
        for direction in partitions(short+active):
            count["total"] += 1
            rays = {direction[p] for p in short}
            if len(rays) < 2 or not active:
                count["too_few"] += 1
                continue
            if any(u^v in (1, 2) and direction[u] != direction[v]
                   for u, v in combinations(direction, 2)):
                count["adjacency"] += 1
                continue
            if len(rays) == 2 and all(direction[p] in rays for p in active):
                count["leading_coefficient"] += 1
                continue
            check(len(rays) == 2 and len(active) == 1, "unique active")
            if active[0] == 3:
                count["small_product"] += 1
            elif all(any(p^q in (1, 2) for q in short) for p in other):
                count["covered_inactive"] += 1
            else:
                survivors.append([short, active, direction])
    check(not survivors, "remaining configuration")
    check(count["small_product"] and count["covered_inactive"], "both cases")
    check(sum(count.values()) == 2*count["total"], "partition counts")
    return {"counts": dict(count), "survivors": survivors}


def labels():
    count = Counter()
    for abc in combinations_with_replacement(range(3, 30, 2), 3):
        a, b, c = abc
        mods = {mask: prod(t for i, t in enumerate(abc) if mask & (1<<i))
                for mask in range(1, 8)}
        count["triples"] += 1
        if len(set(mods.values())) < 7:
            count["repetitions"] += 1
        check(b*b <= prod(abc)//a, "median")
        for u, v in combinations(mods, 2):
            if u^v not in (1, 2):
                continue
            x, y = mods[u], mods[v]
            check(x*y//gcd(x, y)**2 == abc[(u^v)-1], "edge quotient")
            for s, h, j in product((-13,-1,3,11), (-3,1,4), (1,2,5)):
                r = (-s*h*pow(2,-1,x)) % x
                t = (-s*j*pow(2,-1,y)) % y
                check((r*j-t*h)%gcd(x,y) == 0, "determinant divisibility")
                count["determinants"] += 1
        if any(gcd(x,y) != 1 for x,y in combinations(abc,2)):
            continue
        count["coprime"] += 1
        delta = max(min(x,y,x*y//gcd(x,y)**2)
                    for x,y in combinations(mods.values(),2))
        check(delta == a*b and delta//b == a, "factor improvement")
    return dict(count)


def matrix():
    count = Counter()
    for r,s in combinations([-10,-4,-2,-1,1,2,4,10], 2):
        for k in (-4,-2,2,3,5):
            # Conjugate diag(k,1/k) by the two ray columns.
            a = (r*k-s*F(1,k))/(r-s)
            b = r*s*(F(1,k)-k)/(r-s)
            c = (k-F(1,k))/(r-s)
            d = (r*F(1,k)-s*k)/(r-s)
            check(a*d-b*c == 1 and b == -r*s*c, "orientation and roots")
            m,n = a-r*c, a-s*c
            check(m*n == 1 and b-r*d == -r*m and b-s*d == -s*n, "rows")
            for v,w in [(r,1),(s,1),(0,1),(1,2),(-3,7)]:
                for weight in (1,3):
                    # Recover the required X11 shift by direct matrix subtraction.
                    shifts = set()
                    for t in (-5,0,1,4):
                        g11,g12,f = 7+4*t+3*t*t,2+3*t,3
                        def pair(x,y,z,l):
                            return x*z*g11+(x*l+y*z)*g12+y*l*f
                        f11 = g11-pair(a,b,a,b)-weight*v*v
                        f12 = g12-pair(a,b,c,d)-weight*v*w
                        f22 = f-pair(c,d,c,d)-weight*w*w
                        shifts.add(-f11+(r+s)*f12-r*s*f22)
                        count["residual"] += 1
                    check(shifts == {weight*(v-r*w)*(v-s*w)}, "constant residual")
            for x,y in product(range(-8,9), range(1,9)):
                if min(abs(r),abs(s))*y <= 2*abs(x):
                    continue
                coeff = (x-r*y)*(x-s*y)
                check(coeff*r*s > 0 and 4*abs(coeff) >= abs(r*s)*y*y, "sign")
                count["sign"] += 1
    return dict(count)


def boundary():
    f = Path(__file__).resolve().parents[1]/"mq-three-lattices"/"geometry.json"
    cases = []
    for row in json.loads(f.read_bytes())["examples"]:
        a,b,c = row["primes"]
        total, j = row["a"], row["J_certificate"]["n"]
        check(a*b*c == total and a<b<c and row["delta"] == a*b, "data")
        check(total*b < j < total*a*b, "thresholds at coefficient one")
        cases.append(dict(primes=[a,b,c], new_floor=j//(total*b),
                          old_reciprocal_floor=total*a*b//j, gain=a))
    return {"source_sha256": sha256(f.read_bytes()).hexdigest(), "cases": cases}


def main():
    p = ArgumentParser()
    p.add_argument("--check", action="store_true")
    script = Path(__file__)
    obj = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
               scope="Finite combinatorics, congruences and algebra. No claim about actual representations.",
               graph=graph(), labels=labels(), matrix=matrix(), comparison=boundary())
    raw=(json.dumps(obj,indent=2)+"\n").encode()
    out=script.with_suffix(".json")
    if p.parse_args().check:
        check(out.read_bytes() == raw, "byte comparison")
    else:
        out.write_bytes(raw)
    print("PASS", obj["graph"], obj["labels"], obj["matrix"])


if __name__ == "__main__":
    main()
