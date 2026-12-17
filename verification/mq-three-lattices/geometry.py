"""Finite geometry checks for several binary lattices, Python 3.10+."""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path


def check(value, why):
    if not value:
        raise AssertionError(why)


@lru_cache(None)
def small_prime(p):
    return 1 < p <= 10**11 and all(p%d for d in range(2, isqrt(p)+1))


def prove_prime(n, b, factors):
    check(n-1 == prod(p**e for p,e in factors), "predecessor")
    check(all(e > 0 and small_prime(p) for p,e in factors), "small factors")
    check(pow(b, n-1, n) == 1, "full power")
    residues = []
    for p,e in factors:
        y = pow(b, (n-1)//p, n)
        check(gcd(y-1,n) == 1, "multiplicative order")
        residues.append(dict(p=p, exponent=e, residue=y))
    return dict(n=n, base=b, factors=residues)


def labels(ps):
    return [prod(c) for j in range(1,len(ps)+1) for c in combinations(ps, j)]


def delta(ps):
    a = prod(ps)
    mods = labels(ps)
    maximum = checks = 0
    for t,u in combinations(mods,2):
        g = gcd(t,u)
        z = (t//g)*(u//g)
        d = min(t,u,z)
        check(t*u*z == lcm(t,u)**2 and d**3 <= a*a, "product")
        check(d*max(ps) <= a, "largest prime")
        maximum = max(maximum,d)
        checks += 1
    return max(1,maximum),checks


def sample(A,B,C,J,base,fs,K,h,t):
    a = A*B*C
    check(A<B<C and all(small_prime(n) and n%4==1 for n in (A,B,C)), "labels")
    lucas = prove_prime(J,base,fs)
    check(J%4 == t%2 == 1 and gcd(a,J)==1, "parity")
    check(t*t < a*J < (t+2*K)**2, "radical window")
    check(2*a*K <= t <= 2*a*(K+1), "initial position")
    check(h > 1 and h & (h-1) == 0, "dyadic height")
    m = (A+h//2)//h
    r = h*m-A
    check(abs(2*r)<=h, "nearest integer")
    blocks = [(A*B,r,h),(A*C,m,1)]
    bounds = []
    for T,u,v in blocks:
        check(gcd(u,v)==1 and (2*u+t*v)%T == 0, "lattice membership")
        # The squared length is convex. Endpoint bounds cover all real shifts.
        d = max((u+k*v)**2+v*v for k in (-K,K))
        check(16*d<9*T, "norm below 3/4")
        bounds.append(dict(modulus=T, vector=[u,v], squared_numerator=d,
                           squared_denominator=T))
    check(r-h*m == -A == -gcd(A*B,A*C), "determinant")
    d, checks = delta((A,B,C))
    check(d==A*B, "balanced delta")
    return dict(primes=[A,B,C], J_certificate=lucas, a=a, twice_center=t,
                radius=K, root_floor=isqrt(a*J), shifts=2*K+1,
                vectors=bounds, determinant=-A, delta=d, pairs=checks)


def samples():
    return [
        sample(1033,1049,1061,303258630854657,3,
               [(2,11),(37,1),(83,1),(1229,1),(39233,1)],
               256,2,590475906703),
        sample(1048589,1048601,1048609,19808514044545711624993898497,7,
               [(2,27),(3,2),(16493,1),(75767,1),(13122595883,1)],
               65536,4,151126464284580837659241),
        sample(60466181,60466193,60466261,2494702412923273864226075019449466881,3,
               [(2,36),(5,1),(277,1),(3547,1),(36307,1),(68171,1),(2985643237,1)],
               1679616,4,742640301163311343352018687683),
        sample(1073741833,1073741857,1073741909,17689240675608637064498923152769636821368833,5,
               [(2,48),(3,2),(17,2),(139,1),(491,1),(13147,1),(16319,1),
                (98207,1),(16802353,1)],
               59768832,8,147980478060345632761788190232474477),
    ]


def small_tests():
    primes = [3,5,7,11,13,17,19,23,29,31]
    sets = pairs = 0
    for r in range(2,7):
        for ps in combinations(primes,r):
            _,number = delta(ps)
            sets += 1
            pairs += number
    translations = 0
    for p,q in combinations(labels(primes[:4]),2):
        for t in range(-15,16,2):
            for y,z in [(1,1),(2,3),(-4,7),(3,-6),(9,13)]:
                x = (-t*y*pow(2,-1,p))%p
                w = (-t*z*pow(2,-1,q))%q
                det = x*z-y*w
                check(det%gcd(p,q)==0, "two different moduli")
                for k in [-17,-1,0,3,32]:
                    check((x-k*y)*z-y*(w-k*z) == det, "shear determinant")
                    check((2*(x-k*y)+(t+2*k)*y)%p == 0, "first modulus")
                    check((2*(w-k*z)+(t+2*k)*z)%q == 0, "second modulus")
                    translations += 1
    return dict(label_sets=sets, modulus_pairs=pairs, translation_tests=translations)


def main():
    p = ArgumentParser()
    p.add_argument("--check",action="store_true")
    script = Path(__file__)
    result = dict(status="PASS",script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Finite geometric tests and prime certificates, no representation search.",
                  examples=samples(), comparisons=small_tests())
    data = (json.dumps(result,ensure_ascii=False,indent=2)+"\n").encode()
    out = script.with_suffix(".json")
    if p.parse_args().check:
        check(out.read_bytes()==data, "byte comparison")
    else:
        out.write_bytes(data)
    print("PASS",result["comparisons"],[row["shifts"] for row in result["examples"]])


if __name__ == "__main__":
    main()
