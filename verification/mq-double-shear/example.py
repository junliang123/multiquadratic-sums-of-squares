"""Exact certificates for the eight-prime example. Standard library, Python 3.10+."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(x, message):
    if not x:
        raise AssertionError(message)


def primes():
    cofactors = (121, 151, 172, 175, 228, 262, 37177)
    bases = (3, 3, 3, 3, 7, 3, 3)
    proofs = []
    for k, b in zip(cofactors, bases):
        p = k*2**96+1
        check(0 < k < 2**96, "size")
        r = pow(b, (p-1)//2, p)
        check(r == p-1, "even order")
        proofs.append(dict(k=k, p=p, base=b, half_power=r))
    ps = [row["p"] for row in proofs]
    check(sorted(set(ps)) == ps and len(ps) == 7, "seven distinct primes")
    m = 2**40
    a = prod(ps)
    j = m*m*a+1
    check(pow(3, j-1, j) == 1 and j > a and j % 4 == 1, "main power")
    powers = []
    for q in [2, *ps]:
        r = pow(3, (j-1)//q, j)
        check(gcd(j, r-1) == 1, "Lucas criterion")
        powers.append({"q": q, "power": r})
    check(j-1 == (2**80)*prod(ps), "complete factorization")
    w = a*j
    check(w % 4 == 1 and isqrt(w) == m*a, "center")
    check(m*m < ps[0] and ps[-1] < 308*ps[0], "comparison")
    return ps, m, a, j, w, dict(smaller=proofs, J=j, base=3, powers=powers)


def rotated(ps, n2):
    # Under L and then U_t the first column becomes (2+t,1)/sqrt(T).
    # Before rotation two columns in sqrt(T) Lambda_T are (-1,2), (-(T+1)/2,1).
    checks = 0
    for length in range(1, len(ps)+1):
        for subset in combinations(ps, length):
            d = prod(subset)
            x,y = -1,2
            z,h = -(d+1)//2,1
            check(x*h-z*y == d, "oriented basis")
            check((2*x+n2*y)%d == 0 and (2*z+n2*h)%d == 0, "congruence")
            check(gcd(n2, d) == 1, "horizontal")
            for t in [0, 111, 2**19]:
                check((y-t*x)*(-z)-(h-t*z)*(-x) == d, "rotated area")
                check((y-t*x, -x) == (t+2, 1), "short ray")
            checks += 1
    check(checks == 127, "all moduli")
    return checks


def witnesses(ps, m, a, j, w):
    u = 11*2**48
    p = ps[0]
    # s = -ma - sqrt(w); q = -ma/sqrt(p) - sqrt(w/p).
    check(p == 1+u*u and a % p == 0 and w % p == 0, "two squares")
    q2 = ((m*a)**2//p+w//p, 2*m*a//p)
    s2 = ((m*a)**2+w, 2*m*a)
    check(tuple((1+u*u)*z for z in q2)==s2, "two nonzero summands")
    check((m*a)**2 < w and a*j == w, "nonzero and support")
    check(m % 2 == u % 2 == 0 and (w//p)%4 == 1, "integral halves")
    # Twice the pair sum at t=1 in the basis 1,sqrt(w).
    alt = (1+(1+u*u)*q2[0], (1+u*u)*q2[1])
    direct = (((m*a+1)**2+(1-m*a)**2+2*w)//2, 2*m*a)
    check(alt == direct and q2[1] != 0, "three nonzero summands")
    field_norm = (m*a)**2+((1+a)//2)**2
    check(alt[0]**2-w*alt[1]**2 == 4*field_norm and field_norm % 3 == 2,
          "nonsquare norm of the two-term sum")
    return dict(p=p, u=u, q_squared=q2, s_squared=s2, twice_pair_at_one=alt,
                field_norm=field_norm, residue_mod_three=field_norm % 3)


def lengths(ps, m, a, w):
    n2 = m*a+1
    N1 = 6
    N = N1*128**2
    lo, hi = 111, 2**19
    check((n2-1)**2 < w < n2**2 and hi+3 < n2-1, "negative branch")
    check((hi+1)**2 < 2*(n2-1) and 4*hi**2 == m, "strict error estimate")
    check(N*(hi+3)**2 < ps[0], "integral projected height")
    check(2*(2*lo+1)**2 > N, "final exclusion")
    # Order the rows by mask weight 1,2,4.
    x = (0,1,1)
    z = (1,-2,-1)
    check(sum(y*y for y in z) == N1 and sum(y*y for y in x) <= N1, "input")
    check(x[0]*z[1]-x[1]*z[0] == -1 and x[2] == x[0]+x[1]
          and z[2] == z[0]+z[1], "unimodular input")
    check(sum((2*r+3*s)**2 for r,s in zip(z,x)) == 6, "paired norm")
    def sums(v):
        b,c,d = v
        return (0,b,c,b+c,d,b+d,c+d,b+c+d)
    norm = sums([u*u for u in x])
    check(all(r<=s for r,s in zip(norm,norm[1:])), "constant coefficient")
    endpoints = []
    for t in range(lo, hi+1):
        # d = z+t*x. Compute the Gram entries of all eight subsets.
        mix = sums([0,t-2,t-1])
        sq = sums([1,(t-2)**2,(t-1)**2])
        check(sq[7] <= 2*(t-1)**2, "sharpened D bound")
        check(all(r<=s for r,s in zip(mix,mix[1:])), "cross coefficient")
        check(all(r<s for r,s in zip(sq,sq[1:])), "quadratic coefficient")
        if t in (lo,hi):
            vals = []
            for mask in range(8):
                pair = [4*norm[mask]+4*n2*mix[mask]+(n2*n2+w)*sq[mask],
                        4*mix[mask]+2*n2*sq[mask]]
                direct = [0,0]
                for k in range(3):
                    if mask & (1<<k):
                        d = z[k]+t*x[k]
                        r = 2*x[k]+n2*d
                        direct[0] += r*r+w*d*d
                        direct[1] += 2*r*d
                check(direct == pair, "direct radical coordinates")
                vals.append(pair)
            endpoints.append(dict(t=t, gram=[norm,mix,sq],
                                  last_mask_4S=vals[-1]))
    return dict(n2=n2, first=lo, last=hi, N=N, shears=hi-lo+1,
                subset_grams=8*(hi-lo+1), endpoint_coordinate_pairs=16,
                strict_error_numerator=4*hi*hi, error_denominator=m,
                projection_numerator=N*(hi+3)**2, projection_denominator=ps[0],
                min_pairing_lower_bound=2*(2*lo+1)**2, endpoints=endpoints)


def portable(value):
    """Encode integers beyond the exact JSON/JavaScript range as decimal strings."""
    if isinstance(value, dict):
        return {key: portable(entry) for key, entry in value.items()}
    if isinstance(value, (tuple, list)):
        return [portable(entry) for entry in value]
    if isinstance(value, int) and abs(value) >= 2**53:
        return str(value)
    return value


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = Path(__file__)
    ps,m,a,j,w,pr = primes()
    result = dict(status="PASS", script_sha256=sha256(path.read_bytes()).hexdigest(),
                  scope="Prime proofs, two competing expansions, finite norm inequalities and subset Gram coordinates. No search over competitors.",
                  certificates=pr, m=m, a=a, w=w, moduli=rotated(ps,m*a+1),
                  alternative=witnesses(ps,m,a,j,w), window=lengths(ps,m,a,w))
    out = path.with_suffix(".json")
    raw = (json.dumps(portable(result), indent=2)+"\n").encode("utf8")
    if args.check:
        check(out.read_bytes() == raw, "byte comparison")
    else:
        out.write_bytes(raw)
    print("PASS", result["window"]["shears"], result["window"]["subset_grams"])


if __name__ == "__main__":
    main()
