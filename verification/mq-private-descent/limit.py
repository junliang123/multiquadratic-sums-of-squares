"""Exact nonmonotone paired descent examples, no asymptotic inference."""
from fractions import Fraction
from hashlib import sha256
from math import prod, gcd, isqrt
from pathlib import Path
import json


def primes(n):
    a = bytearray([1])*(n+1)
    for p in range(2, isqrt(n)+1):
        if a[p]:
            a[p*p::p] = bytes(1+(n-p*p)//p)
    return (p for p in range(101, n+1, 4) if a[p] and p != 1009)


def simulate():
    stream = primes(1500000)

    def grow(n):
        a = 1
        while a <= n:
            a *= next(stream)
        return a

    # r=1, s=2, i=5, t=6, u=8.  Equal old projections through r or i.
    q = 1009
    assert all(q % d for d in range(2, isqrt(q)+1))
    H, J = [1]*9, [1]*9
    J[1] = q
    J[2] = grow(q**4)
    H[2] = grow(J[2])
    J[3] = grow(q*H[2])
    J[4] = grow(q**1001*H[2])
    qs = q*J[2]*H[2]
    J[5] = grow(q**1002*H[2])
    H[5] = grow(J[5])
    pool = H[2]*H[5]
    J[6] = grow(pool*q**30*qs)
    J[7] = grow(2*J[6])
    P = [h*j for h, j in zip(H, J)]
    last = prod(P[1:6])
    cap = last*P[6]
    J[8] = grow(max(2*J[7], pool*10000*last**8*cap**3))
    P[8] = J[8]
    words = [1, q, P[2], P[3]*H[2], P[4], P[5], P[6]*H[5],
             P[7], P[8]*H[5]]
    Q = [prod(P[:i+1]) for i in range(9)]
    C = [prod(H[:i+1]) for i in range(9)]
    phi = [Fraction(p, c) for p, c in zip(P, C)]
    tail = [min(phi[i:]) for i in range(9)]
    for i in range(1, 9):
        assert words[i] % 4 == 1
        assert words[i]//gcd(words[i], Q[i-1]) == P[i]
        assert gcd(P[i], prod(words[i+1:])) == H[i]
        assert phi[i] == Fraction(J[i], C[i-1])
    assert Q[2] == qs and Q[5] == last and Q[6] == cap
    assert phi[2] > phi[3] and phi[5] > phi[6] and tail[2] > q
    assert phi[2]/H[2] <= 1 and phi[5]/H[5] <= 1
    assert 4*9 < tail[1] == phi[1]
    for k in [2, 3, 4]:
        assert q*J[2] < P[k] and q*H[2] < P[k]
    # A gap mask containing the whole partner block would fail at s.
    assert 4*9*gcd(words[2]*words[5], P[2]) >= P[2]
    p = P[5]
    a, c = J[2], H[2]
    assert Q[4] >= q**1000
    assert 4*q**9*(isqrt(p*a*c)+1+q**6*a) < p
    assert 2*q**3*(q**12+p*Q[4]) <= last**3
    assert 4*q**15*(q*qs+q*isqrt(qs)+q) < tail[5]
    bound = 4*q**15*(a+isqrt(p*a*c)+1)
    assert bound < pool*tail[5] <= p
    # Auxiliary word: all shared letters through 5 cancel in w6 XOR w8.
    W = words[6]//H[5]*words[2]*words[5]
    assert W <= cap*C[7] and W % a == 0
    assert P[8] > 10000*last**8*cap**3*C[8]
    target = P[8]*W
    z = a+2*cap*((isqrt(target)-a+cap)//(2*cap))
    assert (z-cap)**2 <= target <= (z+cap)**2
    assert gcd(z, cap) == gcd(z, W) == a
    err = abs(z*z-target)
    assert last**4*err < a*P[8] and last**3*err < P[8]
    for k in [6, 7]:
        assert bound < P[k]
    return dict(indices=dict(start=1, partner=2, main=5, auxiliary_pair=[6, 8]),
                prefix_bits=[p.bit_length() for p in Q[1:]],
                nonsuffix=[i for i in range(1, 9) if phi[i] > tail[i]],
                selected_psi_at_most_one=True, strict_gap_tests=8,
                auxiliary_shift_error_bits=err.bit_length())


def model():
    # In log2 units. Phi_s=2^x, H_s=2^(x+u), Phi_i=2^y,
    # H_i=2^(y+v). Later points can fall by arbitrarily many bits.
    rows = drops = 0
    for q in [10, 101, 1033]:
        for extra in [0, 3, 100, 10**6]:
            x = 2*q+extra
            for u in [0, 10000]:
                qs = q+2*x+u
                y = 1000*qs
                for v in [0, 5, 1000]:
                    for gap in [0, 1, 10**7]:
                        # psi_s,psi_i <=1. Lower old and upper future bounds.
                        y0 = 20*q+qs+gap
                        assert q+x < x+u+q+1
                        # Tail at s has log q+1; log Phi_i = y+y0.
                        assert 3+15*q+q+qs < y0
                        assert 2*(3+15*q)+2*q+qs < y+y0
                        # PCprev/Ci^2=Psi_i exactly, for arbitrary Cprev.
                        prev = x+u+gap
                        assert (prev+2*(y+y0)+v)+prev-2*(prev+y+y0+v) == -v
                        rows += 1
                        drops += int(x > q+1 and y > 0)
    return dict(cases=rows, both_drops=drops)


if __name__ == '__main__':
    path = Path(__file__)
    out = dict(status='PASS', script_sha256=sha256(path.read_bytes()).hexdigest(),
               scope='Finite prime products, rational inequalities and exponent models only.',
               sample=simulate(), exponent_cases=model())
    data = json.dumps(out, indent=2)+'\n'
    path.with_suffix('.json').write_bytes(data.encode('utf8'))
    print(data, end='')
