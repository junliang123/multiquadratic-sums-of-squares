"""Exact finite checks for the square boundary, Python 3.10+.

The toy tower uses small odd primes and checks support and algebra. The
separate inequalities use rational logarithms, including at endpoint growth.
Neither part asserts the infinite theorem from a finite computation.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def jump_checks():
    """Every variable in this function except counters is a base-2 log."""
    count = first = ties = 0
    worst = None
    for cost, slack, profile in product((0, 1, F(7, 3), 4, 17, 257, 10000),
                                         (0, 1, 57), range(4)):
        # kappa = 2^(-cost), eta = sqrt(kappa)/16.
        q = max(F(10), F(cost))+slack
        eta = -F(cost, 2)-4
        Q, mass = q, F(0)
        for depth in range(1, 20):
            excess = (0, depth, 0 if depth % 2 else 3*Q, 9*Q)[profile]
            P = 2*Q-cost+excess
            upper = 2+eta+q+mass
            if depth == 1:
                lower = P/2
                first += 1
                first_P = P
            else:
                lower = P/3
                check(mass == 2*(Q-q)/3-first_P/6, "telescoping product")
                check(upper <= (2*Q-cost)/3-2, "fixed-cost later jump")
            check(upper <= lower-2, "factor four for every depth")
            worst = upper-lower if worst is None else max(worst, upper-lower)
            ties += int(upper == lower-2)
            mass += P/2 if depth == 1 else 2*P/3
            Q += P
            count += 1
    check(worst == -2 and ties, "quarter endpoint reached")
    return {"cases": count, "first_jumps": first, "max_depth": 19,
            "largest_ratio": "1/4", "quarter_endpoint_cases": ties}


def logsum(x, y):
    """Upper bound on log2(2^x + 2^y), exact over rational exponents."""
    return 1+max(x, y)


def growth_checks():
    count = aux = leaves = 0
    for cost, slack, spacing, excess in product((0, 1, F(5, 2), 8, 19, 1000),
                                                (0, 80), (100, 101, 200, 10000),
                                                (0, 10, 1000000)):
        q = max(F(10), F(cost))+slack
        Q = spacing*q
        P = 2*Q-cost+excess
        eta, xi = -F(cost, 2)-4, (q-Q)/3
        check(xi <= -33*q and eta >= -q/2-4, "uniform parameters")
        # A and C are independently at their maximum or at one. For h
        # check both endpoints, since the height bound has both h and 1/h.
        for a, C, h in product((0, Q+xi), (0, Q+xi), (0, P/2)):
            a, C, h = map(F, (a, C, h))
            err = 2+9*q+logsum((a+C-P)/2, 6*q+a+h-P)
            check(err <= 3+15*q+F(cost, 2)+xi <= 3-F(35, 2)*q < 0, "main error")
            norm = 1+3*q+logsum(a+h+12*q, P+C-h)-(P+Q)
            check(norm <= 2+15*q+xi <= 2-18*q < eta, "main weighted height")
            count += 1
        # Last rounds: M <= Q^(1/10), a <= q, C <= Q*xi (in linear units).
        M = Q/10
        err = 2+3*q+M+logsum((q+Q-P)/2, M+q-P)
        norm = 1+3*q+logsum(q+2*M, P+Q+xi)-P-Q
        check(err <= 3-36*q < 0 and norm <= 2-30*q < eta, "auxiliary bounds")
        check(2+eta+q < 2*q-cost, "auxiliary descent")
        check(2+eta+Q+P < 2*(Q+P)-cost, "higher layers")
        check(1+q+F(2, 25)*Q <= M, "shift length and additive one")
        aux += 1
    # Initial leaf estimate at equality and with extra prefix room.
    for cost, q0, H, slack in product((0, 1, 70), (4, 100), (0, 1, 600), (0, 13)):
        eta = -F(cost, 2)-4
        q = q0+3*(H-eta)+slack
        check(q >= cost and H+(q0+2*q)/3 <= eta+q, "prefix initialization")
        leaves += 1
    return {"main_bounds": count, "auxiliary_bounds": aux, "prefix_bounds": leaves,
            "minimum_spacing_exponent": 100, "largest_kappa_cost_bits": 1000}


def integer_endpoints():
    """Check the original (unlogged) rational inequalities as well.

    These are numerical comparison scales, not putative squarefree primes.
    """
    cases = 0
    for d, power in product((1, 2, 7, 31, 10000), (100, 130)):
        kappa, eta = F(1, d*d), F(1, 16*d)
        q = (10*d)**3
        Q = q**power
        h = Q//d
        P = h*h
        check(P == kappa*Q*Q, "exact quadratic endpoint")
        xi = F(1, (10*d)**(power-1))
        A = Q*xi
        check(A.denominator == 1 and A**3 == q*Q*Q, "simultaneous child endpoint")
        check(4*q**9*(A/h+q**6*A*h/P) < 1, "error without logs")
        for j in (1, h):
            check(2*q**3*(A*j*q**12+P*A/j) < eta*P*Q, "norm without logs")
        check(4*eta*q == F(q, 4*d), "exact first jump")
        # Cube the later-jump estimate at P1 = kappa*q^2.
        p1 = kappa*q*q
        check((4*eta*q)**3*F(1, q*q)*F(d, q) == kappa/64,
              "exact cube of subsequent ratio coefficient")
        check(p1 == (q//d)**2, "square root of first block")
        cases += 1
    return cases


def toy_tree():
    """Actual prime sets in a short skipped tower, independent of size bounds.

    Each main level and each immediately following layer is special. The
    listed A, B are the extra and common projections after thinning.
    Compare integer products so that no prime logarithms are rounded.
    """
    primes = [p for p in range(101, 1401, 4)
              if all(p % i for i in range(2, isqrt(p)+1))]
    levels = (3, 6, 9, 12)
    prefix = {2, 5, 13, 17, 29, 37, 41}
    masks = [{5, 17} for _ in levels]
    blocks = {}
    a1, a2, W1, W2 = set(), set(), set(), set()
    for v in range(1, levels[-1]+1):
        block = primes[(v-1)*6:v*6]
        check(len(block) == 6 and max(block)**3 < prod(block), "unmarked block")
        blocks[v] = set(block)
        B = set(block[:3])
        A = set(block[1:3]+block[3:4]) if v % 3 == 2 else B
        check(max(prod(B)**2, prod(A)**2) <= prod(block), "light projections")
        W1 |= B
        if v % 3 == 2:
            # Weight outside B at most 1/3. Split B into one and two primes.
            first = (A & B) ^ {block[0]}
        else:
            first = {block[0]}
        a1 |= first
        for j, i in enumerate(levels):
            if i == v:
                masks[j] |= blocks[v]
            if i > v:
                masks[j] |= A if v == i-1 else B
    # Include a case where both divisors are used by adjusting one ordinary
    # block. Check that the two outside atoms weigh more than one third.
    v = 2
    block = sorted(blocks[v])
    B = set(block[:3])
    A = set(block[3:5])
    check(prod(A)**2 <= prod(block) < prod(A)**3, "outside mass for second divisor")
    masks[0] -= blocks[v]
    masks[0] |= A
    a1 -= blocks[v]
    a1.add(block[0])
    a2.add(block[3])
    W2.add(block[3])
    check(a1 <= W1 and a2 <= W2 and not a2 & W1, "auxiliary supports")
    check(all(prod(word) % 4 == 1 for word in masks), "odd neutral words")

    def through(index):
        return prefix.union(*(block for i, block in blocks.items() if i <= index))

    def mask(label):
        result = a1 | a2
        for j, w in enumerate(masks):
            if label >> j & 1:
                result ^= w
        return result

    leaves, pairs, tested = 1 << len(levels), 0, 0
    for leaf in range(leaves):
        check(mask(leaf) & prefix == ({5, 17} if leaf.bit_count() % 2 else set()),
              "common projection and integral even leaves")
    for j, i in enumerate(levels):
        l = levels[j-1] if j else 0
        old, low, fresh = through(i-1), through(l), blocks[i]
        P, Q, q = prod(fresh), prod(old), prod(low)
        W = masks[j] & old
        for label in range(0, leaves, 1 << (j+1)):
            left, right = mask(label), mask(label | (1 << j))
            a, C, h = prod(left & old), prod(right & old), prod(left & fresh)
            f, w = gcd(a, prod(W)), prod(masks[j])
            check(C*f*f == a*prod(W) and w*a == P*C*f*f, "slope identity")
            check(h*h <= P and max(a, C)**3 <= q*Q*Q, "both child bounds")
            for u in range(l+1, i):
                for child in (left, right):
                    missing = prod(blocks[u]-child)
                    check(missing**(2 if u == l+1 else 3) >= prod(blocks[u]),
                          "both child complements")
                    tested += 1
            pairs += 1
    return {"levels": levels, "leaves": leaves, "pairs": pairs,
            "child_block_checks": tested, "nontrivial_divisors": 2}


def mixed_identities():
    """Independent quadratic-ring calculations for the cross terms."""
    cases = 0
    w = 5*13*17
    for h, H in combinations((1, 5, 13, 17, 65), 2):
        s, S = F(31, 2), F(129, 2)
        ratio = F(h, H)
        for u, v, U, V in product((-2, 0, 3), repeat=4):
            x, y = u+s*v, F(v, 2*h)
            X, Y = U+S*V, F(V, 2*H)
            const = x*X+w*y*Y
            radical = 2*h*(x*Y+y*X)
            a, b, c, d = u*U, v*U, u*V, v*V
            check(radical == b+ratio*c+(S+ratio*s)*d, "mixed radical identity")
            check(const-s*radical == a+(S-ratio*s)*c+(F(w, 4*h*H)-s*s*ratio)*d,
                  "mixed constant identity")
            check((2*h*y, x-2*h*y*s) == (v, u), "single row inverse")
            cases += 1
    return cases


def boundary_examples():
    # Failure of a bound is not a counterexample to uniqueness.
    q = 4096
    kappa = F(1, 16)
    P = kappa*q*q
    check(P == (q//4)**2 and 4*F(q, 16) == q//4, "unscaled first jump has equality")
    check(4*F(q, 64) == F(q, 16), "scaled first jump has slack")
    check(q**2 < (4*F(q, 16))**3, "ordinary third alone misses first jump")
    check(4*q**9 >= 1, "full-Q error estimate does not force vanishing")
    return {"kappa": "1/16", "q": q, "first_omitted_lower": q//4,
            "unscaled_upper": q//4, "scaled_upper": q//16,
            "scope": "Sharpness of the estimates only, not failure of uniqueness."}


def main():
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope": ("Finite arithmetic checks only. The toy prime tower tests support "
                      "and does not satisfy the growth assumption. Comparison scales "
                      "are not asserted to be squarefree or realizable by a prime tower."),
            "jump": jump_checks(), "bounds": growth_checks(),
            "rational_endpoints": integer_endpoints(), "toy": toy_tree(),
            "quadratic_checks": mixed_identities(), "limits": boundary_examples()}


if __name__ == "__main__":
    data = main()
    Path(__file__).with_suffix(".json").write_bytes((json.dumps(data, indent=2)+"\n").encode())
    print(json.dumps(data, indent=2))
