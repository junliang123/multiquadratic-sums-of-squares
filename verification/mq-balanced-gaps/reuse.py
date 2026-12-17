"""Exact finite checks for mq-reuse-examples.md. Python 3.10+ standard library.

Use --check to compare the saved JSON, including both source digests.
The other script supplies only its six lists of prime certificates.
"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from runpy import run_path


# Three further blocks with target log2(P_i) = 16*i**3. The first three
# unconstrained blocks contain small primes. Each pair is (h,c) for c*2**h+1.
ZERO_PRIMES = {
    4: [(320, 65617), (322, 66403), (255, 118445)],
    5: [(509, 65645), (511, 66311), (832, 111421)],
    6: [(740, 65935), (742, 68119), (1804, 89131)],
}


def check(cond, label):
    if not cond:
        raise ArithmeticError(label)


def certified(pair):
    h, c = pair
    p = (c << h)+1
    check(c % 2 and 1 << (2*h) > p, "large power of two in candidate minus one")
    # For each prime divisor the order of 3 is divisible by 2**h > sqrt(p).
    check(pow(3, (p-1)//2, p) == p-1, "prime order certificate")
    return p


def small_primes():
    return [p for p in range(3, 1000, 2) if all(p % j for j in range(2, isqrt(p)+1))]


def xor(x, y):
    return x*y//gcd(x, y)**2


def floor_log_ratio(x, y):
    d = x.bit_length()-y.bit_length()
    return d-int((x << max(-d, 0)) < (y << max(d, 0)))


def coefficients(a):
    r = a/(3*a+2) if a < F(8, 5) else F(1, 4)
    phi = a-2*r*(1+a)
    gap = a-r*(3-2/(1+a)**2)
    if a < F(8, 5):
        check(phi == a*a/(3*a+2), "first Phi coefficient")
        check(gap == a*(3*a**3+5*a*a+a+1)/((3*a+2)*(1+a)**2), "first R gap")
    else:
        check(phi == (a-1)/2 and gap == a-F(3, 4)+1/(2*(1+a)**2), "second branch")
    check(phi > 0 and gap > 0, "strict coefficient margins")
    return r


def log_box(x):
    b = (x**256).bit_length()-1
    return F(b, 256), F(b+1, 256)


def critical_blocks(a, certificates):
    q, p = 1, small_primes()
    primes = [certified(pair) for pair in certificates]
    blocks = [(13, 17, primes[0], *p[:4])]
    r = coefficients(a)
    for j in range(3):
        q *= prod(blocks[j])
        A, B, E = primes[1+3*j:4+3*j]
        tags = p[6+4*j:10+4*j]
        lo, hi = log_box(q)
        for x, e, offset in [(A, a*r, 0), (B, a*r, 2), (E*prod(tags), a*(1-2*r), 0)]:
            left, right = log_box(x)
            check(e*hi+offset < left and right <= e*lo+offset+2, "critical prime intervals")
        blocks.append((A, B, E, *tags))
    return blocks


def zero_blocks():
    pool = iter(small_primes())
    blocks = []
    for i in range(1, 7):
        tags = tuple(next(pool) for _ in range(2*i+3))
        if i < 4:
            A, B, E = (next(pool) for _ in range(3))
        else:
            A, B, E = (certified(pair) for pair in ZERO_PRIMES[i])
            a, r = 1 << (21*i*i), 1 << (16*i**3-42*i*i)
            check(a < A <= 4*a < B <= 16*a, "zero exponent A and B")
            check(r < E*prod(tags) <= 4*r, "zero exponent private prime")
            target = 1 << (16*i**3)
            check(target < A*B*E*prod(tags) <= 256*target, "zero exponent block size")
        blocks.append((A, B, E, *tags))
    return blocks


def queue(k, zero):
    """One-based source block and zero-based slot for the later word k."""
    if zero:
        j = isqrt(k-1)
        return j, k-1-j*j
    return k//2, k % 2


def projection(k, depth, blocks, zero):
    """Word k projected to the first depth blocks, allowing k beyond our sample."""
    u = 1
    for j in range(1, min(k-1, depth)+1):
        block = blocks[j-1]
        u *= block[3]*block[int(k-j >= 3)]
    if k >= 2:
        source, slot = queue(k, zero)
        if source <= depth:
            u *= blocks[source-1][5+slot]
    if k <= depth:
        u *= prod(blocks[k-1])
    return u


def supports(blocks, zero):
    n = len(blocks)
    primes = [p for block in blocks for p in block]
    check(len(primes) == len(set(primes)), "distinct primes")
    # After this bound every tag of these n blocks has been spent and every
    # A has been replaced by B. All later restricted words are identical.
    end = max(n+3, (n+1)**2+1 if zero else 2*n+2)
    W = [1]+[projection(k, n, blocks, zero) for k in range(1, end+1)]
    check(W[-1] == projection(10*end, n, blocks, zero), "stabilized tail")
    Q, C, pairs, reused, ranks = 1, 1, 0, 0, 0
    rows = []
    for i, block in enumerate(blocks, 1):
        A, B, E, a, z, *slots = block
        P = prod(block)
        old = gcd(W[i], Q)
        check(W[i]//old == P, "new block")
        check(all(W[k] % a == 0 for k in range(i, end+1)), "persistent marker")
        H = lcm(*(gcd(w, P) for w in W[i+1:]))
        check(H == A*B*a*prod(slots) == P//(E*z), "complete reused support")
        C *= H
        reused += len(slots)+3
        for offset, p in enumerate(slots):
            k = (i*i+1 if zero else 2*i)+offset
            check([j for j in range(1, end+1) if W[j] % p == 0] == [i, k],
                  "tag incidence is a unit vector on the later rows")
            check(gcd(W[k], prod(slots)) == p, "independent projected columns")
            ranks += 1
        R = 0
        for w in [1]+W[i+1:]:
            v = gcd(w, Q)
            pressure = v*gcd(xor(w, W[i]), Q)
            check(pressure == old*(v//gcd(v, old))**2, "pressure identity")
            R = max(R, pressure)
            pairs += 1
        changed = prod(b[1] for b in blocks[max(0, i-3):i-1])
        max_slot = max((p for b in blocks[:i-1] for p in b[5:]), default=1)
        check(old*changed**2 <= R <= old*(changed*max_slot)**2, "last two blocks bound")
        rows.append({"i": i, "P_bits": P.bit_length(), "C_bits": C.bit_length(),
                     "R_bits": R.bit_length(), "floor_log2_P_over_C": floor_log_ratio(P, C),
                     "floor_log2_P_over_R": floor_log_ratio(P, R)})
        Q *= P
    return {"rows": rows, "primes": len(primes), "reused_primes": reused,
            "projection_end": end, "R_checks": pairs, "queue_unit_columns": ranks}, W[1:n+1]


def overlaps(blocks, words):
    """Every nonempty XOR from the six blocks; every subspace as a prefix."""
    values = [1]
    for w in words:
        values += [xor(d, w) for d in values]
    check(len(set(values)) == 1 << len(words), "independent generators")
    splits = 0
    for subset, d in enumerate(values[2:], 2):
        i = subset.bit_length()
        j, offset = queue(i, True)
        u = gcd(d, words[j-1])
        mark = blocks[j-1][4] if subset & (1 << (j-1)) else blocks[j-1][5+offset]
        check(u % mark == 0 and 1 < u < d, "proper split at queue origin")
        t = words[j-1]//u
        check(gcd(d, t) == 1 and t*u == words[j-1], "split witness")
        if subset != 1 << (i-1):
            f = values[subset ^ (1 << (i-1))]
            g = gcd(words[i-1], f)
            for e, other in [(words[i-1], f), (f, words[i-1])]:
                check(d//gcd(e, d) == other//g and d*g*g == e*other, "CRT comparison")
        splits += 1
    # Subspaces are sets of vector indices. Their support is the lcm of
    # their squarefree representatives, independent of any basis order.
    spaces = {frozenset({0})}
    for v in range(1, len(values)):
        spaces |= {s | frozenset(v ^ x for x in s) for s in spaces if v not in s}
    check(len(spaces) == 2825, "all binary subspaces of dimension at most six")
    seen = [0]*len(blocks)
    for space in spaces:
        U = lcm(*(values[v] for v in space))
        for k, block in enumerate(blocks):
            P = prod(block)
            if U % P:
                outside = words[k]//gcd(words[k], U)
                check(outside > 1 and P % outside == 0, "first missing block")
                check(U % prod(prod(b) for b in blocks[:k]) == 0, "covered prefix")
                seen[k] += 1
                break
    return {"proper_splits": splits, "subspaces": len(spaces),
            "first_missing_block": seen, "fully_covered": len(spaces)-sum(seen)}


def leading_terms():
    # An integer log-weight model ignoring all marker and rounding errors.
    # In particular its finite rows are NOT additional prime certificates.
    rows = []
    for i in (4, 8, 16, 32, 64, 128, 256, 1024):
        P = 16*i**3
        prefix = 4*i*i*(i-1)**2
        C = 7*i*(i+1)*(2*i+1)
        R = 21*i*(i-1)*(2*i-1)//6+42*((i-1)**2+(i-2)**2)
        check(C == sum(42*j*j for j in range(1, i+1)), "model reused weight")
        check(R == sum(21*j*j*(3 if i-j <= 2 else 1) for j in range(1, i)),
              "model projected weight")
        check(P-C == 2*i**3-21*i*i-7*i, "model Phi margin")
        if i >= 16:
            check(min(P-C, P-R) > 0, "model eventually positive")
        rows.append({"i": i, "block_over_prefix": str(F(P, prefix)),
                     "Phi_log_margin": P-C, "P_over_R_log_margin": P-R})
    check(rows[0]["Phi_log_margin"] < 0, "early model failure retained")
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__).resolve()
    source = script.parents[1]/"mq-square-boundary"/"examples.py"
    certs = run_path(str(source))["CERTIFICATES"]
    samples = [F(i, 200) for i in range(1, 401)]+[F(1, 1000)]
    for a in samples:
        coefficients(a)
    critical = []
    for a, records in certs.items():
        result, _ = supports(critical_blocks(a, records), False)
        critical.append({"alpha": str(a), **result})
    blocks = zero_blocks()
    zero, words = supports(blocks, True)
    zero.update(overlaps(blocks, words))
    data = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
            "prime_certificate_source": "../mq-square-boundary/examples.py",
            "prime_certificate_source_sha256": sha256(source.read_bytes()).hexdigest(),
            "scope": ("Only finite checks. Supports use the whole future prescribed by the "
                      "queue rule. Signs of finite log margins are recorded without requiring "
                      "eventual behavior at small indices. No proof of infinite limits, arbitrary "
                      "presentations, transfer or uniqueness follows from these checks."),
            "coefficient_samples": len(samples), "critical_examples": critical,
            "zero_exponent_example": zero, "nominal_log_model_without_markers": leading_terms()}
    output = script.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(output.read_bytes() == encoded, "saved JSON or source digest differs")
    else:
        output.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
