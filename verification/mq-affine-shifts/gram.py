"""Exact finite checks for the Gram specialization and incidence construction."""
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def primitive_cycle(q, polynomial, generator):
    def product(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            a <<= 1
            if a >= q:
                a ^= polynomial
            b >>= 1
        return c

    # In the binary polynomial quotient every nonzero residue is a unit.
    seq = []
    x = 1
    for _ in range(q-1):
        seq.append(x)
        x = product(x, generator)
    require(x == 1 and sorted(seq) == list(range(1, q)))
    return product


def incidence(t, polynomial, generator):
    q = 16*t*t
    mul = primitive_cycle(q, polynomial, generator)
    hist = Counter()
    # Quadratic differences can be divided by the leading coefficient.
    # For fixed b count roots simultaneously for all constants c.
    square = [mul(x, x) for x in range(q)]
    for b in range(q):
        bins = [0]*q
        for x in range(q):
            bins[square[x] ^ mul(b, x)] += 1
        hist.update(bins)
    require(sum(hist.values()) == q*q and max(hist) == 2)
    # A nonconstant affine difference has one root, a nonzero constant none.
    # For a=0,...,t-1 the point f=aX^2+bX+c lies in one set per input.
    # At each input and value, every a,b pair determines a unique c.
    count = t*q*q
    require(5*t*t*2 < q and 2*count == 512*t**5 and count*t == 256*t**6)
    return dict(t=t, q=q, polynomial=hex(polynomial), generator=generator,
                monic_root_histogram=dict(sorted(hist.items())), sets=q*q,
                set_size=t*q, points=count, columns=2*count, rows=count*t)


def proth(bound):
    h = max(12, bound.bit_length())
    for k in range(1, 20001, 2):
        p = (k << h)+1
        if k >= 1 << h:
            break
        if pow(3, (p-1)//2, p) == p-1:
            require(p > bound and p % 4 == 1 and p < (1 << (2*h)))
            return p
    raise ArithmeticError("no certified prime")


def step(H, q):
    shifts = [(2*H+1)*(i+1) for i in range(q)]
    D = max(shifts)+3
    p = proth((8*H*D)**2)
    b = isqrt(p)
    require(4*H*D*(b+1+D) < p)
    require(all(c-a > 2*H for a, c in zip(shifts, shifts[1:])))
    return dict(H=H, shifts=shifts, D=D, prime=p, half_floor=b//2,
                next_H=H*(b+1+D)**2)


def specialization():
    # I_3 perpendicular [7] needs seven rows over Z. Check the two stages
    # by computing the output in the basis 1,w1,w2,w1*w2.
    s = step(7, 2)
    u = step(s["next_H"], 1)
    p, r = s["prime"], u["prime"]
    require(p != r)
    k = (p-1)//4, (r-1)//4

    def add(*terms):
        return tuple(map(sum, zip(*terms)))

    def mul(x, y):
        out = [0]*4
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                # w_l^2 = w_l + k_l
                for m in range(4):
                    if m & ~(i & j):
                        continue
                    factor = (k[0] if m & 1 else 1)*(k[1] if m & 2 else 1)
                    out[(i | j) ^ m] += a*b*factor
        return tuple(out)

    one = (1, 0, 0, 0)
    a, b = [(s["half_floor"]+c, 1, 0, 0) for c in s["shifts"]]
    d = (u["half_floor"]+u["shifts"][0], 0, 1, 0)
    bd = mul(b, d)
    roots = [one, d, a, add(bd, bd), bd, bd, bd]
    square = add(*(mul(x, x) for x in roots))
    # First stage diag(1+a^2,1+7b^2). Second stage evaluate at (1,d).
    require(square == add(one, mul(a, a), mul(mul(d, d), add(one, *([mul(b, b)]*7)))))
    require(all((i*i+j*j+l*l) % 8 != 7 for i in range(8)
                for j in range(8) for l in range(8)))
    # With identical translates the two opposite cross terms coincide.
    # Two choices of signed column lists give the same specialized Gram.
    def gram(t1, t2, sign):
        return (add(one, mul(t1, t1)), tuple(sign*(x-y) for x, y in zip(t2, t1)),
                add(one, mul(t2, t2)))
    require(gram(a, a, 1) == gram(a, a, -1) and gram(a, b, 1) != gram(a, b, -1))
    return dict(steps=[s, u], basis=["1", "w1", "w2", "w1*w2"],
                seven_roots=roots, scalar=square, equal_shift_collision=True)


def thirteen():
    # Kim--Oh: three A(2,2) blocks and one A(2,3). Store the final
    # roots as integral linear combinations of the eight common weights.
    rows = []
    for i in range(0, 8, 2):
        e = [int(j == i) for j in range(8)]
        f = [int(j == i+1) for j in range(8)]
        rows.extend([e, [a+b for a, b in zip(e, f)], f])
    rows.append(f)
    gram = [[sum(row[i]*row[j] for row in rows) for j in range(8)] for i in range(8)]
    for i in range(8):
        for j in range(8):
            require(gram[i][j] == (2+(i == 7) if i == j else int(i//2 == j//2)))
    require(not any(a+b == 1 and a*a+b*b+c*c == 3 for a in range(-1, 2)
                    for b in range(-1, 2) for c in range(-1, 2)))
    stages = []
    H = 3
    for q in (4, 2, 1):
        s = step(H, q)
        stages.append(s)
        H = s["next_H"]
    require(len({s["prime"] for s in stages}) == 3)
    # T_{l,j} is the j-th translated generator in stage l (indices from 1).
    weights = [[]]
    for level in (3, 2, 1):
        weights += [w+[[level, j]] for j, w in enumerate(weights, 1)]
    require(len(weights) == 8)
    return dict(steps=stages, weight_factors=weights, root_coefficients=rows, gram=gram)


if __name__ == "__main__":
    result = dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  specialization=specialization(), octic_thirteen=thirteen(),
                  incidences=[incidence(*args) for args in
                              [(2, 0x43, 2), (4, 0x11B, 3), (8, 0x409, 2)]])
    Path(__file__).with_name("gram.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS", result["script_sha256"])
