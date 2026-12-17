"""Integer digit lifting and a finite counting obstruction. Python 3.10+."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    require(len(a[0]) == len(b), "dimension")
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)] for row in a]


def gram(a):
    return mul(transpose(a), a)


def det(a):
    # Fraction-free elimination with pivoting.
    a = [row[:] for row in a]
    sign = prev = 1
    for j in range(len(a)-1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            sign *= -1
        for i in range(j+1, len(a)):
            for k in range(j+1, len(a)):
                v = a[i][k]*a[j][j] - a[i][j]*a[j][k]
                require(v % prev == 0, "exact division")
                a[i][k] = v // prev
        prev = a[j][j]
    return sign * a[-1][-1]


def digits(x, b, d, centered):
    v = abs(x)
    out = []
    for _ in range(d-1):
        v, r = divmod(v, b)
        if centered and 2*r > b:
            v += 1
            r -= b
        out.append(r)
    return [(-1 if x < 0 else 1)*z for z in out + [v]]


def lift(a, b, d, centered=False):
    n, k = len(a), len(a[0])
    g = gram(a)
    h = max(g[i][i] for i in range(k))
    y = [[z for x in row for z in digits(x, b, d, centered)] for row in a]
    t = [[b**(i % d) if j == i//d else 0 for j in range(k)] for i in range(k*d)]
    c = []
    for i in range(k*d):
        if i % d != d-1:
            v = [0]*(k*d)
            v[i], v[i+1] = b, -1
            c.append(v)
    require(mul(y, t) == a and not any(map(any, mul(c, t))), "carry")
    f = gram(y+c)
    require(mul(mul(transpose(t), f), t) == g, "pullback")
    require(det(f) > 0, "full rank")
    if n == k:
        require(det(f) == det(g), "square determinant")
    for j, col in enumerate(transpose(y)):
        top = j % d == d-1
        norm = sum(x*x for x in col)
        require(f[j][j] - norm <= b*b+1, "carry height")
        if not centered:
            require(norm*b**(2*d-2) <= h if top else norm <= n*(b-1)**2, "height")
        elif top:
            for x, r in zip(col, a):
                require(2*(b-1)*abs(x*b**(d-1)-r[j//d]) <= b*(b**(d-1)-1), "top")
        else:
            require(4*norm <= n*b*b, "centered height")
    return y, c, t, f


def obstruction():
    # Exactly count all possible columns inside the integer ball.
    # Q^((N-k)k) candidates vs ball(U)^(dk) Q^(dk^2) possible images.
    n, k, d, q, limit = 64, 2, 2, 256, 1024
    ways = [1]+[0]*limit
    for _ in range(n):
        ways = [ways[j]+2*sum(ways[j-i*i] for i in range(1, isqrt(j)+1))
                for j in range(limit+1)]
    target = q**((n-k)*k)
    count = 0
    for u, v in enumerate(ways):
        before = count
        count += v
        if count**(d*k)*q**(d*k*k) >= target:
            require(u > 0 and before**(d*k)*q**(d*k*k) < target, "last failure")
            return dict(N=n, k=k, d=d, Q=q, H=1+(n-k)*(q-1)**2,
                        height_required_at_least=u, ball_size_at_previous=before,
                        ball_size_at_bound=count, inputs=target)
    raise ArithmeticError("increase counting limit")


def build():
    cases = [(2, 2), (2, 4), (3, 3), (5, 2)]
    full = total = 0
    for entries in product(range(-2, 3), repeat=4):
        a = [list(entries[:2]), list(entries[2:])]
        if det(a) == 0:
            continue
        full += 1
        for b, d in cases:
            for centered in (False, True):
                lift(a, b, d, centered)
                total += 1
    # The top quotient can exceed the base. Replacing four equal rows by
    # their double changes the number of rows of the lifted representation.
    a = [[-121, 8], [15, -42]]*4
    y, c, t, f = lift(a, 3, 3)
    v = [[2*x for x in row] for row in y[:2]]+c
    recovered = mul(v, t)
    require(gram(v) == f and gram(recovered) == gram(a) and len(v) < len(a), "shortening")
    require(max(abs(x) for row in y for x in row) >= 3, "unbounded top")
    lift(a, 3, 3, True)
    lift([[0, -65], [1, 4], [33, 27]], 2, 5, True)
    return dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                exhaustive=dict(full_rank=full, cases=cases, digit_conventions=2, lifts=total),
                replacement=dict(A=a, Y=y, C=c, T=t, F=f, V=v, recovered=recovered, G=gram(a)),
                counting=obstruction())


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    path = Path(__file__).with_suffix(".json")
    raw = (json.dumps(build(), sort_keys=True, indent=2)+"\n").encode()
    if parser.parse_args().check:
        require(path.read_bytes() == raw, "record mismatch")
    else:
        path.write_bytes(raw)
    print("PASS")
