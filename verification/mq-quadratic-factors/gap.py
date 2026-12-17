"""Exact finite checks for the positive-minimum lemma. Python 3.10+, stdlib."""
from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

# A pair of exponents indexes u,v (or q,t in a determinant).
Poly = dict[tuple[int, int], int]


def add(a: Poly, b: Poly, factor: int = 1) -> Poly:
    c = a.copy()
    for k, x in b.items():
        c[k] = c.get(k, 0) + factor * x
        if not c[k]:
            del c[k]
    return c


def mul(a: Poly, b: Poly) -> Poly:
    c = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            key = i + k, j + l
            c[key] = c.get(key, 0) + x * y
    return {k: x for k, x in c.items() if x}


def determinant(rows: list[list[Poly]]) -> Poly:
    # Leibniz expansion collected by sets of used columns.
    acc = {0: {(0, 0): 1}}
    for row in rows:
        nxt = {}
        for mask, p in acc.items():
            for j, x in enumerate(row):
                if (mask >> j) & 1 or not x:
                    continue
                sign = -1 if (mask >> j).bit_count() % 2 else 1
                key = mask | (1 << j)
                nxt[key] = add(nxt.get(key, {}), mul(p, x), sign)
        acc = nxt
    return acc[(1 << len(rows)) - 1]


def evaluate(coeff: list[int], point: Fraction) -> Fraction:
    y = Fraction()
    for c in reversed(coeff):
        y = point * y + c
    return y


def test_case(h: int, e: int, reverse: bool):
    # P(x,y)=(x^2-1)^2+(y^2+h*(x^2-1)+e)^2. u=x^2,v=y^2.
    a = {(1, 0): 1, (0, 0): -1}
    b = add({(0, 1): 1, (0, 0): e}, a, h)
    p = add(mul(a, a), mul(b, b))
    # Complete the square in u-1. The unconstrained u at v=0 is feasible.
    assert 1 + h*h >= e*h
    mu = Fraction(e*e, 1 + h*h)
    u = 1 - Fraction(e*h, 1+h*h)
    assert (u-1)**2 + (h*(u-1)+e)**2 == mu
    # For the perturbation eta*(x^6+y^6), multiply the two gradient
    # equations by x/2,y/2. u^3=-q*u*P_u, v^3=-q*v*P_v, q=1/(3 eta).
    rules = [{k: -k[z]*c for k, c in p.items() if k[z]} for z in range(2)]
    basis = [(i, j) for i in range(3) for j in range(3)]

    @lru_cache(None)
    def reduce_monomial(i, j):
        if i < 3 and j < 3:
            return {(i, j, 0): 1}
        var = 1 if j >= 3 and (i < 3 or reverse) else 0
        output = {}
        for (r, s), c in rules[var].items():
            ii = i + r - (3 if var == 0 else 0)
            jj = j + s - (3 if var == 1 else 0)
            assert ii + jj < i + j
            for (l, m, step), value in reduce_monomial(ii, jj).items():
                k = l, m, step+1
                output[k] = output.get(k, 0) + c*value
        return output

    rows = []
    for pos, (i, j) in enumerate(basis):
        row = [{} for _ in basis]
        row[pos] = {(0, 1): 1}
        for (r, s), c in p.items():
            for (l, m, step), value in reduce_monomial(i+r, j+s).items():
                col = basis.index((l, m))
                row[col] = add(row[col], {(step, 0): value}, -c)
        rows.append(row)
    det = determinant(rows)
    assert det[0, len(basis)] == 1
    leading = max(a for a, _ in det)
    assert leading > 0
    coeff = [det.get((leading, j), 0) for j in range(10)]
    assert any(coeff) and evaluate(coeff, mu) == 0
    # Check finite-eta characteristic values at the origin and at
    # rational stationary u with v=0, using the exact positive eta.
    tested = 0
    for k in [2, 3, 5, 7, 11, 13]:
        w = u/k
        q = w*w / (-2*((1+h*h)*(w-1)+e*h))
        assert q > 0
        for t in [1+(e-h)**2, (w-1)**2+(h*(w-1)+e)**2]:
            assert sum(c*q**i*t**j for (i, j), c in det.items()) == 0
            tested += 1
    order = min(j for j, c in enumerate(coeff) if c)
    if e:
        assert 0 < mu <= 1 and mu * sum(map(abs, coeff[order+1:])) >= abs(coeff[order])
    return {
        "h": h, "e": e, "minimum": str(mu), "q_degree": leading,
        "leading_coefficients_low_to_high": [str(c) for c in coeff],
        "stationary_evaluations": tested, "determinant_terms": len(det),
        "determinant_sha256": sha256(repr(sorted(det.items())).encode()).hexdigest(),
    }


def report():
    cases = []
    for h in [1, 2, 3, 8, 31, 1024, 65537]:
        for e in [0, 1]:
            item = test_case(h, e, False)
            assert item == test_case(h, e, True)
            cases.append(item)
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "scope": "Even quartic examples. The elimination lemma and field theorem require proofs.",
        "variables": "u=x^2, v=y^2, q=1/(3 eta), t=unperturbed polynomial value",
        "orders_per_case": 2,
        "matrix_size": 9,
        "cases": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    out = Path(__file__).with_suffix(".json")
    data = json.dumps(report(), indent=2, ensure_ascii=False).encode() + b"\n"
    if args.check:
        if out.read_bytes() != data:
            raise SystemExit("record mismatch")
    else:
        out.write_bytes(data)
    print("PASS", out.name, sha256(data).hexdigest())
