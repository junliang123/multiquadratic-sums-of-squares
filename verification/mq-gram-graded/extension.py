"""Exact examples of protected Gram compression and integral extension."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def scale(k, v):
    return [k*x for x in v]


def add(a, b):
    return [x+y for x, y in zip(a, b, strict=True)]


def sub(a, b):
    return add(a, scale(-1, b))


def proj(x, v):
    return scale(F(dot(x, v), dot(v, v)), v)


def gram(columns):
    return [[dot(c, d) for d in columns] for c in columns]


def gs(columns):
    out = []
    for row in columns:
        v = row
        for old in out:
            v = sub(v, proj(v, old))
        check(dot(v, v) > 0, "dependent basis")
        out.append(v)
    return out


def apply(rows, v):
    return [dot(r, v) for r in rows]


def shadow():
    # After e3, the remaining projected kernel has one long generator.
    h = 1024
    x, w = [h, 1, 0], [1, -h, 0]
    new = sub([1, 0, 0], proj([1, 0, 0], x))
    check(dot(w, x) == 0 and dot(w, w) > 729**2, "cutoff")
    check(dot(w, new) == 1 and dot(w, w)*dot(new, new) == 1, "dual pair")
    return dict(kernel_squared=dot(w, w), added_squared=str(dot(new, new)))


def example():
    basis = [[int(i == j) for i in range(11)] for j in range(11)]
    x = [13, 1]+[12]*4+[1]*4+[0]
    # The first two positions are protected. Others are disjoint signed groups.
    merge = basis[:2]+[[0]*2+[1, 1, 1, -1]+[0]*5, [0]*6+[1, 1, 1, -1, 1]]
    back = list(zip(*merge, strict=True))
    tx = apply(merge, x)
    check(tx == [13, 1, 24, 2] and dot(x, x) == dot(tx, tx) == 750, "isometry")
    check(all(dot(c, c) == 1 for c in back), "groups")
    check(max(map(abs, x)) == 13 and all(t % 13 in (0, 1, 12) for t in x[2:]),
          "maximal subset in the quotient")
    coeff = [(1, 0), (0, 1)]+[(1, -1)]*4+[(0, 1)]*4+[(0, 0)]
    check([dot(c, x[:2]) for c in coeff] == x, "protected expressions")
    check(6 not in {a % 13 for a in (-1, 0, 1)}, "not a full residue system")

    # The unit coordinate makes this a basis of the entire integral kernel.
    kernel = [sub(e, scale(x[i], basis[1])) for i, e in enumerate(basis) if i != 1]
    orth = gs(kernel)
    check(all(dot(v, x) == 0 and dot(v, v) < 729**2 for v in kernel), "kernel")
    records = []

    def extend(y, shift):
        check(dot(tx, shift) == 0, "shift orthogonality")
        target = add(scale(F(dot(y, x), 750), tx), shift)
        y0 = list(map(round, target))
        diff = sub(y, apply(back, target))
        small = sub(y, apply(back, y0))
        check(dot(x, diff) == 0, "real kernel")
        for v, u in reversed(list(zip(kernel, orth, strict=True))):
            z = round(F(dot(u, diff), dot(u, u)))
            diff = sub(diff, scale(z, v))
            small = sub(small, scale(z, v))
        check(4*dot(diff, diff) <= sum(dot(u, u) for u in orth), "nearest plane")
        corr = apply(zip(*coeff, strict=True), small)+[0, 0]
        check(dot(tx, corr) == dot(x, small) != 0, "correction")
        result = add(y0, corr)
        err = sub(result, target)
        check(dot(tx, result) == dot(x, y) and dot(tx, err) == 0, "cross term")
        check(dot(err, err) <= 4, "bounded increment")
        records.append(dict(small=small, protected_correction=corr[:2]))
        return result, err

    magnitude, shear, offset = 3*2**88, 10**20+7, 10**25+13
    u, v = sub(basis[2], basis[3]), sub(basis[6], basis[7])
    y1 = add(add(scale(magnitude, u), basis[0]), add(scale(offset, x), basis[10]))
    y2 = add(add(add(scale(magnitude, v), scale(magnitude//3, u)), basis[4]),
             add(scale(-offset, x), basis[10]))
    y2 = add(y2, scale(shear, y1))
    f1, f2 = [sub(y, proj(y, x)) for y in (y1, y2)]
    ratio = F(dot(f1, f2), dot(f1, f1))
    check(F(1, 4) < ratio-shear < F(1, 2), "fractional shear")
    d2 = [dot(v, v) for v in gs([f1, f2])]
    check(min(d2) > 3**100, "projected scale")
    t1, err1 = extend(y1, [0]*4)
    t2, err2 = extend(y2, scale(ratio, err1))
    check(records[0]["small"][2] == 1 and records[1]["protected_correction"] == [1, -1],
          "nontrivial protected positions")
    z1, z2 = [sub(y, proj(y, tx)) for y in (t1, t2)]
    check(z1 == err1 and z2 == add(scale(ratio, err1), err2), "triangular transport")
    check(dot(z2, z2) > 10**38, "large actual error")
    check(sum(F(dot(e, e), d) for e, d in zip((err1, err2), d2, strict=True)) < F(1, 4),
          "normalized error")

    # Remove only the integral part of the shear, then complete a binary Gram.
    old = gram([y1, sub(y2, scale(shear, y1))])
    new = gram([t1, sub(t2, scale(shear, t1))])
    (a, c), (c2, b) = [sub(old[i], new[i]) for i in range(2)]
    check(0 < c == c2 < min(a, b), "diagonal dominance")
    pairs = [(1, 0)]+[(magnitude, magnitude//3)]*2+[(0, magnitude)]*2
    check(gram(list(zip(*pairs, strict=True))) == [[a, c], [c, b]], "binary completion")
    columns = [[0]*len(pairs), [p for p, _ in pairs], [q+shear*p for p, q in pairs]]
    out = [add_rows+extra for add_rows, extra in zip([tx, t1, t2], columns, strict=True)]
    check(gram(out) == gram([x, y1, y2]), "full integral extension")
    check(all(type(a) is int for col in out for a in col), "integrality")
    bare = [1]*4
    merged = dot([1, 1, 1, -1], bare)
    check(merged**2 == dot(bare, bare) and dot(bare, [1, 0, 0, 0]) % merged,
          "unprotected parity obstruction")
    return dict(original=x, merged=tx, steps=records, shear=shear,
                ratio_minus_shear=str(ratio-shear), unsheared_tail=[a, c, b],
                completion_rows=len(pairs), total_rows=len(out[0]), exact_gram=True)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="Two finite exact examples only. No large-scale lattice search.",
                  dual_projection=shadow(), extension=example())
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    dest = src.with_suffix(".json")
    if args.check:
        check(dest.read_bytes() == raw, "script digest or result bytes")
    else:
        dest.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
