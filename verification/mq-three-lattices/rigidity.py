"""一条和两条秩一方向的代数恒等式与正性算例。Python 3.10+ 标准库。"""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def check(ok, why):
    if not ok:
        raise AssertionError(why)


class Poly(dict):
    """稀疏整数多项式，单项式以排好序的单字母变量串表示。"""

    @staticmethod
    def cast(x):
        if isinstance(x, Poly):
            return x
        check(isinstance(x, int), "系数须为整数")
        return Poly({"": x}) if x else Poly()

    def __add__(self, other):
        out = Poly(self)
        for term, coef in self.cast(other).items():
            out[term] = out.get(term, 0) + coef
            if not out[term]:
                del out[term]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({t: -c for t, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = Poly()
        for x, a in self.items():
            for y, b in self.cast(other).items():
                term = "".join(sorted(x+y))
                out[term] = out.get(term, 0)+a*b
        return Poly({x: a for x, a in out.items() if a})

    __rmul__ = __mul__

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "次数")
        out = self.cast(1)
        for _ in range(n):
            out = out*self
        return out

    def coefficient(self, n):
        return Poly({x.replace("t", ""): a for x, a in self.items() if x.count("t") == n})


def product2(A, B):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*B))
                 for row in A)


def transpose(A):
    return tuple(zip(*A))


def congruence(D, H):
    return product2(product2(D, H), transpose(D))


def shear(t):
    return ((1, t), (0, 1))


def form(p, C, q):
    return sum(p[i]*C[i][j]*q[j] for i, j in product(range(2), repeat=2))


def symbolic():
    a, b, c, d, r, s, t, u, v, f = [Poly({x: 1}) for x in "abcdrstuvf"]
    D, C = ((a, b), (c, d)), ((u, v), (v, f))
    e, n, m = (0, 1), (1, -r), (1, -s)
    nu, mu = a-r*c, a-s*c
    gamma, delta = a*d-b*c, u*f-v*v
    B = product2(D, shear(t))
    Y = congruence(B, C)
    mixed = form(n, Y, e)
    derivative = mixed.coefficient(1)+2*t*mixed.coefficient(2)
    q = B[1]
    residual = (q[0], q[1]-nu)
    square = form(residual, C, residual)
    projection = form(n, Y, m)
    discriminant = projection.coefficient(1)**2-4*projection.coefficient(2)*projection.coefficient(0)
    tests = {
        "leading": (form(n, Y, n).coefficient(2), nu**2*f),
        "mixed_derivative": (derivative, 2*nu*form(q, C, e)-gamma*f),
        "square_completion": (square, Y[1][1]-derivative-gamma*f+nu**2*f),
        "active_square": (f*square, form(residual, C, e)**2+c**2*delta),
        "two_leading": (projection.coefficient(2), f*nu*mu),
        "two_discriminant": (discriminant,
                             gamma**2*(r-s)**2*f**2-4*(nu*mu)**2*delta),
        "orientation": (nu*(b-s*d)-mu*(b-r*d), gamma*(r-s)),
    }
    results = {}
    for name, (lhs, rhs) in tests.items():
        check(lhs and lhs == rhs, name)
        results[name] = dict(terms=len(lhs), difference_terms=len(lhs-rhs))
    return results


def symmetric(u, v, f):
    return ((u, v), (v, f))


def components(C):
    check(C[0][1] == C[1][0], "矩阵对称")
    return C[0][0], C[0][1], C[1][1]


def positive(C):
    u, v, f = components(C)
    return u >= 0 and f >= 0 and u*f >= v*v


def difference(H, terms, t):
    total = congruence(shear(t), H)
    for D, C in terms:
        part = congruence(product2(D, shear(t)), C)
        total = tuple(tuple(total[i][j]-part[i][j] for j in range(2)) for i in range(2))
    return total


def single_direction():
    # 两个相反下剪切的活动项，可选再加两个非活动项。
    tests = hits = inactive = 0
    for r, t0, z, gap, extra in product(range(-2, 3), range(-2, 3), (1, 2), (0, 1), (0, 1)):
        H = symmetric(2*((r-t0)**2+gap+extra), 2*(r-t0), 2)
        terms = []
        for sign in (-1, 1):
            theta = 2*sign
            base = product2(shear(r), ((1, 0), (sign*z, 1)))
            D = product2(base, shear(-theta-t0))
            C = symmetric(theta**2+gap, theta, 1)
            terms.append((D, C))
            if extra:
                terms.append((base, symmetric(extra, 0, 0)))
        check(positive(H) and all(positive(C) for _, C in terms), "一方向输入正性")
        for t in range(-3, 4):
            tests += 1
            out = difference(H, terms, t)
            k = -2*z*z*((t-t0)**2+gap+extra)
            check(out == symmetric(k*r*r, k*r, k), "一方向精确余项")
            inactive += bool(extra)
            if positive(out):
                hits += 1
                check(t == t0 and not gap and not extra, "判等位置")
                for D, C in terms:
                    nu = D[0][0]-r*D[1][0]
                    q = product2(D, shear(t))[1]
                    check(form(q, C, (0, 1)) == nu*C[1][1], "判等时的非对角约束")
    return dict(positions=tests, with_inactive=inactive, psd_positions=hits)


def two_directions():
    tests = hits = rank_one = 0
    for r, s in product(range(-2, 3), repeat=2):
        if r == s:
            continue
        lines = ((r, s), (1, 1))
        inverse = ((F(1, r-s), F(-s, r-s)), (F(-1, r-s), F(r, r-s)))
        check(product2(lines, inverse) == shear(0), "两个方向构成基")
        for mu, theta, gap in product((F(-2), F(-1, 2), F(1, 2), F(2)), (-1, 0, 1), (0, 1)):
            D = product2(product2(lines, ((mu, 0), (0, 1/mu))), inverse)
            check(D[1][0] != 0, "下三角坐标")
            H = symmetric(theta*theta+gap, theta, 1)
            for t in range(-3, 4):
                tests += 1
                out = difference(H, [(D, H)], t)
                check(form((1, -r), out, (1, -s)) == 0, "两方向张成")
                expected = not gap and theta+t == (r if abs(mu) < 1 else s)
                check(positive(out) == expected, "收缩特征线")
                if positive(out):
                    hits += 1
                    rank_one += int(out[1][1] > 0 and out[0][0]*out[1][1] == out[0][1]**2)
    return dict(positions=tests, psd_positions=hits, nonzero_rank_one=rank_one)


def boundaries():
    # 已知多项式恒等式时，秩一输入可以在一个位置留下非零正半定余项。
    D = ((2, 0), (F(3, 2), F(1, 2)))
    H = symmetric(0, 0, 1)
    out = difference(H, [(D, H)], 0)
    check(out == symmetric(0, 0, F(3, 4)), "单点不能推出保持矩阵")
    # 仅检验两个点的张成条件可能看不到非零校正。
    D = ((0, -1), (1, 0))
    H, C = symmetric(16, -2, 4), symmetric(1, -2, 4)
    check(positive(H) and positive(C), "两点算例输入")
    rows = [difference(H, [(D, C)], t) for t in (0, 1, 2)]
    for index, X in enumerate(rows):
        check((form((1, -2), X, (1, 2)) == 0) == (index < 2), "两点未确定恒等式")
        check(positive(X) == (index < 2), "前两点正定")
    return dict(rank_one_at_zero=[str(x) for x in components(out)],
                insufficient_two_samples=[components(X) for X in rows])


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="整数多项式逐系数比较与有限正性样例，不核验无限域转移。",
                  symbolic=symbolic(), single=single_direction(), double=two_directions(),
                  boundaries=boundaries())
    output = script.with_suffix(".json")
    data = (json.dumps(result, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(output.read_bytes() == data, "结果或脚本摘要不同")
    else:
        output.write_bytes(data)
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
