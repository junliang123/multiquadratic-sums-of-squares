"""二阶对称矩阵的三行行列式与半正定边界。Python 3.10+ 标准库。"""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def check(ok, message):
    if not ok:
        raise AssertionError(message)


class Polynomial(dict):
    """整数系数稀疏多项式。每个单项式是变量编号的有序元组，重复表示乘幂。"""

    @staticmethod
    def as_poly(value):
        if isinstance(value, Polynomial):
            return value
        check(isinstance(value, int), "系数须为整数")
        return Polynomial({(): value}) if value else Polynomial()

    def __add__(self, other):
        result = Polynomial(self)
        for key, coef in self.as_poly(other).items():
            result[key] = result.get(key, 0) + coef
            if not result[key]:
                del result[key]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({key: -coef for key, coef in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = self.as_poly(other)
        result = Polynomial()
        for a, x in self.items():
            for b, y in other.items():
                key = tuple(sorted(a+b))
                result[key] = result.get(key, 0) + x*y
        return Polynomial({key: coef for key, coef in result.items() if coef})

    __rmul__ = __mul__

    def __pow__(self, power):
        check(isinstance(power, int) and power >= 0, "次数")
        result = self.as_poly(1)
        for _ in range(power):
            result = result*self
        return result


def determinant(rows):
    (x, y, z), (r, s, t), (h, i, j) = rows
    return x*(s*j-t*i) - y*(r*j-t*h) + z*(r*i-s*h)


def multiply(left, right):
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*right))
                 for row in left)


def transform(D, H):
    return multiply(multiply(D, H), tuple(zip(*D)))


def row(D, H, k, lam, scale=1):
    # 实际矩阵为 D/scale，返回 scale² F(k) 的三个坐标。
    X = transform(((1, k), (0, 1)), H)
    shift = ((X[0][0]-lam, X[0][1]), X[1])
    Y = transform(D, shift)
    check(Y[0][1] == Y[1][0], "对称性")
    return tuple(scale**2*X[i][j]-Y[i][j] for i, j in ((0, 0), (0, 1), (1, 1)))


def expansion():
    names = ["a", "b", "c", "d", "u", "v", "f", "lambda", "k1", "k2", "k3"]
    a, b, c, d, u, v, f, lam, x, y, z = [
        Polynomial({(i,): 1}) for i in range(len(names))]
    D, H = ((a, b), (c, d)), ((u, v), (v, f))
    lhs = determinant([row(D, H, k, lam) for k in (x, y, z)])
    gamma = a*d-b*c
    vandermonde = (y-x)*(z-x)*(z-y)
    weight = (1+gamma)**2-(a+d)**2
    rhs = -f**2*(f*(1-gamma)*weight + lam*c**2*(1+gamma))*vandermonde
    special = -2*lam*c**2*f**2*vandermonde
    correction = (gamma-1)*f**2*(f*weight-lam*c**2)*vandermonde
    check(lhs and rhs and lhs == rhs, "一般行列式恒等式")
    check(special and correction and not (lhs-special-correction), "模行列式减一")
    induced = ((a*a, 2*a*b, b*b), (a*c, a*d+b*c, b*d), (c*c, 2*c*d, d*d))
    residual = tuple(tuple(int(i == j)-induced[i][j] for j in range(3))
                     for i in range(3))
    check(determinant(residual) == (1-gamma)*weight, "对称平方算子")
    check(determinant([(induced[i][0], residual[i][1], residual[i][0])
                       for i in range(3)]) == -c*c*(1+gamma), "校正项余子式")
    return dict(variables=names, lhs_terms=len(lhs), rhs_terms=len(rhs),
                max_total_degree=max(map(len, lhs)), special_terms=len(special),
                general_difference_terms=len(lhs-rhs),
                sl2_difference_after_factoring=len(lhs-special-correction))


def psd(triple):
    u, v, f = triple
    return u >= 0 and f >= 0 and u*f >= v*v


def finite_psd():
    matrices = [((a, b), (c, d)) for a, b, c, d in product(range(-4, 5), repeat=4)
                if a*d-b*c == 4]
    values = [((u, v), (v, f)) for u, v, f in product(range(4), range(-3, 4), range(1, 4))
              if psd((u, v, f))]
    tests = 0
    counts = {"rank_one": [0, 0, 0], "positive_definite": [0, 0, 0]}
    for H in values:
        key = "rank_one" if H[0][0]*H[1][1] == H[0][1]**2 else "positive_definite"
        for D in matrices:
            rows = [row(D, H, k, 0, 2) for k in range(-2, 3)]
            tests += len(rows)
            good = sum(map(psd, rows))
            counts[key][min(2, good)] += 1
            scalar = D in (((2, 0), (0, 2)), ((-2, 0), (0, -2)))
            check((good >= 2) == scalar, "两个位置的刚性")
            if scalar:
                check(all(r == (0, 0, 0) for r in rows), "标量矩阵")
    return dict(matrices=len(matrices), H_count=len(values), tests=tests,
                counts_by_zero_one_or_more_good_positions=counts)


def boundaries():
    # 反例均按四倍矩阵记录，避免二分母。
    diag = ((4, 0), (0, 1))
    bad_H = ((-2, 0), (0, 1))
    indefinite = [row(diag, bad_H, k, 0, 2) for k in (-1, 0, 1)]
    check(indefinite == [(12, 0, 3), (24, 0, 3), (12, 0, 3)], "去掉 H 半正定")
    zero_f = [row(((1, 0), (0, 4)), ((1, 0), (0, 0)), k, 0, 2) for k in (-1, 0, 1)]
    check(zero_f == [(3, 0, 0)]*3, "去掉 f 正性")
    one = [row(((0, -2), (2, 0)), ((1, 0), (0, 1)), k, 0, 2) for k in (-1, 0, 1)]
    check(list(map(psd, one)) == [False, True, False], "单点不足")
    # det D = -1 时，两个不同位置可以由同一个反射固定。
    reverse = [row(((0, 4), (1, 0)), ((3, 0), (0, 1)), k, 0, 2) for k in (-1, 0, 1)]
    check(reverse == [(0, 0, 0), (-4, 0, 1), (0, 0, 0)], "反射算例")
    return dict(scale=4, k=[-1, 0, 1], indefinite_H=indefinite, zero_f=zero_f,
                one_position=one, orientation_reversing=reverse)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="稀疏整数多项式的完整系数比较。半正定性部分仅作有限检查。",
                  identity=expansion(), rigidity=finite_psd(), boundaries=boundaries())
    content = (json.dumps(result, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == content, "结果或脚本摘要不一致")
    else:
        output.write_bytes(content)
    print(result["status"], result["script_sha256"])


if __name__ == "__main__":
    main()
