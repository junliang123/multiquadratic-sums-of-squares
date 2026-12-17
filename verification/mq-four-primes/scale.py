"""取整评价行的最高次方向与缩放余项。仅用 Python 3.10+ 标准库。"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import isqrt, lcm
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


@dataclass(frozen=True)
class R:
    """a + b sqrt(2)."""
    a: Q = Q(0)
    b: Q = Q(0)

    def __post_init__(self):
        object.__setattr__(self, "a", Q(self.a))
        object.__setattr__(self, "b", Q(self.b))

    def __add__(self, y):
        y = cast(y)
        return R(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return R(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-cast(y))

    def __mul__(self, y):
        y = cast(y)
        return R(self.a*y.a+2*self.b*y.b, self.a*y.b+self.b*y.a)

    __rmul__ = __mul__

    def positive(self):
        if self.a*self.b >= 0:
            return self.a+self.b > 0
        return (self.a > 0) == (self.a*self.a > 2*self.b*self.b)

    def floor(self):
        d = lcm(self.a.denominator, self.b.denominator)
        x, y = int(self.a*d), int(self.b*d)
        r = isqrt(2*y*y)
        n = (x+(r if y >= 0 else -r-1))//d
        check((R(n+1)-self).positive() and not (R(n)-self).positive(), "取整区间")
        return n

    def pair(self):
        return [str(self.a), str(self.b)]


def cast(y):
    return y if isinstance(y, R) else R(y)


def products(v):
    return [x*y for x, y in combinations_with_replacement(v, 2)]


def reduce_row(row, basis):
    # 余量加上 weights 对原始基行的组合等于输入行。
    v = list(map(Q, row))
    weights = [Q(0)]*len(basis)
    for col in sorted(basis):
        if v[col]:
            pivot_row, mix = basis[col]
            factor = v[col]
            v = [x-factor*y for x, y in zip(v, pivot_row)]
            for i, c in enumerate(mix):
                weights[i] += factor*c
    return v, weights


def evaluation_span(points):
    basis, pivots, rows = {}, [], []
    for k, n in points:
        row = products([1, k, *n])
        rem, w = reduce_row(row, basis)
        if any(rem):
            j = next(i for i, c in enumerate(rem) if c)
            z = rem[j]
            basis[j] = ([x/z for x in rem], [-x/z for x in w]+[1/z])
            pivots.append((k, n))
            rows.append(row)
    return basis, pivots, rows


def certificates(alpha, basis, rows):
    # 对 (1,k,n) 的对称平方除以 k² 后，极限是 (0,1,alpha) 的对称平方。
    limit = products([R(), R(1), *alpha])
    weights = []
    for part in ("a", "b"):
        target = [getattr(x, part) for x in limit]
        rem, w = reduce_row(target, basis)
        check(not any(rem), "方向不在行空间")
        recovered = [sum(c*x for c, x in zip(w, col)) for col in zip(*rows)]
        check(recovered == target, "基行线性组合")
        weights.append(w)
    return [R(x, y) for x, y in zip(*weights)]


def data(m, seed):
    # 每个 P 为 A/sqrt(T)。同一批 A 满足同一中心 s0 的格同余。
    s0 = 13+seed
    blocks = []
    for i, T in enumerate((3, 5, 7, 15, 21, 35, 105)[:m]):
        u = i-seed
        v = (-1)**i*(i+1+seed)
        A = ((T-s0*v, T*u-s0*(1+u*v)), (v, 1+u*v))
        check(A[0][0]*A[1][1]-A[0][1]*A[1][0] == T, "格基行列式")
        check(all((x+s0*y) % T == 0 for x, y in zip(*A)), "格同余")
        # C' 是两行的 Gram 矩阵。允许部分 C'22 为零。
        b = R() if seed == 2 and i % 2 else R(2+i, (-1)**seed)
        C = (R(1+u*u), u*b, b*b)
        blocks.append((T, A, C))
    return blocks


def form(row, C):
    x, y = row
    a, b, c = C
    return a*x*x+2*b*x*y+c*y*y


def scaled(k, n, blocks, K):
    # 直接以 e2 配对 K² (U_k H U_k^t - sum P_j U_n C'_j U_n^t P_j^t)。
    def shear(row, t):
        x, y = row
        return x, y+x*t

    value = form(shear((0, 1), k), (R(3), R(1), R(2)))
    for h, (T, A, C) in zip(n, blocks):
        value = value-Q(1, T)*form(shear(A[1], h), C)
    return K*K*value


def check_scale(alpha, pivots, weights, points):
    tests = []
    for seed, K in enumerate((1, 19, 10**9+7)):
        blocks = data(len(alpha), seed)
        expected = -K*K*sum(Q(A[1][0]**2, T)*a*a*C[2]
                            for a, (T, A, C) in zip(alpha, blocks))
        check((-expected).positive(), "非零的负二次项")
        projected = sum(w*scaled(k, n, blocks, K) for w, (k, n) in zip(weights, pivots))
        check(projected == expected, "原始基点的加权求和")
        for k, n in points:
            def at(t):
                return scaled(k+t, [h+t*a for h, a in zip(n, alpha)], blocks, K)
            value = Q(1, 2)*(at(1)+at(-1)-2*at(0))
            check(value == expected, "直线上的二阶差分")
        tests.append(dict(K=K, quadratic=expected.pair(), differences=len(points)))
    return tests


def sample(name, W, alpha, indices):
    points = []
    refloored = 0
    for i in indices:
        k = W*i
        n = [(k*a).floor() for a in alpha]
        points.append((k, n))
        refloored += int(any(R(((k+W)*a).floor()) != h+W*a for h, a in zip(n, alpha)))
    basis, pivots, rows = evaluation_span(points)
    w = certificates(alpha, basis, rows)
    return dict(name=name, W=W, alpha=[a.pair() for a in alpha], samples=len(points),
                last_k=points[-1][0], monomials=len(rows[0]), rank=len(basis),
                pivot_k=[k for k, n in pivots], weights=[x.pair() for x in w],
                refloored_changes=refloored, scale=check_scale(alpha, pivots, w, points))


def pell():
    # 连分数给出的两侧近整数点。只用整数递推。
    x, y = 1, 1
    for i in range(36):
        sign = (-1)**(i+1)
        check(x*x-2*y*y == sign, "Pell 恒等式")
        check(R(0, y).floor() == x-int(sign > 0), "近整数边界")
        yield y
        x, y = x+2*y, x+y


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    z, h, u = R(0, 1), R(Q(1, 2)), R(Q(2, 3))
    dense = range(1, 97)
    examples = [
        sample("有理整步", 6, [h, u], dense),
        sample("有理变余类", 5, [h, u, R(Q(5, 4))], dense),
        sample("无理近整数", 1, [z], pell()),
        sample("无理互补", 3, [z, R(2)-z], dense),
        sample("混合稀疏", 7, [h, z+u, R(2)-z*h], [i*i+1 for i in dense]),
        sample("七坐标", 9, [h, u, z, R(2)-z, z+h, 2*z+u, R(3)-z*h], dense),
    ]
    check(examples[0]["refloored_changes"] == 0, "有理整步边界")
    check(all(x["refloored_changes"] == x["samples"] for x in examples[1:]),
          "重取整与仿射平移的差异")
    # 只有前两点时 n=k，故 (n-k)^2 在样本上为零而方向值非零。
    short, _, _ = evaluation_span([(k, [(k*z).floor()]) for k in (1, 2)])
    leading = products([R(), R(1), z])
    check(all(any(reduce_row([getattr(x, p) for x in leading], short)[0])
              for p in ("a", "b")), "过短前缀应不足")
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限取整轨道及合成矩阵的系数恒等式。未检验无限着色、实际可行性或平方表示。",
                  convention="数对表示 a+b√2。基点权重的两列分别还原方向的有理部分和根号系数。",
                  short_prefix="α=√2 的 k=1,2 样本不包含方向的任一有理分量。",
                  examples=examples)
    path = script.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
