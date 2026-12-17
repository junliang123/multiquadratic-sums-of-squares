"""相对误差闭合的两组独立有限核验。Python 3.10+，只用标准库。"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path


def require(ok, label):
    if not ok:
        raise ValueError(label)


# 对称矩阵按 11,12,22 存储。行作用在右侧。
E2 = (Q(0), Q(1))


def shear(row, t):
    x, y = row
    return x, y + t*x


def right(row, matrix):
    return tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*matrix))


def pair(u, gram, v):
    a, b, c = gram
    return u[0]*(a*v[0]+b*v[1]) + u[1]*(b*v[0]+c*v[1])


def gram_test(r, j_count, seed):
    n = (Q(1), -r)
    blocks = []
    for j in range(j_count):
        # 面积一，首列纵坐标非零。
        z = Q((-1)**(j+seed), seed+j+1)
        a = Q(seed+j+2, seed+j+1)
        b = Q(j-seed, 3)
        d = (1+b*z)/a
        D = ((a, b), (z, d))
        require(a*d-b*z == 1, "面积")
        x = Q(2*j-3, seed+1)
        f = Q(0 if j % 4 == 3 else j+1)
        G = (x*x*f+(seed+j) % 3, x*f, f)
        blocks.append((D, G))
    X = tuple(sum(g[i] for _, g in blocks) + (seed if i == 0 else 0)
              for i in range(3))

    def F(u, v, t):
        return pair(shear(u, t), X, shear(v, t)) - sum(
            pair(shear(right(u, D), t), G, shear(right(v, D), t))
            for D, G in blocks)

    # 直接在 t = -1,0,1 算差分，另用完成平方公式比较。
    eps1 = (F(n, n, 1)+F(n, n, -1)-2*F(n, n, 0))/2
    eps2 = (F(n, E2, 1)-F(n, E2, -1))/2
    f22 = F(E2, E2, 0)
    energy = second = first = 0
    for D, G in blocks:
        p, q = right(n, D), right(E2, D)
        nu, z = p[0], q[0]
        require(tuple(nu*y-z*x for x, y in zip(p, q)) == E2,
                "两行行列式的符号")
        v = (q[0], q[1]-nu)
        require(pair(v, G, v) >= 0, "各块能量非负")
        energy += pair(v, G, v)
        second += nu**2*G[2]
        first += 2*nu*pair(q, G, E2)
    require(second == X[2]-eps1 and first == 2*X[2]-eps2, "两项比较")
    require(energy == -f22+eps2-eps1, "相对误差配方")
    return f22


def gram_examples():
    slopes = (Q(0), Q(5, 3), Q(-13, 2), Q(10**24+17, 11))
    counts = (1, 2, 4, 7)
    values = [gram_test(r, m, i) for r in slopes for m in counts
              for i in range(1, 13)]
    # 秩一块在第一个位置可满足等号行式，第二个位置必须改变。
    witnesses = []
    for x in (1, 5, 31):
        for z in (Q(1), Q(-1, 37), Q(1, 10**18)):
            r = -x
            D = ((1, 0), (z, 1))
            q = right(E2, D)
            nu = right((1, -r), D)[0]
            u = (q[0], q[1]-nu)
            def defect(k):
                return pair(u, (k*k, k, 1), E2)
            require(defect(x) == 0 and defect(x+7) == 7*z, "两位置作差")
            witnesses.append(defect(x+7))
    return dict(slopes=list(map(str, slopes)), block_counts=counts,
                identities=len(values), positive_F22=sum(v > 0 for v in values),
                two_position_checks=len(witnesses))


@dataclass(frozen=True)
class Root:
    """a + b sqrt(2)。本核验只需加减、有理倍及大小比较。"""
    a: Q = Q(0)
    b: Q = Q(0)

    def __add__(self, y):
        return Root(self.a+y.a, self.b+y.b)

    def __sub__(self, y):
        return Root(self.a-y.a, self.b-y.b)

    def __mul__(self, c):
        return Root(self.a*c, self.b*c)

    def __lt__(self, y):
        z = y-self
        a, b = z.a, z.b
        if a*b >= 0:
            return a+b > 0
        return (a > 0) == (a*a > 2*b*b)

    def __abs__(self):
        return self*(-1) if self < Root() else self


def combine(weights, rows):
    return [sum(w*x for w, x in zip(weights, col)) for col in zip(*rows)]


def monomial(x):
    return [u*v for u, v in combinations_with_replacement((Q(1), *x), 2)]


def coefficients(evaluate):
    a, b, c = (evaluate(t) for t in (-1, 0, 1))
    return (c-a)*Q(1, 2), (a+c-b*2)*Q(1, 2)


def position(k, alpha):
    return (Q(k), *(Q((k*a)//1) for a in alpha))


def evaluation_test(alpha, step, r, delta, scale):
    points = [position(k*step, alpha) for k in range(1, 25)]
    direction = (Q(1), *alpha)
    basis, echelon, rows = [], [], []

    def decompose(row):
        v, w = list(row), [Q(0)]*len(basis)
        for pivot, unit, weights in echelon:
            c = v[pivot]
            v = [x-c*y for x, y in zip(v, unit)]
            for j, y in enumerate(weights):
                w[j] += c*y
        return v, w

    for x in points:
        row = monomial(x)
        rem, w = decompose(row)
        if any(rem):
            p = next(j for j, y in enumerate(rem) if y)
            c = rem[p]
            echelon.append((p, [y/c for y in rem], [-y/c for y in w]+[1/c]))
            basis.append(x)
            rows.append(row)
    # 每个位置取一对同步共轭行 (u, ±v√2)，它们张成同一个二维空间。
    def uv(x):
        return 3+int(x[0]) % 4, 1+int(x[0]) % 2

    def shifted(x, t):
        return tuple(a+t*b for a, b in zip(x, direction))

    def residual(x, source, sign, power):
        # 行变量取 source 处的共轭，评价变量 x 可独立移动。
        # 三个斜率为 r, r+δ/3, r+δ。power=0,1,2 分别返回
        # F22、n_r F e2 和 n_r F n_r^t，直接用配对计算。
        u, v = uv(source)
        total = Root()
        for j, shift in enumerate((Q(0), Q(1, 3), Q(1))):
            s = r+shift*delta
            q = 1+(x[0]+(j+1)*x[1]-x[-1])**2
            weight = Root(Q(u), Q((-1)**j*sign*v))*(scale*q)
            require(Root() < weight, "正权")
            outer = (s*s, s, Q(1))
            n = (Q(1), -r)
            a = n if power else E2
            b = n if power == 2 else E2
            total = total+weight*pair(a, outer, b)
        return total

    signs = (-1, 1)
    samples = {(x, e, l): residual(x, x, e, l)
               for x in basis for e in signs for l in range(3)}
    M = max(samples[x, e, 0] for x in basis for e in signs)
    for (x, e, l), y in samples.items():
        require(not M*(delta**l) < abs(y), "真实样本配对界")

    norms = [Q(0), Q(0)]
    ntests = 0
    for x in basis:
        u, v = uv(x)
        polynomials = list(zip(*(monomial(shifted(x, t)) for t in (-1, 0, 1))))
        for order in (1, 2):
            coeff = [coefficients(lambda t: col[1+t])[order-1] for col in polynomials]
            rem, w = decompose(coeff)
            require(not any(rem) and combine(w, rows) == coeff, "评价行系数复原")
            for e in signs:
                reconstructed, size = Root(), Q(0)
                for h, weight in zip(basis, w):
                    uh, vh = uv(h)
                    for eh in signs:
                        # (u,e v√2)=Σ_{eh=±1} c(eh) (uh,eh vh√2)。
                        c = (Q(u, uh)+e*eh*Q(v, vh))/2
                        reconstructed += samples[h, eh, order]*(weight*c)
                        size += abs(weight*c)
                direct = coefficients(
                    lambda t: residual(shifted(x, t), x, e, order))[order-1]
                require(reconstructed == direct, "共轭换基后取系数")
                require(not M*(size*delta**order) < abs(direct), "相对误差界")
                norms[order-1] = max(norms[order-1], size)
                ntests += 1
    factor = norms[0]*delta+norms[1]*delta**2
    require(factor < 1 and Root() < M, "吸收阈值")
    return dict(step=step, alpha=list(map(str, alpha)), center=str(r),
                diameter=str(delta), multiplier=str(scale), rank=len(rows),
                basis_k=[int(x[0]) for x in basis], checks=ntests,
                M=[str(M.a), str(M.b)], C1=str(norms[0]), C2=str(norms[1]),
                absorption_factor=str(factor))


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    tests = []
    for step in (6, 1):
        for d in (0, 10, 40):
            tests.append(evaluation_test((Q(1, 2), Q(2, 3)), step,
                                         Q(-10**d, 7), Q(1, 2**(12+d)), Q(1, 10**(3*d))))
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="矩阵配方与人造正余项分别核验。未构造同时满足两组条件的长段，未证明无限结论。",
                  convention="M 的数对表示有理部分与根号二系数。",
                  square_identity=gram_examples(), evaluation=tests)
    path = script.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        require(path.read_bytes() == raw, "脚本摘要或计算记录不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
