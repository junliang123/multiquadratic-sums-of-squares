"""双剪切合并的精确有限核验。Python 3.10+ 标准库。"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def local_types():
    # 以半步为单位，列出 W 处赋值下界。S 也取 W 的真非平凡因子。
    count = 0
    for W in (3, 15, 105):
        for S in range(1, W+1):
            if W % S:
                continue
            for p in (3, 5, 7):
                if W % p:
                    continue
                x, z = -int(S % p == 0), -int((W//S) % p == 0)
                rad = 1+2*x
                d = min(z, 2+x)
                y = min(x, rad+d)
                a = x-rad
                r = min(x, rad+a)
                check(y == x and d == a == z and r == x and min(a, 2+r) == z,
                      "W 处的两种型变换")
                count += 1
    return count


def horizontal():
    # L 把 (0,h) 送至 (h,0)。T/g 是满足格同余的最小正 h。
    tested = noncoprime = triples = 0
    for T in (3, 5, 9, 15, 21, 35, 45, 105, 143, 385, 1155):
        for W in (1, 5, 7):
            for b in (1, 9, 25, 105):
                ns = [b+2*k*W for k in range(12)]  # 各自表示 2n
                gs = [gcd(t, T) for t in ns]
                for t, g in zip(ns, gs):
                    h = next(v for v in range(1, T+1) if (t*v) % T == 0)
                    check(h*g == T and Q(h*h, T) == Q(T, g*g), "水平长度")
                    tested += 1
                    noncoprime += int(g != 1)
                for idx in combinations(range(len(ns)), 3):
                    bound = T*prod(abs(ns[i]-ns[j]) for i, j in combinations(idx, 2))
                    check(prod(gs[i] for i in idx) <= bound, "三个平移的公因子积")
                    triples += 1
    return dict(lengths=tested, noncoprime=noncoprime, triples=triples)


def merge(W):
    # W=1 时把形式根直接替为 1。其他例中 W 是平方自由数。
    @dataclass(frozen=True)
    class R:
        a: Q = Q(0)
        b: Q = Q(0)

        def __post_init__(self):
            object.__setattr__(self, "a", Q(self.a+self.b if W == 1 else self.a))
            object.__setattr__(self, "b", Q(0 if W == 1 else self.b))

        def __add__(self, other):
            x = cast(other)
            return R(self.a+x.a, self.b+x.b)

        __radd__ = __add__

        def __neg__(self):
            return R(-self.a, -self.b)

        def __sub__(self, other):
            return self+(-cast(other))

        def __mul__(self, other):
            x = cast(other)
            return R(self.a*x.a+W*self.b*x.b, self.a*x.b+self.b*x.a)

        __rmul__ = __mul__

        def integral(self):
            return self.a.denominator == self.b.denominator == 1

    def cast(x):
        return x if isinstance(x, R) else R(x)

    def dot(x, y):
        return sum(r*s for r, s in zip(x, y))

    # 构造大平方自由标签，只测试代数关系及误差界。
    a = 13*17
    primes = [p for p in range(101, 301) if all(p % j for j in range(2, isqrt(p)+1))]
    J = prod(primes)
    if J*a*W % 4 != 1:
        J *= 19
    w = a*J
    check(w*W % 4 == 1 and gcd(w, W) == 1, "二进条件")
    N = 16
    tmax = 3*W
    N2 = N*(1+tmax)**2
    root = R(0, 1)
    choices = [((1, -1), (2, 1)), ((-1, 2), (0, 1)),
               ((0, 0), (1, -2)), ((1, 0), (0, 0))]

    def column(S, t, index, pair):
        Sp = W//S
        # n 位于 z_+/2 上方，距离介于 W*offset 与 W*(offset+1) 之间。
        offset = 10*N2+index*(10*N2+2)
        m = isqrt(w*W)//(S*W)
        n = Q(W*(m+1+m % 2+2*offset), 2)
        z2 = Q(w*W, S*S)
        check(4*(n-W*(offset+1))**2 < z2 < 4*(n-W*offset)**2, "偏移区间")
        E = 1+W*(offset+1)*(1+t)
        # z_+ > 1，用 E 代替 E/z_+ 再平方。
        check((4*N*E*(1+t+E))**2*a*W < J, "整元误差小于一")
        x = [R(v) if S == 1 else Q(v, S)*root for v in pair[0]]
        z = [R(v) if Sp == 1 else Q(v, Sp)*root for v in pair[1]]
        check(all((S*c*c).integral() for c in x) and all((Sp*c*c).integral() for c in z),
              "输入型")
        d = [b+t*c for b, c in zip(z, x)]
        check(max(dot(x, x).a, dot(z, z).a) <= N, "输入列界")
        # Y = u + sqrt(w) v，tau 翻转 sqrt(w)。
        u = [c+n*b for c, b in zip(x, d)]
        v = [root*Q(1, 2*S)*b for b in d]
        # sqrt(S) Y 的相对迹和范数整，直接检查包含二处。
        sqrt_s = R(1) if S == 1 else root
        for r, h in zip(u, v):
            check((2*sqrt_s*r).integral() and (S*(r*r-w*h*h)).integral(), "输出型")
        recovered = [2*S*Q(1, W)*root*h for h in v]
        r0 = [c-n*b for c, b in zip(u, recovered)]
        zp = [b-t*c for b, c in zip(recovered, r0)]
        check((r0, recovered, zp) == (x, d, z), "逆剪切")
        for r, h, b in zip(r0, recovered, zp):
            check((h, -r) == (b+(-t)*(-r), -r), "LU 与负步长")
        return n, x, d, u, v

    columns = {(S, i): [column(S, t, i, pair)
                         for t in (W, 2*W, 3*W) for pair in choices]
               for S in sorted({1, W}) for i in (0, 1)}
    cross = different = 0
    for S, Qs in combinations_with_replacement(sorted({1, W}), 2):
        rho = Q(S, Qs)
        for left, right in product(columns[S, 0], columns[Qs, 1]):
            n, x, d, u, v = left
            p, y, h, r, s = right
            check(p+rho*n > 4*W*N2 and p-rho*n > 8*W*N2, "两系数间隔")
            a0, b0, c0, d0 = dot(x, y), dot(d, y), dot(x, h), dot(d, h)
            check(all((W*e).integral() for e in (a0, b0, c0, d0)), "混合内积分母")
            even = dot(u, r)+w*dot(v, s)
            odd = dot(u, s)+dot(v, r)
            expected = a0+n*b0+p*c0+(n*p+Q(w*W, 4*S*Qs))*d0
            check(even == expected, "不变部分")
            linear = b0+rho*c0+(p+rho*n)*d0
            check(odd == root*Q(1, 2*S)*linear, "反不变部分")
            check(even-n*linear == a0+(p-rho*n)*c0+(Q(w*W, 4*S*Qs)-rho*n*n)*d0,
                  "消去第一个混合项")
            cross += 1
            different += int(S != Qs)
    return dict(W=W, a=a, J=J, N=N, N2=N2, columns=sum(map(len, columns.values())),
                mixed=cross, mixed_different_types=different)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="有限赋值表、水平格、合并列与混合内积恒等式。未枚举竞争表示或证明无限族。",
                  valuations=local_types(), horizontal=horizontal(),
                  cases=[merge(W) for W in (1, 3, 5, 15)])
    path = script.with_suffix(".json")
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
