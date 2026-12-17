"""子域坐标、区间选取、整元格及合并公式的有限复算。Python 3.10+。"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, gcd, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def rank(rows):
    pivots = {}
    for raw in rows:
        v = raw
        while v:
            i = v.bit_length()-1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def words(rows):
    out = [0]
    for row in rows:
        out += [v ^ row for v in out]
    return out


def all_spaces(n):
    # 每个子空间保留一组基，以全部字构成的不可变集合去重。
    spaces = {frozenset([0]): ()}
    for x in range(1, 1 << n):
        for space, rows in list(spaces.items()):
            if x not in space:
                new = space.union(v ^ x for v in space)
                spaces.setdefault(new, rows+(x,))
    return spaces


def subspace_counts(n):
    # 二元高斯二项式，用独立有序向量组的数目相除。
    return [prod(2**n-2**j for j in range(d)) //
            prod(2**d-2**j for j in range(d)) for d in range(n+1)]


def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def radicands():
    pairs = [(5, 13), (17, 29), (37, 41), (53, 61), (73, 89), (97, 101)]
    ps = [p for pair in pairs for p in pair]
    check(len(ps) == len(set(ps)) and all(prime(p) and p % 4 == 1 for p in ps),
          "模四余一、不交")
    blocks = [p*q for p, q in pairs]
    return blocks, [prod(b for i, b in enumerate(blocks) if v >> i & 1)
                    for v in range(1 << len(blocks))]


def trace_lattices(rows, space, b):
    # 根式基的迹行列式与乘积半整基组的三角换基行列式。
    D = 1 << len(rows)
    support = 0
    for w in rows:
        support |= w
    original = D**D*prod(b[v] for v in space)
    expected = b[support]**(D//2)
    check(original == D**D*expected, "每个活动指标出现一半")
    order = words(rows)
    check(len(order) == D and set(order) == space, "独立生成字")
    numer = 1
    power = 0
    for mask, v in enumerate(order):
        raw = prod(b[w] for j, w in enumerate(rows) if mask >> j & 1)
        c = isqrt(raw//b[v])
        check(c*c*b[v] == raw and c % 2 == 1, "三角对角元的奇分子")
        numer *= c
        power += mask.bit_count()
    check(2*power == len(rows)*D, "二进指数")
    second, remainder = divmod(original*numer**2, 1 << (2*power))
    check(remainder == 0 and second % 2 == 1, "第二组格行列式为奇数")
    check(gcd(original, second) == expected, "两格行列式的最大公因数")
    return numer > 1


def intervals(n):
    # 半开区间 [l,r) 对应文稿中从 1 起算的闭区间 [l+1,r]。
    return [(l, r, (1 << r)-(1 << l)) for r in range(1, n+1) for l in range(r)]


def interval_families(table, start=0):
    yield 0, 0
    for i, (l, r, _) in enumerate(table):
        if l >= start:
            for mask, length in interval_families(table, r):
                yield (1 << i) | mask, length+1


def disjoint_word_count(space, n):
    @lru_cache(None)
    def pack(allowed):
        if not allowed:
            return 0
        first = allowed & -allowed
        best = pack(allowed ^ first)
        for w in space:
            if w & first and not w & ~allowed:
                best = max(best, 1+pack(allowed ^ w))
        return best
    return pack((1 << n)-1)


def interval_check(rows, space, table, families, n):
    marked = 0
    last_end = greedy = 0
    dp = [0]*(n+1)
    for index, (left, right, mask) in enumerate(table):
        restricted = sum(not (v & ~mask) for v in space)
        added = rank(rows+tuple(1 << i for i in range(left, right)))-len(rows)
        local = right-left-added
        check(1 << local == restricted, "相对次数公式")
        check(local == len(rows)-rank(w & ~mask for w in rows), "投影核")
        dp[right] = max(dp[right], dp[right-1], dp[left]+int(bool(local)))
        if local:
            marked |= 1 << index
            if left >= last_end:
                last_end = right
                greedy += 1
        if left+1 == right:
            prefix = (1 << right)-1
            missing = rank(rows+tuple(1 << i for i in range(right)))-len(rows)
            pref_count = sum(not (v & ~prefix) for v in space)
            check(pref_count == 1 << (right-missing), "前缀秩")
            check(right//(missing+1) <= greedy == dp[right] <= right-missing,
                  "前缀分段下界与动态规划")
    brute = max(size for mask, size in families if not mask & ~marked)
    packing = disjoint_word_count(space, n)
    check(brute == greedy == dp[n] and greedy <= packing <= len(rows),
          "逐族枚举、最早结尾与不交支撑")
    return greedy, packing


def space_tests():
    blocks, b = radicands()
    n = len(blocks)
    spaces = all_spaces(n)
    table = intervals(n)
    families = list(interval_families(table))
    dimensions, results = Counter(), Counter()
    nontrivial = 0
    for space, rows in spaces.items():
        d = len(rows)
        check(rank(rows) == d, "所取基的秩")
        dimensions[d] += 1
        nontrivial += int(trace_lattices(rows, space, b))
        m, packing = interval_check(rows, space, table, families, n)
        results[d, m, packing] += 1
    histogram = [dimensions[d] for d in range(n+1)]
    check(histogram == subspace_counts(n), "子空间已穷尽")
    crossing = (0b001001, 0b010010, 0b100100)
    check(interval_check(crossing, words(crossing), table, families, n) == (1, 3),
          "支撑不交但区间交叉的实例")
    return dict(blocks=blocks, dimension=n, by_rank=histogram, spaces=len(spaces),
                interval_families=len(families), intervals_tested=len(spaces)*len(table),
                nontrivial_odd_numerators=nontrivial,
                rank_interval_disjoint_frequency=[[*key, value]
                                                   for key, value in sorted(results.items())])


def code_examples():
    # 有限示例直接取布尔低次单项式，不依赖随机搜索。
    results = []
    for j in range(3, 7):
        m = 1 << j
        monomials = sorted(range(m), key=lambda mask: (mask.bit_count(), mask))[:m//4]
        rows = [sum(1 << x for x in range(m) if x & a == a) for a in monomials]
        check(rank(rows) == m//4, "样本码的维数")
        nonzero = words(rows)[1:]
        distance = min(v.bit_count() for v in nonzero)
        check(8*distance > m and m//distance <= 7, "非零码字重量")
        check(5**m < 4**m*2**(m//2), "随机码的期望上界")
        check(2**(m//4)*sum(comb(m, i) for i in range(m//8+1)) < 2**m,
              "有限二项式尾")
        end = count = 0
        for v in sorted(nonzero, key=int.bit_length):
            if v >> end << end == v:
                count += 1
                end = v.bit_length()
        check(count <= m//distance, "局部区间数")
        results.append(dict(m=m, dimension=m//4, minimum_weight=distance,
                            nonzero=len(nonzero), intervals=count, disjoint_bound=m//distance))
    return results


def shear():
    p, q = 1009, 1013
    check(prime(p) and prime(q) and p % 4 == q % 4 == 1, "系数模型")
    w = p*q
    tested = vanishing = 0
    for N, a in product((1, 2), (2, 3)):
        bound = N*(1+a*(2*N+1))**2
        check(bound < p and bound <= 16*(2*a)**2*N**3, "输入界")
        shifts = [j*(2*N+1) for j in range(1, a+1)]
        for n in (1, 3, 1009):
            check(n*n < w and (w-n*n) % 4 == 0, "平移奇偶性")
            for j, k in combinations(shifts, 2):
                check((n+2*k)**2 < 9*w and k*k < w, "乘子界")
                for A, B, C, D in product(range(-2*N, 2*N+1), repeat=4):
                    # 差值的四倍，先用 1,√w 展开，再与 1,z 比较。
                    r = 4*A+2*(2*j+n)*B+2*(2*k+n)*C+((2*j+n)*(2*k+n)+w)*D
                    s = 2*B+2*C+(2*j+2*k+2*n)*D
                    move = B+C+(n+j+k)*D
                    fixed = A+j*B+k*C+(j*k+(w-n*n)//4)*D
                    check(s == 2*move and r == 4*fixed+2*n*move, "交叉项展开")
                    if r == s == 0:
                        check(A == B == C == D == 0, "格拉姆差恢复")
                        vanishing += 1
                    tested += 1
    return dict(w=w, comparisons=tested, zero_cases=vanishing,
                note="仅核对移列公式及有界整数改变量，不断言样本块满足单点假设。")


def height_model():
    # 把所有对数换为二进。假设 log Q_i >= 2^i，log b_i <= 8*2^i。
    results = []
    for d, extra in product((1, 2, 4, 8, 32, 128), (0, 2, 5)):
        height = 1 << (2*d)
        left = 2*d+6
        for step in range(d):
            right = left+extra
            check((1 << left) >= 4+2*d+3*height, "新一轮输入界")
            height += 4+8*((1 << (right+1))-(1 << left))
            check(height < (32 << right), "几何级数上界")
            left = right+7
        check(right <= (extra+9)*(d+1), "终点线性界")
        results.append(dict(d=d, width=extra+1, last_index=right,
                            log2_norm_bound_bit_length=height.bit_length()))
    return results


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = Path(__file__)
    report = dict(status="PASS", script_sha256=sha256(source.read_bytes()).hexdigest(),
                  scope="有限二元空间、整元格的判别式、交叉项和高度递推。未验证单点假设或渐近结论。",
                  spaces=space_tests(), codes=code_examples(), shear=shear(), heights=height_model())
    raw = (json.dumps(report, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    path = source.with_suffix(".json")
    if args.check:
        check(path.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        path.write_bytes(raw)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
