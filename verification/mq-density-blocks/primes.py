"""核对平方自由块计数、最小素因子分桶与分组。Python 3.10+ 标准库。"""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, factorial, isqrt, prod
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError(label)


def least_factors(n):
    spf = list(range(n+1))
    for p in range(2, isqrt(n)+1):
        if spf[p] == p:
            for j in range(p*p, n+1, p):
                if spf[j] == j:
                    spf[j] = p
    return spf


def exp_thresholds(W):
    # 首个大于 exp(j) 的整数。上下有理界的取整相同时才使用。
    low = sum(Q(1, factorial(i)) for i in range(21))
    high = low+Q(22, 21*factorial(21))
    thresholds = [2]
    while thresholds[-1] <= W:
        j = len(thresholds)
        a, b = low**j, high**j
        check(int(a) == int(b), "指数有理夹逼")
        thresholds.append(int(a)+1)
    return thresholds


def by_number(W, spf, cuts, thresholds):
    counts = Counter()
    obstacles = Counter()
    omega = Counter()
    for w in range(5, W+1, 4):
        p = spf[w]
        x, t = w, 0
        while x > 1:
            q = spf[x]
            x //= q
            if x % q == 0:
                break
            t += 1
        if x != 1:
            continue
        omega[t] += 1
        for y in cuts:
            if p >= y:
                counts[t, y] += 1
        log_floor = bisect_right(thresholds, w)-1
        if p <= log_floor:
            check(sum(1**2 for _ in range(p)) == p and w % p == 0, "单行根式障碍")
            obstacles[t] += 1
    return counts, obstacles, omega


def by_last_prime(W, primes, cuts, thresholds):
    # 按最小的 t-1 枚递归，末枚由乘积和模四条件用二分计数。
    odd = [p for p in primes if p > 2]
    classes = {r: [p for p in odd if p % 4 == r] for r in (1, 3)}
    counts = Counter()
    obstacles = Counter()
    for y in cuts:
        counts[1, y] = len(classes[1])-bisect_right(classes[1], y-1)

    def append(start, d, first, t):
        for i in range(start, len(odd)):
            p = odd[i]
            if p*p*d > W:
                return
            m = d*p
            minimum = first or p
            tail = classes[m % 4]
            last = bisect_right(tail, W//m)
            after = bisect_right(tail, p)
            for y in cuts:
                if minimum >= y:
                    counts[t, y] += last-after
            if minimum < len(thresholds):
                bound = (thresholds[minimum]-1)//m
                obstacles[t] += max(0, last-bisect_right(tail, max(p, bound)))
            append(i+1, m, minimum, t+1)

    append(0, 1, 0, 2)
    return counts, obstacles


def count_blocks(W, spf, primes):
    cuts = [3, 7, 13, 29, 53]
    thresholds = exp_thresholds(W)
    direct, obstacles, omega = by_number(W, spf, cuts, thresholds)
    by_tail, tail_obstacles = by_last_prime(W, primes, cuts, thresholds)
    check(direct == by_tail and obstacles == tail_obstacles, "两种独立计数")
    rows = []
    for t in sorted(omega):
        counts = [direct[t, y] for y in cuts]
        check(counts[0] == omega[t] and counts == sorted(counts, reverse=True), "截断单调")
        check(obstacles[t] <= counts[0]-direct[t, 13], "障碍包含关系")
        rows.append(dict(t=t, counts=counts, min_le_floor_log=obstacles[t]))
    return dict(W=W, cuts=cuts, first_integer_above_exp=thresholds, rows=rows)


def floor_root(n, d):
    a, b = 0, 1 << ((n.bit_length()+d-1)//d)
    while a+1 < b:
        m = (a+b)//2
        if m**d <= n:
            a = m
        else:
            b = m
    check(a**d <= n < (a+1)**d, "整数根取整")
    return a


def bucket_boundaries():
    # s 是小整数替身。测试的是桶上下端取整，不代入未知的绝对常数。
    samples = []
    for s, t in [(1, 1), (3, 2), (5, 3), (8, 4)]:
        d = 20*s
        tested = 0
        jumps = 0
        for j in range((t+2)*d, (t+3)*d):
            y = 1 << j
            q = floor_root(2*y, d)
            check(q >= 2**t and q >= 4, "桶输入界")
            for p in (y, y+1, (3*y)//2, 2*y-1):
                actual = floor_root(p, d)
                check(q >= actual and 2*y <= 2*p, "桶上端覆盖")
                check(2*y <= y*y, "尺度条件的平方")
                jumps += int(q > actual)
                tested += 1
        check(jumps > 0, "取整边界实际出现")
        samples.append(dict(s_model=s, t=t, cases=tested, strict_floor_changes=jumps))
    return samples


def matching_models():
    # 不指定具体坏边，用全部超图穷举证明中使用的期望恒等式。
    rows = []
    for m, t in ((3, 4), (4, 2), (5, 2), (5, 3), (5, 4)):
        edges = list(combinations(range(m), t))
        number = len(edges)
        ids = {edge: i for i, edge in enumerate(edges)}
        partitions = Counter()
        for order in permutations(range(m)):
            mask = sum(1 << ids[tuple(sorted(order[j:j+t]))]
                       for j in range(0, m-t+1, t))
            partitions[mask] += 1
        checks = 0
        for bad in range(1 << number):
            b = bad.bit_count()
            total = 0
            best = m
            for groups, multiplicity in partitions.items():
                lost = m % t + t*(groups & bad).bit_count()
                total += lost*multiplicity
                best = min(best, lost)
            if m >= t:
                check(total*number == factorial(m)*((m % t)*number+t*(m//t)*b),
                      "均匀排列期望")
                check((m*b)**t <= t**t*b*number**t, "分段损失的 t 次幂")
                check(best*number <= t*number+m*b, "存在低损失排列")
            else:
                check(total == m*factorial(m) and best == m, "不足一组")
            checks += 1
        rows.append(dict(m=m, t=t, hypergraphs=checks, partitions=len(partitions)))
    return rows


def local_groups(primes, X=211, L=4, H=2):
    # 玩具排除规则只用于分组的有限核验，不对应主稿中实际的不可用性。
    pool = [p for p in primes if X < p <= L*X and p % 4 == 1]
    bins = [[p for p in pool if i*(L-1)*X < (p-X)*H <= (i+1)*(L-1)*X]
            for i in range(H)]
    check(sum(bins, []) == pool, "区间端点无遗漏")
    rows = []
    for t in (2, 3, 4):
        def bad(group):
            return prod(group) % 307 == 1
        B = sum(bad(group) for group in combinations(pool, t))
        total = comb(len(pool), t)
        check(0 < B*H**(2*t) <= total, "玩具模型的比例条件")
        selected = []
        bounds = []
        exceptions = []
        for batch in bins:
            m = len(batch)
            b = sum(bad(group) for group in combinations(batch, t))
            exceptions.append(b)
            expectation = m % t + Q(t*(m//t)*b, comb(m, t))
            bounds.append(str(expectation))
            for shift in range(m):
                order = batch[shift:]+batch[:shift]
                groups = [order[i:i+t] for i in range(0, m-t+1, t)]
                kept = [g for g in groups if not bad(g)]
                if m-t*len(kept) <= expectation:
                    selected.extend(kept)
                    break
            else:
                raise ValueError("样本中的循环排列未达期望")
        used = sum(selected, [])
        check(len(used) == len(set(used)) and sum(exceptions) <= B, "选块互斥")
        for group in selected:
            w = prod(group)
            check(w % 4 == 1 and not bad(group), "玩具禁表筛选")
            check((H*max(group))**t <= (H+L-1)**t*w, "最大素因子与几何平均")
        rows.append(dict(t=t, total=total, model_bad=B, bad_by_bin=exceptions,
                         expected_loss_by_bin=bounds, groups=selected,
                         unused=sorted(set(pool)-set(used))))
    return dict(X=X, L=L, H=H, population=len(pool), sizes=list(map(len, bins)),
                rule="仅在此模型将乘积模 307 余一视为坏组", results=rows)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    W = 2**18
    spf = least_factors(W)
    primes = [p for p in range(2, W+1) if spf[p] == p]
    source = Path(__file__)
    record = dict(status="PASS", script_sha256=sha256(source.read_bytes()).hexdigest(),
                  scope="有限计数、最小素因子障碍、桶取整及抽象分组。未检验可用性的充分条件或渐近密度。",
                  counts=count_blocks(W, spf, primes), buckets=bucket_boundaries(),
                  matching=matching_models(), model=local_groups(primes))
    raw = (json.dumps(record, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
    target = source.with_suffix(".json")
    if args.check:
        check(target.read_bytes() == raw, "记录或脚本散列不一致")
    else:
        target.write_bytes(raw)
    print(record["status"], record["script_sha256"])


if __name__ == "__main__":
    main()
