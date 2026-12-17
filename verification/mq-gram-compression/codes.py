"""Exact finite examples for gram-coded-sparse.md. Python 3.10+, stdlib."""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def field_height(q, t):
    # ceil(2 log_2 t / log_2(2q/(q+1))) without floating point.
    h = 0
    while (2*q)**h < t*t*(q+1)**h:
        h += 1
    return h


def weight(word):
    return sum(x != 0 for x in word)


def kernels():
    results = []
    for q, h in [(2, 5), (3, 6)]:
        # Dimension one, including the zero matrix.
        total = F(0)
        valid = 0
        for column in product(range(q), repeat=h):
            w = sum(F(1, 2**weight([(a*x) % q for x in column]))
                    for a in range(1, q))
            total += w
            if w <= F(1, q):
                check(any(column), "nonzero kernel on a short-mass map")
                valid += 1
        mean = total / q**h
        check(mean == (q-1)*F(q+1, 2*q)**h < F(1, q), "mean weight")
        results.append(dict(q=q, h=h, matrices=q**h, valid=valid, mean=str(mean)))
    return results


def make_code(q):
    # Test two-dimensional linear maps over the prime fields 2 and 3.
    t = q*q
    h = 10 if q == 2 else field_height(q, t)
    slopes = [(1, u) for u in range(q)] + [(0, 1)]
    rows = [slopes[j % len(slopes)] for j in range(h)]
    code = {v: tuple((a*v[0]+b*v[1]) % q for a, b in rows)
            for v in product(range(q), repeat=2)}
    check(len(set(code.values())) == t, "injectivity")
    mass = sum(F(1, 2**weight(w)) for v, w in code.items() if any(v))
    check(mass <= F(1, t), "weighted code bound")
    return code, mass


def table_position(q, slope, a, u):
    if q == 2:
        return (u, a) if slope else (a, u)
    return ((a+slope*u) % q, u)


def forced(q, word, a, b):
    # Each entry is (table number, first vector index, second vector index).
    tests = []
    for j, c in enumerate(word):
        if not c:
            continue
        if q == 2:
            tests.append((j, b, a))
        else:
            u = (b-a)*pow(c, -1, q) % q
            tests.append((j, u, u))
    return tuple(tests)


def event_set(q, code):
    tests = set()
    for v, w in code.items():
        if not any(v):
            continue
        roles = list(product(range(q), repeat=2)) if q == 2 else [(0, 0), (0, 1)]
        tests.update(forced(q, w, a, b) for a, b in roles)
    return sorted(tests)


def event_probability(q, h, events):
    # Inclusion-exclusion on the union of equality events for two independent
    # bit arrays. Each connected component of an equality graph has one bit.
    width = q*h
    total = F(0)
    for size in range(1, len(events)+1):
        for subset in combinations(events, size):
            parent = list(range(2*width))

            def root(x):
                while parent[x] != x:
                    x = parent[x]
                return x

            rank = 0
            for pattern in subset:
                for j, x, y in pattern:
                    u, v = root(q*j+x), root(width+q*j+y)
                    if u != v:
                        parent[u] = v
                        rank += 1
            total += F((-1)**(size-1), 2**rank)
    return total


def patterns(q):
    code, mass = make_code(q)
    h = len(next(iter(code.values())))
    cells = list(product(range(q), repeat=2))
    events = event_set(q, code)
    ntests = 0
    for slope in range(q):
        image = {table_position(q, slope, a, u) for a, u in cells}
        check(image == set(cells), "permutation of table cells")
    for c, d in product(code, repeat=2):
        if c == d:
            continue
        diff = tuple((x-y) % q for x, y in zip(c, d))
        for a, b in cells:
            tests = forced(q, code[diff], a, b)
            check(tests in events, "normalization of the slot difference")
            check(len(tests) == weight(code[diff]) > 0, "word support")
            for j, x, y in tests:
                first = table_position(q, code[c][j], a, x)
                second = table_position(q, code[d][j], b, y)
                check(first == second, "two slots must meet")
                ntests += 1
    prob = event_probability(q, h, events)
    eta = 4 if q == 2 else 2
    check(0 < prob <= eta*mass <= F(eta, len(code)), "support probability")
    return dict(q=q, h=h, t=len(code), mass=str(mass), patterns=len(events),
                equality_checks=ntests, exact_union=str(prob),
                union_bound=str(eta*mass))


def small_moments():
    # k=1, h=5, code column consisting of ones. The first two rows use the
    # same low block and the third uses a different one. The general
    # estimates (5)-(6) permit tau=2/3 without imposing Mt^2 <= m/b.
    M, t, N, tau = 32, 2, 3, F(2, 3)
    total = sum_u = sum_d = sum_squares = 0
    for x, y in product(range(M), repeat=2):
        for types in product(range(t), repeat=N):
            cells = Counter(zip((x, x, y), types))
            u = sum(max(cells[z, c] for c in range(t)) for z in {x, y})
            sum_u += u
            sum_d += 2+2*(x == y)
            sum_squares += sum(n*n for n in cells.values())
            total += 1
    variance = F(sum_squares, total)-F(N*N, M*t)
    avg_u = F(sum_u, total)
    avg_d = F(sum_d, total)
    check(variance <= N+tau*N*N/t, "shared-block variance")
    check((avg_u-F(N, t))**2 <= M*variance, "bucket maximum")
    check(avg_d == 2+F(2, M), "conditional coloring must not be used")
    return dict(assignments=total, mean_groups=str(avg_u), mean_support=str(avg_d),
                centered_second_moment=str(variance))


def gram(rows, coeffs=None):
    n = len(rows[0])
    if coeffs is None:
        coeffs = [1]*len(rows)
    check(len(coeffs) == len(rows), "one coefficient per row")
    return [[sum(a*x[i]*x[j] for a, x in zip(coeffs, rows)) for j in range(n)]
            for i in range(n)]


def tree(q):
    # Repeated groups and orthogonal signs give prescribed cancellations.
    # Labels here are local slot indices, not a sample of high/low frequencies.
    code, _ = make_code(q)
    t = len(code)
    groups = 1 << (t-1).bit_length()
    width = q*t
    original = [[(1+(i+j) % 3) * (-1)**j if j//q == i else 0
                 for j in range(width)] for i in range(t)]
    target = gram(original, [groups]*t)
    forests = []
    for g in range(groups):
        forests.append([[(-1)**((g & j).bit_count())*a for a in x]
                        for j, x in enumerate(original)])
    sizes = [groups*t]
    while len(forests[0]) > 1:
        for g, level in enumerate(forests):
            out = []
            for i in range(0, len(level), 2):
                if i+1 < len(level):
                    out.append([x+y for x, y in zip(level[i], level[i+1])])
                else:
                    out.append(level[i])
            forests[g] = out
        new_rows = [x for forest in forests for x in forest]
        check(gram(new_rows) == target, "Gram equality through the tree")
        sizes.append(len(new_rows))
    check(len(sizes) == (t-1).bit_length()+1, "tree depth")
    return dict(q=q, slots=width, groups=groups, row_counts=sizes)

def multiply(a, b):
    check(len(a[0]) == len(b), "matrix dimensions")
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def four_squares(n):
    if n > 0 and n % 4 == 0:
        return [2*x for x in four_squares(n//4)]
    for a in range(isqrt(n), -1, -1):
        rem = n-a*a
        for b in range(isqrt(rem), -1, -1):
            for c in range(isqrt(rem-b*b), -1, -1):
                d = isqrt(rem-b*b-c*c)
                if a*a+b*b+c*c+d*d == n:
                    return [v for v in (a, b, c, d) if v]
    raise ArithmeticError("no four-square expansion")


def scale_rows(rows, multiplicities):
    return [[v*x for x in row]
            for row, n in zip(rows, multiplicities) for v in four_squares(n)]


def split_example():
    m = 4
    levels = (2*m-1).bit_length()
    S = 8*levels*levels
    threshold = 4096*(S+4)*m**3
    # Non-saturated lattice; no two of these three coefficient rows form
    # a basis. The left inverse certifies the exact row lattice.
    basis = [[2, 0, 2, 0], [0, 3, 0, 3]]
    u = [[2, 0], [0, 3], [1, 1]]
    left = [[-1, -1, 3], [1, 1, -2]]
    check(multiply(left, u) == [[1, 0], [0, 1]], "integral left inverse")
    large = multiply(u, basis)
    check(multiply(left, large) == basis, "actual row lattice")
    weights = [threshold, threshold+1, threshold+2]
    low = [[1, 0, 0, -2], [0, -1, 1, 0]]
    low_weights = [threshold-1, 1]
    p = gram(u, weights)
    a, d, b = p[0][0]-threshold, p[1][1]-threshold, p[0][1]
    check(a > 0 and a*d > b*b, "positive definite difference in this example")
    # A direct small representation by the four-square identity suffices
    # to check the interface. This does not test a universal theorem.
    H = scale_rows(u, weights)
    check(gram(H) == p and len(H) <= 2*(S+4), "example large part")
    low_rows = scale_rows(low, low_weights)
    check(max(sum(abs(v) for v in x)**2 for x in low_rows) < 9*threshold,
          "low weights below threshold")
    combined = multiply(H, basis)+low_rows
    check(gram(combined) == gram(large+low, weights+low_weights), "recombination")
    return dict(m=m, rank=2, threshold=threshold, coefficient_gram=p,
                original_row_count=sum(weights+low_weights), high_rows=len(H),
                low_rows=len(low_rows), final_row_count=len(combined))


def bounds():
    comparisons = 0
    for k in range(1, 9):
        for q in [None, 2, 3, 5, 7, 11]:
            if q is not None and q < k:
                continue
            for level in range(1, 5):
                if q is None:
                    t, h, eta = 2**level, 5*level, k*k
                    M = 2**(h*k*k)
                    check(4**h >= t*t*3**h, "binary mean")
                else:
                    t, eta = q**level, 2
                    h = field_height(q, t)
                    check((2*q)**(h-1) < t*t*(q+1)**(h-1), "height rounding")
                    M = 2**(h*q*q)
                boundary = M*t*t
                for s in [boundary, boundary+1, k*k*boundary, 2*k*k*boundary]:
                    coefficient = F(2*k*k*M*t*t+t, s)+eta
                    check(coefficient <= 5*k*k, "support bound")
                    if q is not None and k*k*boundary <= s:
                        check(coefficient <= 5, "sharper support bound")
                    comparisons += 1
    return comparisons


def build():
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "one_dimensional_average": kernels(),
        "code_tests": [patterns(q) for q in (2, 3)],
        "moments": small_moments(),
        "trees": [tree(q) for q in (2, 3)],
        "weight_split": split_example(),
        "parameter_cases": bounds(),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    raw = (json.dumps(build(), ensure_ascii=False, indent=2, sort_keys=True)+"\n").encode("utf-8")
    out = Path(__file__).with_suffix(".json")
    if args.check:
        check(out.read_bytes() == raw, "record differs")
    else:
        out.write_bytes(raw)
    print("PASS")


if __name__ == "__main__":
    main()
