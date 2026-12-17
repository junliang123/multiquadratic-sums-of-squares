"""Exact finite checks for the decoding audit, Python 3.10+ standard library.

Run with --check to recompute and compare the adjacent JSON byte for byte.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, factorial
from pathlib import Path


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def margins():
    def exp_lower(x):
        return sum(x**i/factorial(i) for i in range(23))

    # Positive partial sums give lower bounds. The tail starting at 1/6!
    # has successive ratios at most 1/7.
    check(exp_lower(F(5299, 1000)) > 200, "log 200")
    check(exp_lower(F(7, 10)) > 2, "log 2")
    check(sum(F(1, factorial(i)) for i in range(6))+F(7, 6*factorial(6)) < F(11, 4), "e")
    short = F(199, 100)-F(5299, 100000)
    wide = F(2**16, 100)-2*(F(11, 4)-1)
    log_rho = 4*F(7, 10)-10**7
    collision = 3+(23*F(7, 10)+1+log_rho)/6400
    dense_zh = 100+F(7, 20)+log_rho/40
    dense_en = 100+F(7, 400)+(F(1, 40)-F(1, 128))*log_rho
    check(short > F(1937, 1000) and wide > 650, "tail exponents")
    check(max(collision, dense_zh, dense_en) < 0, "union bound margins")
    for k in range(64, 6401, 64):
        d = k//64
        b = comb(k, 2)-F(7*k//8+3, 2)*(17*k//16)-k*k//128
        check(b == F(7*k*k, 256)-F(67*k, 32), "missing pair deduction")
        check((b >= F(k*k, 40)) == (k >= 896), "threshold at multiples of 64")
        check(k*d//2 == k*k//128 and k-2 > 4*d, "loss and signed vote margin")
        check(7*k//8-1-d > k//2 > k//8+d, "support threshold")
    return {"short_decay_lower": str(short), "wide_decay_lower": str(wide),
            "log_union_coefficient_upper": {"repeat": str(collision),
                                            "dense_zh": str(dense_zh), "dense_en": str(dense_en)},
            "k_multiples_of_64": [64, 6400], "first_ZH_sufficient_multiple": 896}


def witnesses():
    cases = assignments = 0
    for d in range(1, 7):
        for l in range(1, 5):
            # l is the number of OTHER rows in this test.
            choices = Counter(len(set(f)) for f in product(range(l), repeat=d))
            assignments += sum(choices.values())
            for p in (F(1, 2), F(1, 5), F(2, 17), F(1, 31)):
                # Condition on the number of rows containing the fixed vertex.
                exact = sum(comb(l, j)*p**j*(1-p)**(l-j)*(1-(1-p)**j)**d
                            for j in range(l+1))
                union = sum(count*p**(a+d) for a, count in choices.items())
                reps = sum(comb(d, a)*l**a*d**(d-a)*p**(d+a) for a in range(1, d+1))
                check(exact <= union <= reps <= (l*p*p+d*p)**d, "repeated witness")
                if d == 2 and l == 1:
                    check(exact == p**3 > p**4, "two incident pairs may use one row")
                cases += 1
    return {"choices_enumerated": assignments, "exact_probability_comparisons": cases}


def parity():
    comparisons = 0
    m = 7
    for p in (F(1, 8), F(1, 10), F(1, 16)):
        probabilities = [p**v.bit_count()*(1-p)**(m-v.bit_count()) for v in range(1 << m)]
        for vector in range(1, 1 << m):
            h = vector.bit_count()
            prob = sum(a for v, a in enumerate(probabilities) if (v & vector).bit_count() % 2)
            check(prob == (1-(1-2*p)**h)/2, "binary parity")
            if 2*p*h <= 1:
                check(prob >= p*h/2, "linear parity range")
            else:
                check(prob > F(1, 4), "constant parity range")
            comparisons += 1
    return {"width": m, "nonzero_vector_probability_checks": comparisons}


def dense_lists():
    # Four independent unconditioned rows on four vertices at p=1/8.
    # An outcome with u nonzero incidences has numerator 7**(16-u).
    pairs = [sum(1 << v for v in uv) for uv in combinations(range(4), 2)]
    cover = [sum(1 << j for j, a in enumerate(pairs) if a & s == a) for s in range(16)]
    totals, lists = Counter(), set()
    full = repeated = 0
    for supports in product(range(16), repeat=4):
        large = tuple(s for s in supports if s.bit_count() >= 3)
        lists.add(large)
        repeated += int(len(set(large)) < len(large))
        used = outside = 0
        for s in supports:
            if s.bit_count() >= 3:
                used |= cover[s]
            else:
                outside |= cover[s]
        outside &= ~used
        num = 7**(16-sum(s.bit_count() for s in supports))
        full += num
        b = outside
        while True:
            totals[large, b] += num
            if not b:
                break
            b = (b-1) & outside
    check(full == 8**16 and repeated, "complete law and multiplicities")
    histogram = Counter(sum(s.bit_count()-2 for s in seq) for seq in lists)
    for gamma, count in histogram.items():
        check(count <= 2**gamma*4**(3*gamma), "ordered table count")
    for (seq, b), num in totals.items():
        a, b = len(seq), b.bit_count()
        gamma = sum(s.bit_count()-2 for s in seq)
        check(a+b <= 4, "distinct residual witnesses")
        required = gamma+2*(a+b)
        check(num <= 4**(a+b)*8**(16-required), "table event probability")
    # Omitting an intersection would incorrectly allow a p^4 bound on a
    # single row containing pairs 01 and 02. Its true probability is p^3.
    check(sum(7**(4-s.bit_count()) for s in range(16) if s & 7 == 7) == 8 > 1,
          "incomplete list negative control")
    return {"outcomes": 16**4, "ordered_lists": len(lists), "events_checked": len(totals),
            "outcomes_with_repeated_large_intersections": repeated,
            "incomplete_list_actual_and_false_bound": ["1/512", "1/4096"]}


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def bitset(indices):
    return sum(1 << v for v in indices)


def rank(rows):
    pivots = {}
    for r in rows:
        while r:
            j = r.bit_length()-1
            if j not in pivots:
                pivots[j] = r
                break
            r ^= pivots[j]
    return len(pivots)


def signed_row(m, support, neg=()):
    support, neg = set(support), set(neg)
    check(neg <= support, "sign support")
    return tuple(0 if i not in support else (-1 if i in neg else 1) for i in range(m))


def canonical(v):
    return v if next(x for x in v if x) > 0 else tuple(-x for x in v)


def all_cores(m, k):
    full = (1 << m)-1
    for missing in combinations(range(m), m-k):
        yield full ^ bitset(missing), 1


def orbit_cores(k):
    # Two k-cliques sharing {0,1}. H0 and the observed graph are invariant
    # under permutations within the shared, left-only and right-only parts.
    for c in range(3):
        for a in range(k-1):
            b = k-c-a
            if 0 <= b <= k-2:
                yield (bitset(range(c)) | bitset(range(2, 2+a)) | bitset(range(k, k+b)),
                       comb(2, c)*comb(k-2, a)*comb(k-2, b))


def decode(rows, k, grouped=False):
    m, d = len(rows[0]), k//64
    supports = [bitset(j for j, a in enumerate(r) if a) for r in rows]
    check(k % 64 == 0 and all(0 < s.bit_count() <= 65536*k for s in supports), "width")
    counts = [[0]*m for _ in range(m)]
    G = [[0]*m for _ in range(m)]
    short = 0
    for s, r in zip(supports, rows):
        if s.bit_count() < k:
            check(not short & s, "short overlap")
            short |= s
        idx = list(bits(s))
        for u in idx:
            for v in idx:
                counts[u][v] += 1
                G[u][v] += r[u]*r[v]
    H = [bitset(v for v in range(m) if v != u and counts[u][v]) for u in range(m)]
    graph = [bitset(v for v in range(m) if v != u and G[u][v]) for u in range(m)]
    again = [bitset(v for v in range(m) if v != u and counts[u][v] > 1) for u in range(m)]
    check(all(counts[u][v] <= k for u, v in combinations(range(m), 2)), "pair count")
    max_loss = max(((again[v] if (s >> v) & 1 else H[v]) & s).bit_count()
                   for s in supports for v in range(m))
    check(max_loss < d, "local repeated coverage")
    if grouped:
        for u, v in combinations(range(m), 2):
            common = v < k or u < 2 or u >= k
            check(bool(counts[u][v]) == common and
                  bool(G[u][v]) == (common and (u, v) != (0, 1)), "orbit symmetry")
    kept = set()
    representatives = total = dense = discarded = 0
    for B, mult in (orbit_cores(k) if grouped else all_cores(m, k)):
        representatives += 1
        total += mult
        vertices = list(bits(B))
        check(len(vertices) == k, "core size")
        def missing(net):
            return (k*(k-1)-sum((net[u] & B).bit_count() for u in vertices))//2
        if missing(H) <= k*k//128:
            check(max((B & s).bit_count() for s in supports) > 7*k//8, "dense condition")
        if missing(graph) > k*k//128:
            continue
        dense += mult
        recovered = bitset(i for i, nb in enumerate(graph) if (nb & B).bit_count() > k//2)
        check(recovered in supports, "support filtering")
        if recovered.bit_count() >= k:
            kept.add(recovered)
        else:
            discarded += mult
    check(total == comb(m, k), "all cores represented")
    check(kept == {s for s in supports if s.bit_count() >= k}, "long supports exact")
    # Only the off-diagonal entries are read up to the final singleton step.
    decoded, votes = [], 0
    for s in sorted(kept):
        idx = list(bits(s))
        row = [0]*m
        row[idx[0]] = 1
        for u, v in combinations(idx, 2):
            tally = Counter(G[u][w]*G[v][w] for w in idx if w != u and w != v)
            val, count = tally.most_common(1)[0]
            check(2*count > len(idx)-2 and abs(val) == 1, "strict sign majority")
            if u == idx[0]:
                row[v] = val
            check(row[u]*row[v] == val, "relative signs")
            votes += 1
        decoded.append(tuple(row))
    for r in decoded:
        for i, j in combinations(range(m), 2):
            G[i][j] -= r[i]*r[j]
            G[j][i] = G[i][j]
    active = set(range(m))
    while active:
        u = min(active)
        block = {u} | {v for v in range(m) if v != u and G[u][v]}
        check(block <= active, "disjoint residual components")
        active -= block
        if len(block) == 1:
            continue
        r = tuple(1 if v == u else G[u][v] for v in range(m))
        check(all(G[v][w] == r[v]*r[w] for v in block for w in range(m) if v != w),
              "residual clique signs")
        decoded.append(r)
    singles = 0
    for u in range(m):
        bit = G[u][u]-sum(r[u]**2 for r in decoded)
        check(bit in (0, 1), "singleton ambiguity")
        if bit:
            singles += 1
            decoded.append(signed_row(m, [u]))
    check(sorted(decoded) == sorted(map(canonical, rows)), "complete signed recovery")
    return {"m": m, "k": k, "d": d, "rank_mod_2": rank(supports), "max_local": max_loss,
            "core_representatives": representatives, "represented_k_sets": total,
            "dense": dense, "pointing_to_short_row": discarded, "long_supports": len(kept),
            "canceled_edges": sum((x ^ y).bit_count() for x, y in zip(H, graph))//2,
            "majority_comparisons": votes, "singletons": singles}


def examples():
    m = 194
    sample = [signed_row(m, range(193))]
    sample += [signed_row(m, [j, j+1], [j] if j % 4 == 0 else []) for j in range(0, 192, 2)]
    sample += [signed_row(m, [192]), signed_row(m, [193])]
    a = decode(sample, 192)
    b = decode([signed_row(129, range(127), [0, 5]), signed_row(129, [127, 128])], 128)
    c = decode([signed_row(382, range(192), [0, 3, 5, 7]),
                signed_row(382, [0, 1, *range(192, 382)], [197])], 192, grouped=True)
    check(a["canceled_edges"] == 48 and b["pointing_to_short_row"] > 0 and
          c["canceled_edges"] == 1, "targeted cases")
    singles = [signed_row(129, [v]) for v in range(129)]
    long = signed_row(129, range(128), [0, 5])
    d = decode(singles+[long], 128)
    e = decode(singles[1:]+[long], 128)
    check(d["rank_mod_2"] == e["rank_mod_2"] == 129, "both diagonal choices full rank")
    # All 130 possible last rows are equally frequent under permutation.
    supp = [1 << i for i in range(129)]+[(1 << 128)-1]
    ranks = Counter(rank(supp[:j]+supp[j+1:]) for j in range(len(supp)))
    check(ranks == {128: 1, 129: 129}, "first 129 rows is not an invariant event")
    return {"long_short_cancellation": a, "short_false_candidate": b,
            "two_long_orbit_check": c, "singleton_choices": [d, e],
            "rank_after_omitting_one_row": dict(sorted(ranks.items()))}


def poisson_orbits():
    # A toy event with m=k=3, d=2, no missing pairs allowed. The constants
    # are replaced here ONLY to exhaust every ordered signed preimage.
    x = F(3, 8)
    m = 3
    A, p = ((1+2*x)**m-1)/2, 2*x/(1+2*x)
    rows = [r for r in product((-1, 0, 1), repeat=m) if any(r)]
    sup = [bitset(j for j, x in enumerate(r) if x) for r in rows]
    pairs = tuple(combinations(range(m), 2))
    outer = [tuple(x*x for x in r)+tuple(r[i]*r[j] for i, j in pairs) for r in rows]
    for mask in sup:
        w = mask.bit_count()
        prob = (1-p)**(m-w)*(p/2)**w/(1-(1-p)**m)
        check(prob == x**w/(2*A), "conditional row law")

    @lru_cache(None)
    def good(ordered):
        if len(set(ordered)) < len(ordered):
            return False
        shorts = [s for s in ordered if s != 7]
        if any(s & t for s, t in combinations(shorts, 2)):
            return False
        if 7 in ordered and any(s.bit_count() >= 2 for s in shorts):
            return False  # a vertex outside that pair sees both endpoints
        return True  # disjoint short rows alone cannot cover a triangle

    gram = Counter()
    mass = Counter()
    check(sum(1 for j in range(10) if A/2 <= j <= 2*A) == 3, "toy interval")
    target = (2, 2, 2, 1, 1, 1)
    bad_target = samples = 0
    for l in (2, 3, 4):
        check(A/2 <= l <= 2*A, "toy Poisson range")
        for indices in product(range(len(rows)), repeat=l):
            samples += 1
            valid = good(tuple(sup[i] for i in indices))
            if not valid and l != 3:
                continue
            G = tuple(map(sum, zip(*(outer[i] for i in indices))))
            if not valid:
                bad_target += int(G == target)
                continue
            gram[G, l] += 1
    for (G, l), count in gram.items():
        check(count == 2**l*factorial(l), "free orbit size")
        trace = sum(G[:3])
        mass[G] += A**l/factorial(l)*count*x**trace/(2*A)**l
    check(len(mass) == len(gram), "same output cannot have two good row counts")
    check(all(weight == x**sum(G[:3]) for G, weight in mass.items()), "Poisson mass")
    check(gram[target, 4] == 384 and bad_target == 48, "good versus all preimages")
    return {"scope": "toy k=m=3, d=2; only the orbit and mass calculation",
            "A": str(A), "x": str(x), "ordered_samples": samples,
            "good_outputs": len(mass), "good_ordered_samples": sum(gram.values()),
            "I_plus_J_good_4_row_preimages": gram[target, 4],
            "I_plus_J_bad_3_row_preimages": bad_target}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    data = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
            "scope": ("Exact finite checks only. The deterministic examples use the actual "
                      "decoding ratios but do not impose the asymptotic link between m and k "
                      "or the Poisson window. Toy tests are labeled separately. No claim of "
                      "uniqueness outside the good samples follows from these checks."),
            "margins": margins(), "binary_parity": parity(),
            "repeated_witness": witnesses(), "toy_lists": dense_lists(),
            "deterministic_examples": examples(), "toy_orbits": poisson_orbits()}
    path = script.with_suffix(".json")
    encoded = (json.dumps(data, indent=2)+"\n").encode("utf-8")
    if args.check:
        check(path.read_bytes() == encoded, "record or script digest changed")
    else:
        path.write_bytes(encoded)
    print(data["status"], data["script_sha256"])


if __name__ == "__main__":
    main()
