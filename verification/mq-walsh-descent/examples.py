"""Exact checks for mq-walsh-examples.md. Python 3.10+, standard library.

Run with --check to compare the saved record including the source SHA-256.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, gcd, isqrt, prod
from pathlib import Path


VERTICES = "uvcrsabt"
EDGES = ("uv", "ua", "ub", "vc", "vr", "vs", "cr", "cs", "rs",
         "ca", "cb", "ct", "ab", "at", "bt")
H, X, Y = 0, 1, 2
HXY = 7
XY = 6
T0 = (H, 3, 4, 5, 9, 10, 11)
GROUPS = (1, 2, 4, 8)


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length()-1
        x ^= bit


def mask(indices):
    return sum(1 << i for i in indices)


def labels_value(labels, selected):
    return prod(labels[i] for i in bits(selected))


def components(supports):
    remaining = list(supports)
    count = 0
    while remaining:
        union = remaining.pop()
        count += 1
        while (j := next((j for j, s in enumerate(remaining) if union & s), None)) is not None:
            union |= remaining.pop(j)
    return count


def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            j = x.bit_length()-1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def edge_coordinates():
    # Vertex u has value zero. The seven other vertex values are free.
    vals = {v: (1 << j) for j, v in enumerate(VERTICES[1:])}
    vals["u"] = 0
    return [vals[a] ^ vals[b] for a, b in EDGES]


def graph_cuts():
    coords = edge_coordinates()
    check(len(set(coords)) == 15 and 0 not in coords, "distinct edge coordinates")
    cuts = [mask(e for e, c in enumerate(coords) if (c & v).bit_count() % 2)
            for v in range(128)]
    check(len(set(cuts)) == 128, "full cut rank")
    for cut in cuts[1:]:
        check(cut == HXY or (cut & ~HXY).bit_count() >= 3, "internal cut minimum")
    stars = [mask(i for i, e in enumerate(EDGES) if v in e) for v in VERTICES]
    for star in stars:
        check([c for c in cuts if c and not c & ~star] == [star], "minimal vertex cut")
    return coords, cuts, stars


def reached(edges, start):
    seen = {start}
    while True:
        old = len(seen)
        for i in bits(edges):
            a, b = EDGES[i]
            if a in seen or b in seen:
                seen.update((a, b))
        if len(seen) == old:
            return seen


def fundamental(cuts, tree):
    # Compute by components of the deleted tree edge, then compare with
    # the inverse of the binary restriction to tree coordinates.
    Fcut = {}
    for e in bits(tree):
        side = reached(tree ^ (1 << e), EDGES[e][0])
        Fcut[e] = mask(i for i, (a, b) in enumerate(EDGES) if (a in side) != (b in side))
        check(Fcut[e] in cuts and Fcut[e] & tree == 1 << e, "fundamental cut")
    check(len({c & tree for c in cuts}) == 128, "bijective restriction")
    occurrences = [sum((c >> e) & 1 for c in Fcut.values()) for e in range(15)]
    check(mask(e for e, n in enumerate(occurrences) if n == 1) == tree, "private tree edges")
    return Fcut


def make_labels():
    limit = 19*max(GROUPS)+19
    primes = [2]
    p = 3
    while len(primes) < 3*limit+1:
        if all(p % h for h in range(3, isqrt(p)+1, 2)):
            primes.append(p)
        p += 2
    tags = {}
    for n in range(1, limit+1):
        triple = primes[3*n-2:3*n+1]
        tags[n] = next(x*y for x, y in combinations(triple, 2) if (x-y) % 4 == 0)
    check(all(t % 4 == 1 for t in tags.values()), "paired residues")
    check(all(gcd(t, u) == 1 for t, u in combinations(tags.values(), 2)), "disjoint tags")
    labels = {}
    for j in GROUPS:
        tags_j = [tags[19*j+v] for v in range(1, 20)]
        labels[j] = [prod(tags_j[14:])]+tags_j[:14]
    pivots = {j: next(p for p in primes if row[0] % p == 0) for j, row in labels.items()}
    return tags[1], labels, pivots, [p for p in primes if p % 4 == 3]


def cost_floor(labels):
    light = labels[1:]
    return F(min(labels[0], min(light)**3), max(light)**2)


def local_costs(cuts, groups):
    results = []
    for j, labels in groups.items():
        m, M, h = min(labels[1:]), max(labels[1:]), labels[0]
        check(h > M and M < m*m, "large and small labels")
        scores = []
        for active in (0, XY):
            S = labels_value(labels, active)
            for c in cuts[1:]:
                w = labels_value(labels, c)
                score = F(w, gcd(S, w)**2)
                check(score == F(labels_value(labels, c & ~active),
                                 labels_value(labels, c & active)), "signed cut cost")
                check(score >= cost_floor(labels), "uniform local cost")
                scores.append(score)
        results.append({"group": j, "light_min": m, "light_max": M, "heavy": h,
                        "local_checks": len(scores), "minimum_R": str(min(scores)),
                        "B": str(cost_floor(labels)), "e_upper": str(F(M, m*m))})
    return results


def all_trees(coords, cuts, groups):
    branches = Counter()
    candidates = pools = witnesses = ordered_pairs = numerical = 0
    edge_sets = 0
    for indices in combinations(range(15), 7):
        edge_sets += 1
        tree = mask(indices)
        connected = len(reached(tree, "u")) == 8
        check((rank(coords[i] for i in indices) == 7) == connected, "rank versus connectivity")
        if not connected:
            continue
        Fcut = fundamental(cuts, tree)
        shared = {e: c & ~tree for e, c in Fcut.items()}
        if H not in indices:
            branches["without_H"] += 1
        elif Fcut[H] == HXY:
            branches["H_leaf"] += 1
        else:
            branches["H_internal"] += 1
            check((Fcut[H] & ~HXY).bit_count() >= 3, "three internal crossings")
        # Earlier light private row sees at least two shared labels before
        # any later light private row, in either possible relative order.
        light = tuple(e for e in indices if e != H)
        for earlier, later in permutations(light, 2):
            check(shared[earlier].bit_count() >= 2 and tree & (1 << later), "cumulative bound")
            ordered_pairs += 1
        bad = []
        for e in indices:
            candidates += 1
            if e != H:
                choices = [e]
            elif Fcut[H] == HXY:
                choices = [g for g in light if shared[g] & XY == XY]
            else:
                choices = [g for g in light if g in (X, Y)
                           and (shared[g] & shared[e] & ~HXY).bit_count() >= 2]
            check(choices, "light witness required for each candidate")
            bad.append(mask(choices))
            for g in choices:
                overlap = shared[e] & shared[g]
                check(overlap.bit_count() >= 2, "two shared labels")
                witnesses += 1
                for labels in groups.values():
                    m, M = min(labels[1:]), max(labels[1:])
                    common = gcd(labels_value(labels, shared[e]), labels_value(labels, shared[g]))
                    check(common == labels_value(labels, overlap), "intersection product")
                    check(labels[g]*m*m <= M*common, "e witness inequality")
                    numerical += 1
        for subset in range(1, 128):
            check(any(bad[u] for u in bits(subset)), "no nonempty local candidate pool escapes")
            pools += 1
    check(edge_sets == comb(15, 7) and len(branches) == 3, "tree cases")
    return {"seven_edge_sets": edge_sets, "trees": sum(branches.values()),
            "branches": dict(sorted(branches.items())), "candidate_edges": candidates,
            "light_witnesses": witnesses, "exact_overlap_comparisons": numerical,
            "nonempty_local_pools": pools, "ordered_light_pairs": ordered_pairs}


def xor(x, y):
    return x*y//gcd(x, y)**2


def paired(cuts, stars, tags, pivots, marker, mod3, connected):
    # Two independent graph blocks. The optional marker is the parity of
    # the two H coordinates. The seven vertices other than u index the cuts.
    chosen = (4, 8)
    labels = [tags[j] for j in chosen]
    tree = mask(T0)
    Fcut = fundamental(cuts, tree)
    check(Fcut[H] == HXY, "intended candidate")
    z = marker if connected else 1
    words = [labels_value(block, Fcut[e])*(z if e == H else 1)
             for block in labels for e in T0]
    for i, u in enumerate(words):
        private = u
        for j, v in enumerate(words):
            if j != i:
                private //= gcd(private, v)
        check(private == labels[i//7][T0[i % 7]], "private labels for original tree")
    mod3_product = prod(mod3)
    parities = 0
    for x in words:
        for y in words:
            common = gcd(gcd(x, y), mod3_product)
            check(common % 4 == 1, "even number of common 3 mod 4 primes")
            parities += 1
    types = [1, words[0]//labels[0][H], words[7]//labels[1][H]]
    types.append(xor(types[1], types[2]))
    check(len(set(types)) == 4 and gcd(types[1], types[2]) == z, "shared marker")
    candidates = [1, words[0], words[7], xor(words[0], words[7])]
    designated = [1, pivots[chosen[0]], pivots[chosen[1]]]
    designated.append(designated[1]*designated[2])
    for j in (1, 2):
        # For d=w_j the missing-pivot assumption fails and the two costs differ.
        check(gcd(candidates[j], designated[j]) > 1 and
              gcd(candidates[j], types[j]) != candidates[j], "outside H_U")
    full = [1]
    for w in words:
        full += [xor(v, w) for v in full]
    check(len(set(full)) == 1 << 14, "two independent cut spaces")
    # Compare all actual rational costs to the right hand side of (7).
    base = [F(1, z)]
    for block in labels:
        base += [s*cost_floor(block)/4**7 for s in base]
    tested = 0
    fixed = Counter()
    minimum = None
    for I, w in enumerate(full[1:], 1):
        selection = int(bool(I & 127))+2*int(bool(I >> 7))
        parity = bool((I & ((1 << 7)+1)).bit_count() % 2)
        check(gcd(w, marker) == (z if parity else 1), "constraint on the marker")
        for u, S in enumerate(types):
            g = gcd(w, S)
            if u and gcd(w, designated[u]) == 1:
                wu = candidates[u]
                check(gcd(w, wu) == g and xor(w, wu)*g*g == w*wu,
                      "fixed-space prime and full label comparisons")
                fixed[u.bit_count()] += 1
            score = F(w, g**2*4**I.bit_count())
            check(score >= base[selection], "joint lower bound with all factors of four")
            minimum = score if minimum is None else min(score, minimum)
            tested += 1
    # Reduce just the support question to bit masks, with the marker at bit 30.
    def lift(c, j):
        return (c << (15*j)) | (int(connected and c & 1) << 30)
    codes = [lift(c, 0) ^ lift(d, 1) for c in cuts for d in cuts]
    generators = [lift(s, j) for j in range(2) for s in stars]
    for s in generators:
        check(sum(1 for w in codes if w and not w & ~s) == 1, "minimal lifted star")
    count = components(generators)
    check(count == 2-int(connected), "star incidence components")
    return {"groups": chosen, "marker": z, "types": len(types),
            "nonempty_subsets": len(full)-1, "joint_cost_checks": tested,
            "minimum_R_divided_by_4_power": str(minimum), "pivot_primes": designated[1:3],
            "fixed_space_tests_by_number_of_candidates": dict(sorted(fixed.items())),
            "common_3_mod_4_prime_parity_checks": parities, "star_components": count,
            "minimal_lifted_stars": len(generators)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    script = Path(__file__)
    coords, cuts, stars = graph_cuts()
    marker, labels, pivots, mod3 = make_labels()
    report = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "scope": ("Exact finite graph and prime-label checks only. Reduction of arbitrary "
                        "presentations to late private spanning trees, asymptotic estimates and "
                        "sum-of-squares statements are not certified by these computations."),
              "edge_order": EDGES, "nonempty_cuts": len(cuts)-1,
              "local": local_costs(cuts, labels), "private_trees": all_trees(coords, cuts, labels),
              "separate_blocks": paired(cuts, stars, labels, pivots, marker, mod3, False),
              "connected_blocks": paired(cuts, stars, labels, pivots, marker, mod3, True)}
    encoded = (json.dumps(report, indent=2)+"\n").encode("utf-8")
    output = script.with_suffix(".json")
    if args.check:
        check(output.read_bytes() == encoded, "saved JSON or source digest differs")
    else:
        output.write_bytes(encoded)
    print(report["status"], report["script_sha256"])


if __name__ == "__main__":
    main()
