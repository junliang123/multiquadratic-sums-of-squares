"""An exact eight-dimensional field example of length twelve."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import gcd, isqrt, prod
from pathlib import Path


def check(test, reason):
    if not test:
        raise ValueError(reason)


N = 8
INDICES = range(N)
MOD = 1 << 270


def chi(a, g):
    return (-1)**(a & g).bit_count()


def primes():
    # Each prime divisor of p has an element of order divisible by 2^270.
    # As 2^270 > sqrt(p), the successful test certifies primality.
    out = []
    for k in range((1 << 30)+1, (1 << 30)+10001, 2):
        p = k*MOD+1
        if pow(3, (p-1)//2, p) == p-1:
            check(k % 2 and MOD*MOD > p, "Proth parameters")
            out.append(p)
            if len(out) == 7:
                return out
    raise ValueError("not enough certified primes")


def det(matrix):
    rows = [list(map(F, row)) for row in matrix]
    answer = F(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            rows[pivot], rows[j] = rows[j], rows[pivot]
            answer = -answer
        answer *= rows[j][j]
        for i in range(j+1, len(rows)):
            t = rows[i][j]/rows[j][j]
            rows[i] = [x-t*y for x, y in zip(rows[i], rows[j])]
    check(answer.denominator == 1, "integer determinant")
    return answer.numerator


def field(ps):
    # z_g = sum_a chi(a,g)*sqrt(d_a)/8. The conductor-discriminant
    # formula gives disc(K)=product(d_a), since all d_a are 1 mod 4.
    d = [prod(p for v, p in enumerate(ps, 1) if chi(a, v) == -1) for a in INDICES]
    check(len(set(d)) == N and d[0] == 1 and all(x % MOD == 1 for x in d), "words")
    for a in INDICES:
        for b in INDICES:
            common = gcd(d[a], d[b])
            check(d[a]*d[b] == d[a ^ b]*common**2 and common % MOD == 1, "product")
    for g in INDICES:
        for h in INDICES:
            check(sum(chi(a, g)*chi(a, h) for a in INDICES) == N*(g == h), "characters")
    # Products have integral period coordinates. This proves integrality,
    # since the span contains 1 and is a finite free ring over Z.
    gram = []
    for g in INDICES:
        row = []
        for h in INDICES:
            # Coefficients of 64*z_g*z_h in the radical basis.
            c = [sum(chi(a, g)*chi(a ^ b, h)*gcd(d[a], d[a ^ b]) for a in INDICES)
                 for b in INDICES]
            coeff = [sum(chi(b, j)*c[b] for b in INDICES) for j in INDICES]
            check(all(x % 64 == 0 for x in coeff), "integral multiplication table")
            check(all((x-64*int(j == g == h)) % MOD == 0 for j, x in enumerate(coeff)),
                  "evaluation at the formal signs after clearing denominators")
            # The absolute trace of each period is 1.
            row.append(sum(coeff)//64)
            check(N*row[-1] == c[0], "absolute trace")
        gram.append(row)
    disc = det(gram)
    check(disc == prod(d) == prod(ps)**4 and disc % 2, "period basis discriminant")
    return d, {"products": N**2, "integral_coordinates": N**3,
               "discriminant_bits": disc.bit_length(), "formula": "product(p_v)^4"}


def trace_and_modulus(ps, d, shifts):
    # S=7+sum_g(z_g+M_g)^2, and sum M_g=-1. Multiplication by 64
    # before evaluation permits reduction modulo MOD/64 in period coordinates.
    D = min(d[1:])
    check(sum(shifts) == -1, "center")
    trace = 7+sum(t*t for t in shifts)+F(sum(d)+2*sum(shifts), N)
    energy = int(N*N*trace//D)
    check(energy == 56, "total pairwise difference budget")
    # The expansion Y_i=u_i+sum_g e_ig z_g uses e_i0=0. The energy
    # includes every sum_g e_ig^2, so every column has squared norm <=56.
    # Pad a deficient independent set (containing the ones vector) with
    # coordinate vectors up to rank 7. Its 7x7 minors have height <= H.
    H = 1 << 19
    check(7*energy**6 < H*H, "Hadamard bound")
    t = 1 << 32
    check(shifts[:-1] == [t**j for j in range(1, 8)], "geometric shifts")
    error = N*H*energy
    # For any nonzero integer eta perpendicular to 1, eta_i-eta_7
    # is nonzero for some i<7. Check the most significant such digit.
    lower = [2*t**j-4*H*sum(t**l for l in range(1, j))-2*H for j in range(1, 8)]
    upper = 2*H*sum(map(abs, shifts))+error
    check(min(lower) > error and upper < MOD//64, "all deficient ranks excluded")

    # Z=11'/m+sqrt(D)*Pi+E. Bound ||E||/sqrt(D) by theta. All
    # inequalities below use rational upper bounds, without real rounding.
    H0 = min(ps)**2
    check(H0**2 <= D and max(d) <= max(ps)**4, "radical bounds")
    theta = F(max(ps)**2, H0)-1
    xi = F(1+sum(map(abs, shifts)), H0)
    eps = F(7, D)+2*(theta+xi)+(theta+xi)**2
    # ||V Pi||_F^2 = energy/8 <= 7. Replacing sqrt(7) by 3 suffices.
    delta = eps+6*theta+8*theta**2
    check(delta < F(1, 16000), "limiting sphere error")
    check(4*(F(1, 2)-delta)**2 > F(7, 8)+delta, "four singleton obstruction")
    return {"D": D, "normalized_trace": str(trace), "energy_budget": energy,
            "minor_bound": H, "minimum_leading_digit_bound": min(lower),
            "allowed_rhs_bound": error, "congruence_difference_upper": upper,
            "modulus_after_clearing": MOD//64, "theta_upper": str(theta),
            "xi_upper": str(xi), "epsilon_upper": str(eps), "delta_upper": str(delta)}


def row_census():
    # If two coordinates differ by a, the other six coordinates each
    # contribute >=a^2/2 to the pairwise energy besides that pair's a^2.
    radius = isqrt(56//4)
    counts = Counter()
    def extend(row, energy):
        if len(row) == N:
            counts[energy] += 1
            if energy <= 14:
                check(max(row)-min(row) <= 1, "small rows must be binary up to shifts")
            return
        for a in range(-radius, radius+1):
            new = energy+sum((a-b)**2 for b in row)
            if new <= 56:
                extend(row+(a,), new)
    extend((0,), 0)
    check({e: c for e, c in counts.items() if e <= 14} == {0: 1, 7: 16, 12: 56},
          "complete low-energy classification")
    return {str(e): counts[e] for e in sorted(counts)}


def patterns():
    # Rank 7 modulo constants needs at least seven nonconstant rows.
    # The budget 56 leaves at most 14 per row; thus, up to row signs
    # and integer translations, every row is a singleton or a pair.
    counts = Counter()
    def inspect(rows, label):
        counts[label+"_tested"] += 1
        # In all the enumerated cases at least seven distinct column
        # positions are needed modulo constants. Use the exact criterion:
        # 7 singletons cover 7 positions, or a pair must distinguish
        # the two positions not represented by the 6 singletons.
        singles = {s[0] for s in rows if len(s) == 1}
        missing = set(INDICES)-singles
        if len(singles) < 7:
            if len(singles) != 6 or len(rows[-1]) != 2 or len(missing & set(rows[-1])) != 1:
                return
        counts[label+"_full_rank"] += 1
        if len(singles) == 8:
            counts["survivors"] += 1
            return
        columns = [tuple(int(i in r) for r in rows) for i in INDICES]
        check(any(sum(col) == 0 for col in columns), "empty column")
        check(len({col for col in columns if sum(col) == 1}) >= 4, "four distinct unit columns")
        counts["sphere_rejections"] += 1

    # Seven rows must be independent, so repeated singleton rows are omitted.
    for labels in combinations(INDICES, 7):
        inspect([(i,) for i in labels], "seven_singletons")
    for labels in combinations(INDICES, 6):
        for pair in combinations(INDICES, 2):
            inspect([(i,) for i in labels]+[pair], "six_and_pair")
    for labels in combinations_with_replacement(INDICES, 8):
        inspect([(i,) for i in labels], "eight_singletons")
    check(counts["survivors"] == 1 and counts["sphere_rejections"] == 400,
          "full rank alternatives")
    return dict(counts)


def main():
    ps = primes()
    d, basis = field(ps)
    shifts = [1 << (32*j) for j in range(1, 8)]
    shifts.append(-1-sum(shifts))
    certificate = trace_and_modulus(ps, d, shifts)
    rows = row_census()
    shapes = patterns()
    # Matching nontrivial characters forces a common integer shift c.
    # Sum(z_g+M_g)=0, so the integer remainder is 7-8*c^2.
    squares = {j*j % 8 for j in range(8)}
    check(all((a+b+c) % 8 != 7 for a in squares for b in squares for c in squares),
          "three ordinary squares")
    check(7 == 2**2+1**2+1**2+1**2, "four ordinary squares")
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "prime_form": "p=1+k*2^270", "Proth_base": 3,
            "odd_multipliers": [(p-1)//MOD for p in ps], "primes": ps,
            "radicands": d, "basis": basis, "shifts": shifts,
            "certificate": certificate, "row_counts_by_energy": rows,
            "patterns": shapes, "exact_length": 12}


if __name__ == "__main__":
    result = main()
    Path(__file__).with_name("results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS", result["script_sha256"])
