"""Exact trace minima at a small global cutoff and signed-radical trace identities."""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from pathlib import Path
import json


def check(condition, message):
    if not condition:
        raise ValueError(message)


def small_minima():
    # In Q(sqrt(2),sqrt(3),sqrt(7)), use the integral basis of the first
    # biquadratic field and its multiple by (sqrt(7)-sqrt(3))/2.
    radicands = (1, 2, 3, 6, 7, 14, 21, 42)
    targets = (1, 2, 3, 6, 7)
    minima = {}
    rows = {}
    checked = 0
    integral = 0

    def base_integral(n):
        return n[0] % 4 == n[2] % 4 == 0 and n[3] % 2 == 0 and (n[1]-n[3]) % 4 == 0

    def enumerate_rows(nums, energy):
        nonlocal checked, integral
        if len(nums) < len(radicands):
            d = radicands[len(nums)]
            bound = isqrt((40 - energy) // d)
            for k in range(-bound, bound + 1):
                enumerate_rows(nums + [k], energy + d*k*k)
            return
        checked += 1
        b = [2*x for x in nums[4:]]
        a = [nums[0]+3*nums[6], nums[1]+3*nums[7], nums[2]+nums[4], nums[3]+nums[5]]
        if not (base_integral(a) and base_integral(b)):
            return
        integral += 1
        for d in targets:
            if nums[radicands.index(d)] and (d not in minima or energy < minima[d]):
                minima[d] = energy
                rows[d] = nums

    enumerate_rows([], 0)
    check(minima == {1: 16, 2: 32, 3: 40, 6: 32, 7: 40}, "exact minima in the cutoff")
    result = {str(d): {"T": str(Fraction(minima[d], 16)), "four_times_coefficients": rows[d]}
              for d in targets}
    return {"radicands": radicands, "trace_bound": "5/2", "quarter_lattice_rows": checked,
            "integral_rows_including_zero": integral, "minima": result}


def tensor_checks():
    # For two possibly complex Gaussian integer coefficients, average the
    # two conjugate p-signs. The averaged energy involves no square root.
    vectors = list(product(range(-2, 3), repeat=2))
    count = 0
    def norm(z):
        return sum(t*t for t in z)
    for p in (3, 5, 7, 11, 13, 17, 19):
        for a, b in product(vectors, repeat=2):
            ab = tuple(x+y for x, y in zip(a, b))
            twice_midpoint = tuple(2*x+y for x, y in zip(a, b))
            lhs = Fraction(norm(twice_midpoint) + p*norm(b), 4)
            rhs = Fraction(norm(a)+norm(ab), 2) + Fraction(p-1, 4)*norm(b)
            check(lhs == rhs, "CM trace recursion")
            count += 1
    primes = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101)
    words = [1]
    witnesses = []
    for k, p in enumerate(primes, start=1):
        check(p % 4 == 1 and all(p % q for q in range(2, isqrt(p)+1)), "certified prime")
        words += [x*p for x in words]
        trace = Fraction(sum(words), 4**k)
        check(trace == prod(Fraction(q+1, 4) for q in primes[:k]), "product witness trace")
        witnesses.append({"k": k, "d": max(words), "T": str(trace), "terms": len(words)})
    c = 2*prod(Fraction(16*p, (p+1)**2) for p in (3, 5, 7, 11, 13))
    check(c == Fraction(5720, 189) and c < 31, "signed cutoff")
    return {"Gaussian_pair_cases": count, "signed_cutoff_constant": str(c), "product_witnesses": witnesses}


def real_witness(odd_primes, even):
    # Each entry in the seed has a real radical, rational magnitude, and power of i.
    s = sum(p % 4 == 3 for p in odd_primes)
    if even:
        seed = [(2, Fraction(1, 2), 0), (2, Fraction(1, 2), 1)]
    else:
        check(3 not in odd_primes, "independent cubic root of unity")
        seed = [(1, Fraction(-1, 2), -s), (3, Fraction(1, 2), 1-s)]
    coeffs = {}
    for bits in product((0, 1), repeat=len(odd_primes)):
        selected = [p for p, bit in zip(odd_primes, bits) if bit]
        power_i = sum(p % 4 == 3 for p in selected)
        for base_word, magnitude, phase in seed:
            phase = (phase + power_i) % 4
            if phase % 2:
                continue
            word = base_word * prod(selected)
            coeffs[word] = coeffs.get(word, 0) + Fraction(2*(-1)**(phase//2), 2**len(bits))*magnitude
    target = (2 if even else 1)*prod(odd_primes)
    trace = sum(d*c*c for d, c in coeffs.items())
    A = prod((Fraction(p+1, 4) for p in odd_primes), start=Fraction(1))
    ratio_product = prod((Fraction(p-1, p+1) for p in odd_primes if p % 4 == 3), start=Fraction(1))
    check(coeffs[target] and trace == (2*A if even else (2-ratio_product)*A), "real attaining witness")
    return {"d": target, "terms": len(coeffs), "coefficient": str(coeffs[target]), "trace": str(trace),
            "support_to_squared_trace": str(target/trace**2)}


def main():
    script = Path(__file__).resolve()
    result = {"status": "PASS", "script_sha256": sha256(script.read_bytes()).hexdigest(),
              "small_minima": small_minima(), "tensor_checks": tensor_checks(),
              "real_witnesses": [real_witness([3, 5, 7, 11, 13], True),
                                 real_witness([5, 7, 11, 13], False), real_witness([], True)]}
    check(result["real_witnesses"][0]["support_to_squared_trace"] == "1430/189", "sharp cutoff")
    script.with_name("trace_minimum.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print("PASS", result["small_minima"], result["tensor_checks"]["Gaussian_pair_cases"])


if __name__ == "__main__":
    main()
