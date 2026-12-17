"""Exact coefficient checks for the order-four descent and its obstruction.

Run with Python 3. The result is written next to this script. All radical
arithmetic uses positive squarefree monomials with Fraction coefficients.
"""

import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from pathlib import Path


class Radical:
    def __init__(self, terms):
        self.terms = {n: Fraction(a) for n, a in terms.items() if a}

    def __add__(self, other):
        other = as_radical(other)
        terms = self.terms.copy()
        for n, a in other.terms.items():
            terms[n] = terms.get(n, 0) + a
        return Radical(terms)

    __radd__ = __add__

    def __neg__(self):
        return Radical({n: -a for n, a in self.terms.items()})

    def __sub__(self, other):
        return self + (-as_radical(other))

    def __mul__(self, other):
        terms = {}
        for n, a in self.terms.items():
            for m, b in as_radical(other).terms.items():
                common = gcd(n, m)
                squarefree_product = (n // common) * (m // common)
                terms[squarefree_product] = terms.get(squarefree_product, 0) + a * b * common
        return Radical(terms)

    __rmul__ = __mul__

    def __truediv__(self, rational):
        return self * (Fraction(1) / rational)

    def __eq__(self, other):
        return self.terms == as_radical(other).terms

    def certificate(self):
        return {str(n): str(a) for n, a in sorted(self.terms.items())}


def as_radical(value):
    if isinstance(value, Radical):
        return value
    return Radical({1: value})


def root(n):
    if n <= 0 or any(n % (k * k) == 0 for k in range(2, isqrt(n) + 1)):
        raise ValueError(f"Expected a positive squarefree radicand, got {n}")
    return Radical({n: 1})


def check_equal(label, left, right):
    left, right = as_radical(left), as_radical(right)
    if left != right:
        raise ValueError(f"{label}: {left.certificate()} != {right.certificate()}")


def transfer_on_monomials(base_roots, r, s, m):
    """Tabulate the M-linear map (1,r,s,rs) -> (1,m,0,0)."""
    base_monomials = [root(1)]
    for generator in base_roots:
        base_monomials += [monomial * generator for monomial in base_monomials]
    lookup = {}
    for base in base_monomials:
        for monomial, target in ((1, 1), (r, m), (s, 0), (r * s, 0)):
            source = base * monomial
            (n, scale), = source.terms.items()
            if n in lookup:
                raise ValueError("The supplied base and relative generators are dependent")
            lookup[n] = base * target / scale

    def apply(value):
        return sum((a * lookup[n] for n, a in value.terms.items()), as_radical(0))

    return base_monomials, apply


def certificate(name, base_roots, d, e, m, basis, outputs, labels):
    base_monomials, apply = transfer_on_monomials(base_roots, root(d), root(2 * e), m)
    units = [[int(i == j) for j in range(4)] for i in range(4)]
    columns = [list(map(as_radical, outputs(*unit))) for unit in units]
    if any(len(column) != len(labels) for column in columns):
        raise ValueError(f"{name}: incorrect number of output coordinates")
    gram = []
    checks = 0
    for i in range(4):
        row = []
        for j in range(4):
            entry = apply(basis[i] * basis[j])
            row.append(entry.certificate())
            output_pairing = sum((x * y for x, y in zip(columns[i], columns[j])), as_radical(0))
            for left, right in product(base_monomials, repeat=2):
                actual = apply((left * basis[i]) * (right * basis[j]))
                check_equal(f"{name}, pair {i + 1},{j + 1}", actual, left * right * output_pairing)
                checks += 1
        gram.append(row)
    return {
        "case": name, "d": d, "e": e, "m": as_radical(m).certificate(),
        "base_generators": [v.certificate() for v in base_roots],
        "coordinate_basis": [v.certificate() for v in basis],
        "linear_square_roots": labels, "gram_matrix": gram,
        "ordered_relative_basis_pairs": 16, "ordered_rational_basis_pairs": checks,
    }


def translated_basis(d, e, m):
    r, s = root(d), root(2 * e)
    return [root(1), r - m, s, s * (r - m) / 2]


def transfer_certificates():
    r3, r6, r10, r21 = root(3), root(6), root(10), root(21)
    return [
        certificate(
            "d39_e1", [r21], 39, 1, r21, translated_basis(39, 1, r21),
            lambda a, b, c, f: [a, 3 * b, 3 * b, c, c, 3 * f],
            ["A", "3B", "3B", "C", "C", "3F"],
        ),
        certificate(
            "d7_e3", [root(33)], 7, 3, 1, translated_basis(7, 3, 1),
            lambda a, b, c, f: [a, b, b, 2 * b, r6 * c, 3 * f],
            ["A", "B", "B", "2B", "sqrt(6) C", "3F"],
        ),
        certificate(
            "d3_e5_normalized_trace", [r21], 3, 5, 0,
            [root(1), r3, r10 / 2, r10 * r3 / 2],
            lambda a, b, c, w: [
                a, r3 * b, Fraction(1, 2) * (c + 3 * w),
                Fraction(1, 2) * (c - 3 * w), c, c, r3 * w,
            ],
            ["A", "sqrt(3) B", "(C+3W)/2", "(C-3W)/2", "C", "C", "sqrt(3) W"],
        ),
        certificate(
            "d219_e5_simultaneous_overlap", [r21, root(65)], 219, 5, 3,
            translated_basis(219, 5, 3),
            lambda a, b, c, f: [a, r21 * b, 3 * r21 * b, r10 * c, 5 * r21 * f],
            ["A", "sqrt(21) B", "3sqrt(21) B", "sqrt(10) C", "5sqrt(21) F"],
        ),
        certificate(
            "d3_e205_simultaneous_overlap", [r21, root(65)], 3, 205, 0,
            [root(1), r3, root(410) / 2, root(410) * r3 / 2],
            lambda a, b, c, w: [
                a, r3 * b, Fraction(5, 2) * (c + 3 * w),
                Fraction(5, 2) * (c - 3 * w), 5 * c, root(65) * c, root(195) * w,
            ],
            ["A", "sqrt(3) B", "5(C+3W)/2", "5(C-3W)/2", "5C", "sqrt(65) C", "sqrt(195) W"],
        ),
    ]


def obstruction_certificates():
    r2, r3, r6, r7, r14, r21 = map(root, [2, 3, 6, 7, 14, 21])
    u, inverse = (r7 - r3) / 2, (r7 + r3) / 2
    h = (r2 + r6) / 2
    tests = [
        ("sqrt(14)=sqrt(21)sqrt(6)/3", r14, r21 * r6 / 3),
        ("u=sqrt(3)(sqrt(21)-3)/6", u, r3 * (r21 - 3) / 6),
        ("u^2=(5-sqrt(21))/2", u * u, (as_radical(5) - r21) / 2),
        ("u times inverse = 1", u * inverse, 1),
        ("inverse^2=(5+sqrt(21))/2", inverse * inverse, (r21 + 5) / 2),
        ("sqrt(3)=u(3+sqrt(21))/2", r3, u * (r21 + 3) / 2),
        ("h=sqrt(2)(1+sqrt(3))/2", h, r2 * (1 + r3) / 2),
        ("h^2=2+sqrt(3)", h * h, r3 + 2),
        ("h^4-4h^2+1=0", h * h * h * h - 4 * h * h + 1, 0),
        ("(sqrt(2)/2)^2=1/2", (r2 / 2) * (r2 / 2), Fraction(1, 2)),
    ]
    output = []
    for label, left, right in tests:
        check_equal(label, left, right)
        output.append({"identity": label, "value": as_radical(left).certificate()})
    return output


def lengths_in_qsqrt13():
    """Search O=Z[omega], omega=(1+sqrt(13))/2, using exact trace bounds."""
    records = []
    for scale, expected_length in [(1, 4), (4, 3)]:
        target = (7 * scale, -scale)
        # For an element a+b*omega, 4T(a+b*omega)=4a+2b.
        budget = 4 * target[0] + 2 * target[1]
        # A square root x+y*omega contributes (2x+y)^2+13*y^2 to 4T.
        # Keep one representative modulo sign, and omit 0 in a shortest sum.
        candidates = []
        for y in range(isqrt(budget // 13) + 1):
            max_twox_plus_y = isqrt(budget - 13 * y * y)
            for twox_plus_y in range(-max_twox_plus_y, max_twox_plus_y + 1):
                if (twox_plus_y - y) % 2:
                    continue
                x = (twox_plus_y - y) // 2
                if y == 0 and x <= 0:
                    continue
                square = (x * x + 3 * y * y, 2 * x * y + y * y)
                candidates.append(((x, y), square))
        counts, witness = [], None
        for length in range(expected_length + 1):
            tested = hits = 0
            for selection in combinations_with_replacement(candidates, length):
                tested += 1
                a = sum(square[0] for _, square in selection)
                b = sum(square[1] for _, square in selection)
                if (a, b) == target:
                    hits += 1
                    if witness is None:
                        witness = [list(elt) for elt, _ in selection]
            counts.append({"length": length, "tested": tested, "representations_up_to_sign_and_order": hits})
            if hits:
                break
        if witness is None or len(witness) != expected_length:
            raise ValueError(f"Unexpected length for {target}: {witness}")
        records.append({
            "scale": scale, "target_in_basis_1_omega": list(target), "four_times_normalized_trace": budget,
            "admissible_nonzero_roots_up_to_sign": [list(elt) for elt, _ in candidates],
            "search": counts, "minimum_length": expected_length, "witness_in_basis_1_omega": witness,
        })
    return records


def main():
    cases = transfer_certificates()
    obstructions = obstruction_certificates()
    lengths = lengths_in_qsqrt13()
    record = {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "arithmetic": "Each object maps a positive squarefree radicand to a rational coefficient.",
        "scope": "Finite coefficient identities and two exact lengths in Q(sqrt(13)). Towers, integrality at all primes, and unbounded lengths require the proof.",
        "cases": cases, "obstruction_identities": obstructions, "lengths_in_Qsqrt13": lengths,
        "totals": {
            "transfer_cases": len(cases),
            "ordered_relative_basis_pairs": sum(case["ordered_relative_basis_pairs"] for case in cases),
            "ordered_rational_basis_pairs": sum(case["ordered_rational_basis_pairs"] for case in cases),
            "obstruction_identities": len(obstructions),
            "exhaustive_length_targets": len(lengths),
        },
    }
    result_path = Path(__file__).with_name("results.json")
    result_path.write_bytes((json.dumps(record, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    print(json.dumps(record["totals"], sort_keys=True))


if __name__ == "__main__":
    main()
