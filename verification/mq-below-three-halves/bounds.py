"""Check the rational inequalities in the 100/69 addendum, including the endpoint.

No logarithms are approximated. Ratios of logarithms below are abstract inputs.
The checks do not construct integral matrices or prove uniqueness.
"""
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path

r = F('1.4492')
alpha = F(100, 69)
t = F(44, 25)
half, two = F(1, 2), F(2, 3)
small, price = F('.483'), F('.53')
spacing = 10000


def avg(u, x, b=r):
    return (u + b * x) / (1 + b)


def first():
    # Endpoint choices for the main cut and the successor.
    assert r < alpha < F(29, 20) < F(3, 2)
    upper = [F('.245') + 2 * F('.15'), F('.08') + 2 * F('.22'),
             F('.245') + F(1, 3), 1 - F('.42'), F('.12') + F('.42'), half]
    assert max(upper) == F('.58')
    data = [(F('.245'), half), (F('.08'), F('.425')), (0, F('.39')),
            (F('.12'), F(4, 9)), (0, F(59, 150)), (0, half)]
    checks = []
    for i, (h, z) in enumerate(data):
        gamma = t if i == 5 else alpha
        beta = avg(two, 1 - h, t)
        assert beta == F(182 - 132 * h, 207)
        for rho in [r, t]:
            for y in [h, F('.58')]:
                assert avg(two, max(y, 1 - y), rho) <= beta
        diff = gamma * (1 - z) - beta
        assert diff >= 0 and (diff == 0) == (i == 4)
        checks.append(dict(y_lower=str(h), z_upper=str(z), beta=str(beta),
                           successor_exponent=str(gamma), margin=str(diff)))
    # The table would fail with r alone in the final low class.
    previous = r * F(91, 150) - avg(two, 1, t)
    assert previous < 0
    # For 0 < kappa <= 1 the bound 8 eta / kappa^(1-z) is at most 8/100.
    assert F(8, 100) < 1
    return dict(rows=checks, using_r_alone=str(previous), constant_ratio_upper='2/25')


def gap():
    before = half + half / (1 + r) ** 7
    assert before < F('.501')
    # All bounds below are strict and chosen at the worst endpoint.
    margins = {
        'initial': r / 2 - two - F(1, 20),
        'second_to_seventh': r / 2 - avg(1, half),
        'eighth_descent': r * F('.45') - F('.501'),
        'eighth_large_min': small - avg(F('.501'), F('.47')),
        'eighth_small_min': small - avg(F('.501'), F('.46')),
        'eighth_mean': half - avg(F('.501'), F('.495')),
        'absolute_deficit': (1 + r) ** 8 / 10 - 100,
        'single_deficit': two - F('.55') - F('.1'),
        'large_atom_largest': r / 3 - small,
        'large_atom_others': r / 2 - two,
        'large_atom_mean': small - avg(half, F('.47')),
        'small_atom_all': r * (1 - price) - two,
        'small_atom_toggle': price - (1 - small + F('.01')),
    }
    assert min(margins.values()) > 0
    return {key: str(d) for key, d in margins.items()}


def terminal():
    # When b <= 2 the derivative of (r+(b-r)*2/3)/(1+b) is positive.
    assert two * (1 + r) > r
    endpoint = avg(r * (1 - two), two, F(2))
    other = avg(two, price, F(2))
    a, y = F('.606'), F('.58')
    assert max(endpoint, other) < a
    one = (r - a - two) / 2
    second = r * (1 - y) - a
    assert one > F('.088') and second > F('.0026')
    # Using the coarse exponent also for the first child gives the wrong sign.
    coarse = r * (1 - y) - two
    assert coarse < 0
    costs = [spacing * F('.088') - 9, spacing * F('.0026') - 15,
             spacing * (r / 2 - F('.6')) - 1,
             spacing * F('.01') - F('1.01')]
    assert min(costs) >= 11
    # A fixed kappa is absorbed by the initial choice 2*q^(-85) <= kappa/100.
    assert F(1, 2**11) * 8 < 1 and F(64, 2 ** 98) < 1
    return dict(slow_last=str(endpoint), fast_last_limit_at_two=str(other),
                recovery_gains=[str(one), str(second)],
                using_common_bound=str(coarse), net_q_exponents=list(map(str, costs)))


def main():
    path = Path(__file__)
    out = dict(status='PASS', script_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
               scope='Rational bounds in the addendum only. No field existence test.',
               alpha=str(alpha), eventual_lower_exponent=str(r),
               first=first(), gap=gap(), terminal=terminal())
    raw = json.dumps(out, indent=2) + '\n'
    path.with_suffix('.json').write_bytes(raw.encode('utf-8'))
    print(raw, end='')


if __name__ == '__main__':
    main()
