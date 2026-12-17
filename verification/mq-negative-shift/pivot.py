"""Exact finite Walsh, odd-block and pivot-list checks, Python 3.10+.

Gaussian integers are pairs. Fourier transforms are unnormalized.
No numerical evaluation of a radical is used.
"""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path


UNITS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def mul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def norm(z):
    return z[0]**2+z[1]**2


def chi(i, j):
    return 1-2*((i & j).bit_count() & 1)


def walsh(xs):
    out = list(xs)
    step = 1
    while step < len(out):
        for base in range(0, len(out), 2*step):
            for i in range(base, base+step):
                a, b = out[i], out[i+step]
                out[i], out[i+step] = a+b, a-b
        step *= 2
    return out


def basis(rows):
    table = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in table:
                table[i] = x
                break
            x ^= table[i]
    return tuple(table.values())


def span(rows):
    out = [0]
    for x in rows:
        out += [v ^ x for v in out]
    return out


def spaces(n):
    found = {(0,)}
    todo = [(0,)]
    while todo:
        sub = todo.pop()
        for v in range(1, 1 << n):
            if v not in sub:
                nxt = tuple(sorted(sub + tuple(w ^ v for w in sub)))
                if nxt not in found:
                    found.add(nxt)
                    todo.append(nxt)
    return sorted(found)


def ranks(base, bad):
    rows, alt = [], []
    for x in base:
        xm = x & bad
        row = sum(((xm & y).bit_count() % 2) << j for j, y in enumerate(base))
        parity = sum(((y & bad).bit_count() % 2) << j for j, y in enumerate(base))
        rows.append(row)
        alt.append(row ^ (parity if xm.bit_count() % 2 else 0))
    return len(basis(rows)), len(basis(alt))


def spectra(subspaces):
    count = saved = odd_rank = 0
    for sub in subspaces:
        base = basis(sub)
        words = span(base)
        size = len(words)
        for bad in (0, 0b01011, 0b11111):
            s, r = ranks(base, bad)
            assert r % 2 == 0 and r <= s <= r+1
            clear = (1, 0)
            for _ in range(s):
                clear = mul(clear, (1, 1))
            for offset in range(32):
                if offset != min(w ^ offset for w in sub):
                    continue
                h = [((w ^ offset) & bad).bit_count() for w in words]
                phase = [UNITS[v % 4] for v in h]
                binary = [(-1)**(v*(v-1)//2) for v in h]
                for v, sign in zip(h, binary):
                    assert mul(((-1)**v, 1), UNITS[(-v) % 4]) == (sign, sign)
                real = walsh([z[0] for z in phase])
                imag = walsh([z[1] for z in phase])
                assert sum(bool(x or y) for x, y in zip(real, imag)) == 1 << s
                for z in zip(real, imag):
                    assert norm(z) in (0, (size*size) >> s)
                    scaled = mul(clear, z)
                    assert not (scaled[0] % size or scaled[1] % size)
                    assert norm(scaled) in (0, size*size)
                assert set(map(abs, walsh(binary))) <= {0, size >> (r//2)}
                count += 1
                saved += int(s == r)
                odd_rank += int(s % 2 != 0)
    return dict(subspaces=len(subspaces), affine_phase_tables=count,
                no_extra_sqrt_two=saved, odd_symmetric_rank=odd_rank)


def product_table(primes):
    return [prod(p for j, p in enumerate(primes) if i >> j & 1)
            for i in range(1 << len(primes))]


def lists(subspaces):
    values = product_table((3, 5, 7, 11, 13))
    count = separated = enlarged = 0
    for sub in subspaces:
        for bit in (1, 2, 4, 8, 16):
            p_words = sorted((x for x in sub if x & bit), key=values.__getitem__)
            if not p_words:
                continue
            # All possible cuts at a product threshold, including the empty cut.
            for j in range(len(p_words)+1):
                cheap = p_words[:j]
                base = basis(cheap)
                words = span(base)
                enlarged += int(sum(bool(x & bit) for x in words) > j)
                annihilator = [g for g in range(32) if all(chi(g, b) == 1 for b in base)]
                for x in p_words:
                    if x not in words:
                        assert any(chi(g, x) == -1 for g in annihilator)
                        separated += 1
                count += 1
                if not base:
                    assert not cheap
                    continue
                k = len(base)
                indices = [i for i, x in enumerate(words) if x & bit]
                assert len(indices) == 1 << (k-1)
                pivot = sum(bool(x & bit) << i for i, x in enumerate(base))
                half = [int(g < (g ^ pivot)) for g in range(1 << k)]
                coeff = walsh(half)
                # The first difference contributes a factor two. The half
                # transform contributes 2^(k-1) only on the selected index.
                for i in indices:
                    for j0 in indices:
                        assert 2*coeff[i ^ j0] == (1 << k if i == j0 else 0)
    return dict(threshold_lists=count, separated_words=separated,
                strictly_larger_affine_slices=enlarged)


def example(primes, support, denominator, multiplier_squared=1):
    # All displayed coefficients equal sqrt(multiplier_squared)/denominator.
    values = product_table(primes)
    n = len(values)
    bad = sum(1 << j for j, p in enumerate(primes) if p % 4 == 3)
    h = [(c & bad).bit_count() for c in range(n)]
    ph = [UNITS[v % 4] for v in h]
    s, r = ranks(basis(c ^ support[0] for c in support), bad)
    # Use the full phase, without restricting it to the affine hull, for
    # the inverse transform. The sharper integrality check uses the hull.
    kr, ki = (walsh([pair[j] for pair in ph]) for j in (0, 1))
    zs = []
    for g in range(n):
        z = (0, 0)
        for c in support:
            z = add(z, mul((chi(g, c), 0), UNITS[-h[c] % 4]))
        # v_2(z) = v_2(z * conjugate(z))/2 for Gaussian numbers.
        assert norm(z)*multiplier_squared % denominator**2 == 0
        zs.append(z)
    for g in range(n):
        y = (0, 0)
        for j in range(n):
            y = add(y, mul((kr[j], ki[j]), zs[g ^ j]))
        raw = sum(chi(g, c) for c in support)
        assert y == (n*raw, 0)
        assert (1 << s)*raw*raw*multiplier_squared % denominator**2 == 0

    mean_square = F(multiplier_squared*sum(values[c] for c in support), denominator**2)
    upper = F(sum(isqrt(multiplier_squared*values[c]-1)+1 for c in support), denominator)
    for j in range(len(primes)):
        active = [c for c in support if c >> j & 1]
        if not active:
            continue
        k = len(basis(active))
        assert (4**k)*multiplier_squared % denominator**2 == 0
        assert sum(values[c] for c in active) <= (4**k)*mean_square <= (4**k)*upper**2
    return dict(symmetric_rank=s, alternating_rank=r, terms=len(support),
                rms_squared=str(mean_square), minimum=min(values[c] for c in support))


def examples():
    # Integral factors: (sqrt(3)+sqrt(7))/2, (1+sqrt(5))/2, (1+sqrt(13))/2.
    support = [c for c in range(16) if (c & 3) in (1, 2)]
    sharp = example((3, 7, 5, 13), support, 8)
    pivot_terms = [c for c in support if c & 4]
    assert len(basis(pivot_terms)) == 3 and F(4, 8).denominator > 1
    # sqrt(2)*(1+sqrt(3))/2 squares to 2+sqrt(3).
    ramified = example((3,), [0, 1], 2, 2)
    assert ramified['symmetric_rank'] == 1 and ramified['alternating_rank'] == 0
    # Without the sqrt(2), the same proposed half-integer fails at 2.
    assert norm((1, 1)) % 4 != 0
    rms = example((37, 41, 53, 61), [5, 6, 9, 10], 4)
    assert F(rms['rms_squared']) < F(rms['minimum'], 2) and rms['symmetric_rank'] == 0
    return dict(denominator_eight=sharp, pivot_span_dimension=3,
                dyadically_ramified_base=ramified, rms_counterexample=rms)


if __name__ == '__main__':
    script = Path(__file__)
    subs = spaces(5)
    assert len(subs) == 374
    result = dict(status='PASS', script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope='Finite spectra, pivot lists and algebraic examples only.',
                  spectra=spectra(subs), pivots=lists(subs), examples=examples())
    text = json.dumps(result, indent=2)+'\n'
    script.with_suffix('.json').write_bytes(text.encode('utf-8'))
    print(text, end='')
