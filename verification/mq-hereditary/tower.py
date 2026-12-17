"""Check three finite layers of single primes using the relative t=1 estimate.

The witness is 3 for each Proth number. The JSON records every signed
placement for the 26 nonempty words (zero or either choice at each level).
Arithmetic conditions only. The passage to uniqueness uses the proof.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import isqrt, prod
from pathlib import Path


def certified_prime(e, k):
    p = (k << e) + 1
    assert 1 <= k < 2**e and k % 2 == 1 and p % 4 == 1
    # Each prime divisor is 1 modulo 2^e, so is larger than sqrt(p).
    assert pow(3, (p-1)//2, p) == p-1
    return p


def run():
    # (input bound, exponent, two multipliers)
    levels = [(2, 26, (7, 37)), (3, 169, (425, 491)), (4, 1059, (935, 2129))]
    pools = [[certified_prime(e, k) for k in pair] for _, e, pair in levels]
    assert len(set(sum(pools, []))) == 6
    previous = {(): (1, None, None)}
    out = []
    minimum_ratio = None
    for i, ((q, _, _), pool) in enumerate(zip(levels, pools)):
        new = {}
        for old, (a, h, old_q) in previous.items():
            for j, b in enumerate(pool, 1):
                w = a*b
                m = isqrt(w)
                m -= 1 - m % 2
                assert m*m < w < (m+2)**2 and m % 2 == 1
                start = 4*q
                last = start+a-1
                # A Delta is integral; m > 18 A H forces Delta = 0.
                cutoff = 18*a*q*(last+2)**2
                assert m > cutoff and m > 2*last
                ratio = m // cutoff
                minimum_ratio = min(ratio, minimum_ratio or ratio)
                if a > 1:
                    assert 0 < h and (a-h*h-16*old_q)**2 > 64*h*h*old_q
                    assert a-h*h-16*old_q > 0 and old_q <= q
                    shift = start+((m-h)//2-start) % a
                    child_q = old_q
                else:
                    assert h is None
                    shift = start
                    child_q = q
                assert start <= shift <= last
                n = m-2*shift
                assert n > 0 and (m-n)**2 > 16*child_q
                assert a == 1 or (n-h) % (2*a) == 0
                key = old+(j,)
                new[key] = (w, n, child_q)
                out.append(dict(word=''.join(map(str, key)), input_bound=child_q,
                                shift=shift, placement=n, cutoff_ratio_floor=ratio))
        previous = {**{old+(0,): rec for old, rec in previous.items()}, **new}
        assert len(previous) == 3**(i+1)
    assert len({rec[0] for rec in previous.values()}) == 27
    visits = 0
    for choices in product([1, 2], repeat=3):
        for mask in range(1, 8):
            key = tuple(c if mask >> i & 1 else 0 for i, c in enumerate(choices))
            w, n, q = previous[key]
            assert q == levels[next(i for i, v in enumerate(key) if v)][0]
            assert w == prod(pools[i][c-1] for i, c in enumerate(key) if c)
            assert 0 < n and n*n < w
            visits += 1
    assert visits == 56 and len(out) == 26
    return dict(levels=levels, witness=3, bits=[[p.bit_length() for p in row] for row in pools],
                visits=visits, unique_words=len(out), minimum_ratio_floor=minimum_ratio, records=out)


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src = Path(__file__)
    result = dict(status="PASS", script_sha256=sha256(src.read_bytes()).hexdigest(),
                  scope="Finite sufficient inequalities for the single-prime joining lemma.",
                  **run())
    raw = (json.dumps(result, indent=2)+"\n").encode()
    path = src.with_suffix(".json")
    if args.check:
        if raw != path.read_bytes():
            raise SystemExit("record mismatch")
    else:
        path.write_bytes(raw)
    print("PASS", result["bits"], result["unique_words"], result["visits"], result["minimum_ratio_floor"])


if __name__ == "__main__":
    main()
