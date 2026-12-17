"""Finite checks of two presentations and their reordered or changed bases.

Python 3.10+. Actual distinct odd primes, exact integers and fractions.
The terminal projection represents the infinite continuation on the
sampled support. Finite permutation checks do not prove tail rigidity.
"""

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
import json
from math import factorial, gcd, isqrt, prod
from pathlib import Path


def xor(x, y):
    h = gcd(x, y)
    return (x//h)*(y//h)


@lru_cache(None)
def certified(lo):
    """Find a prime in (lo,2 lo) by trial division or a Proth witness."""
    if lo < 1_000_000:
        for n in range(lo+1, 2*lo):
            if all(n % k for k in range(2, isqrt(n)+1)):
                return n, 0
    else:
        step = 1 << (((2*lo).bit_length()+1)//2)
        for n in range(((lo-1)//step+1)*step+1, 2*lo, step):
            assert lo < n < 2*lo and step**2 > n
            if any(n % p == 0 for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)):
                continue
            for base in (3, 5, 7, 11, 13, 17, 19):
                residue = pow(base, (n-1)//2, n)
                if residue == n-1:
                    # For any prime factor p of n, the order mod p has
                    # the full 2-part of n-1, so p > step > sqrt(n).
                    return n, base
                if residue != 1:
                    break
    raise AssertionError("No certificate in the requested interval")


def sample(rigid, rounds):
    certs = []

    def choose(lo):
        p, witness = certified(lo)
        assert lo < p < 2*lo and p % 2
        certs.append([p, witness])
        return p

    a, t = 1, 1
    blocks = []
    for n in range(1, rounds+1):
        if rigid:
            a = choose(10**n*t)
            y = choose(a)
            x = choose(y*y)
        else:
            y = 1
            x = choose(max(a, 3**n*t))
        t *= x*y
        b = choose(3**n*t)
        if not rigid:
            a = choose(b*b)
        blocks.append((a, b, x, y))
    assert len({p for p, _ in certs}) == len(certs)
    return blocks, certs


def measures(words, terminal, reused):
    # Every remaining odd word has empty projection. Every remaining even
    # word projects onto terminal. This applies also to the changed basis.
    prefix, c = 1, 1
    values = []
    for i, w in enumerate(words):
        future = words[i+1:] + [1, terminal]
        old = gcd(w, prefix)
        p = w//old
        h = gcd(p, prod(future))
        c *= h
        phi = F(p, c)
        r = max(gcd(z, prefix)*gcd(xor(z, w), prefix) for z in future)
        values.append((p, h, c, phi, r))
        prefix *= p
    assert c == reused
    return values


def orders(words, terminal, rigid):
    # Tabulate the cumulative reused product for each possible prefix set.
    length = len(words)
    reused = [gcd(w, terminal) for w in words]
    private = [w//r for w, r in zip(words, reused)]
    seen = [1]*(1 << length)
    for mask in range(1, 1 << length):
        low = mask & -mask
        x = seen[mask-low]
        r = reused[low.bit_length()-1]
        seen[mask] = x*(r//gcd(x, r))
    good = total = 0
    for order in permutations(range(length)):
        total += 1
        prefix = 0
        for i in order:
            if private[i] <= seen[prefix]:
                break
            prefix |= 1 << i
        else:
            good += 1
            if rigid:
                assert order == tuple(range(length))
    if rigid:
        assert good == 1
    else:
        assert good >= 2**(length//2)
    return dict(all_orders=total, all_phi_above_one=good)


def check(rigid, rounds=4):
    blocks, certs = sample(rigid, rounds)
    words, new = [], []
    t = alt = history = projected = 1
    for a, b, x, y in blocks:
        u, v = a*x*y, b*y*t
        words += [u, v]
        if rigid:
            vv = xor(v, history)
            assert vv == b*y*projected and xor(vv, history) == v
            new += [u, vv]
            alt *= a*y
            projected *= a
        else:
            new += [v, u]
            alt *= x
            projected *= x
        history = xor(history, u)
        t *= x*y
    seq = measures(words, t, t)
    changed = measures(new, projected, alt)
    tprev = altprev = dprev = 1
    prev_even = prev_changed = F(0)
    for n, (a, b, x, y) in enumerate(blocks, 1):
        u, v = seq[2*n-2:2*n]
        cu, cv = changed[2*n-2:2*n]
        tnow = tprev*x*y
        assert u[1] == x*y and v[1] == 1 and u[2] == v[2] == tnow
        assert u[3] == F(a, tprev) and v[3] == F(b, tnow)
        assert u[3] > v[3] > prev_even and 3**n < v[3] < 2*3**n
        assert v[4] == y*tprev*x*x
        assert F(v[4], v[0]) == x/v[3] > 1
        assert all(x >= p for p, _ in certs if tnow % p == 0)
        if n > 1 or rigid:
            assert x*x > b
        prev_even = v[3]
        if rigid:
            assert a < y and x > y*y
            if n > 1:
                assert blocks[n-2][1] < x*y
            assert cu[1] == a*y and cv[1] == 1
            assert cu[3] == F(x, altprev) and cv[3] == F(b, altprev*a*y)
            assert cu[3] > cv[3] > prev_changed
            assert cv[4] == y*dprev*a*a
            assert F(cv[4], cv[0]) < F(1, 3**n)
            altprev *= a*y
            dprev *= a
        else:
            assert cu[1] == 1 and cv[1] == x
            assert cu[3] == F(b, tprev) and cv[3] == F(a, tprev)
            assert prev_changed < cu[3] < cv[3]
        prev_changed = cv[3]
        tprev = tnow
    return dict(rounds=rounds, prime_count=len(certs),
                prime_bits=[p.bit_length() for p, _ in certs],
                proth_witnesses=sum(w > 0 for _, w in certs),
                certificates_sha256=sha256(json.dumps(certs).encode()).hexdigest(),
                original_minima=[2*n for n in range(1, rounds+1)],
                correction='earlier-word XOR' if rigid else 'adjacent swaps',
                permutations=orders(words, t, rigid))


def paired_labels(rounds):
    limit = 2_000_000
    sieve = bytearray(b'\1')*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    ps = [0]+[p for p in range(2, limit+1) if sieve[p]]

    def pair(j):
        x, y, z = ps[3*j-1:3*j+2]
        out = x*y if x % 4 == y % 4 else z*(x if x % 4 == z % 4 else y)
        assert out % 4 == 1
        return out

    labels = [1]
    for n in range(1, rounds+1):
        labels.extend([pair(4*n**5+2), pair(4*n**5+3), pair(4*n), pair(4*n+1)])
    prior = 3
    for x in labels:
        assert gcd(prior, x) == 1
        prior *= x
    return labels


def letters(rounds, hub):
    # Label zero is the hub, slots 4n-3,...,4n are a_n, b_n, c_n, d_n.
    out = []
    for n in range(1, rounds+1):
        a, b, c = (1 << k for k in range(4*n-3, 4*n))
        links = 1 if hub else sum(1 << (4*j) for j in range(1, rounds+1)
                                  if 2*j-1 <= n <= 2*j+1)
        out.extend([a+c+links, b+c+int(hub)])
    return out


def projected_words(rows, labels):
    return [prod(x for k, x in enumerate(labels) if row >> k & 1)
            for row in rows]


def generating_sets(hub, labels):
    # All subsets of the 15 nonzero words in the two-round subspace.
    original = letters(2, hub)
    code = [0]
    for word in original:
        code += [a ^ word for a in code]
    assert len(set(code)) == 16
    for word in original:
        assert [a for a in code[1:] if not (a & ~word)] == [word]
    for i, word in enumerate(code):
        for k in (1, 5):
            assert (word & (7 << k)).bit_count() % 2 == 0
        link = 1 if hub else (1 << 4)
        expected = (i.bit_count() if hub else (i & 5).bit_count()) % 2
        assert int(bool(word & link)) == expected
    # A spanning subset is missed by no nonzero dual linear form.
    dual = [sum(1 << (i-1) for i in range(1, 16) if (i & d).bit_count() % 2)
            for d in range(1, 16)]
    count = bases = with_singletons = 0
    for mask in range(1 << 15):
        if any(not (mask & d) for d in dual):
            continue
        count += 1
        bases += int(mask.bit_count() == 4)
        chosen = [word for i, word in enumerate(code[1:]) if mask >> i & 1]
        seen = shared = 0
        for word in chosen:
            shared |= seen & word
            seen |= word
        assert all(shared & (7 << k) for k in (1, 5))
        connected = chosen[0]
        while True:
            before = connected
            for word in chosen:
                if connected & word:
                    connected |= word
            if connected == before:
                break
        assert connected == seen
        private = [word & ~shared for word in chosen]
        e = private.count(0)
        assert sum(x.bit_count() for x in private) <= 5
        single = [i for i, x in enumerate(private)
                  if x.bit_count() == 1 and x & ((7 << 1) | (7 << 5))]
        assert len(single) >= 4-2*e-2
        if single:
            with_singletons += 1
            earlier = 0
            for word in chosen[:single[-1]]:
                earlier |= word
            used = shared & earlier
            k = len(single)//2
            assert used.bit_count() >= k
            assert projected_words([used], labels)[0] >= factorial(k+1)
    assert bases == 840
    return dict(spanning_subsets=count, bases=bases,
                with_singleton_private_triple=with_singletons)


def global_example(hub, labels):
    rounds = 6
    labels = [3]+labels[1:]
    support = letters(rounds, hub)
    raw = projected_words(support, labels)
    assert all(w % 4 == (3 if hub else 1) for w in raw)
    # At this even endpoint each exposed connector appears at least twice.
    reuse = prod(raw)
    ratios = []
    for i, w in enumerate(raw):
        common = gcd(w, reuse//w)
        private = w//common
        assert private == labels[4*(i//2)+1+i%2]
        ratios.append(F(private, common))
    assert min(ratios[-2:]) > 1
    assert all(sum(bool(word >> k & 1) for word in support) <= 3
               for k in range(1, len(labels)))
    return dict(rounds=rounds, residue_mod_four=raw[0] % 4,
                last_ratio_lower_bound=min(ratios[-2:])//1,
                two_round_enumeration=generating_sets(hub, labels))


if __name__ == '__main__':
    source = Path(__file__)
    labels = paired_labels(6)
    result = dict(status='PASS', script_sha256=sha256(source.read_bytes()).hexdigest(),
                  scope='Finite prime examples, original-tail permutations and small generating sets.',
                  swap_example=check(False), rigid_example=check(True),
                  local_links=global_example(False, labels),
                  common_prime=global_example(True, labels))
    raw = json.dumps(result, indent=2)+'\n'
    source.with_suffix('.json').write_bytes(raw.encode('utf-8'))
    print(raw, end='')
