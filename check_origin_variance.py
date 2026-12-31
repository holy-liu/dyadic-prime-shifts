"""Exact checks for the origin variance argument. Run with Python 3.10+."""

from collections import defaultdict
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import isqrt, prod


K = R('2.822')
BETA = R('1.278488746030')  # first term certified in check_cells.py


def constants():
    assert -2 <= 1-K and 1+K*R('0.35435') <= 2
    c2 = 2/R('0.583')
    for c, lam, cp, gap, base, ratio in [
            (4, '1.20', '1.700922', '.0047587', '.30533', '1.20263'),
            (c2, '1.48', '2.097803', '.0079602', '.59136', '1.48440')]:
        l = R(lam)
        coeff = 4*l/K
        assert coeff <= R(cp)
        assert coeff*(BETA-(c-1)*l/K) > R(gap)
        assert 4/K*(BETA-(c-1)/K) > R(base)
        assert K*BETA/(c-1) > R(ratio)
        print('Mass ceiling', c, 'factor', l, 'additive margin above', gap)
    for u in range(-354, 1001):
        x = R(u, 1000)
        slack = 4*x*x-(x-K*x*x)**2
        assert slack == x*x*(1+K*x)*(3-K*x) >= 0


def components(p, n):
    return -R(1) if n % p == 0 else R(1, p-1)


def kernel(n, moduli):
    return sum(prod(components(p, n) for p in ps) for ps in moduli)


def local_check():
    for p in [3, 5, 7, 11, 13, 31]:
        for n in range(p):
            x = components(p, n)
            assert x*x == (1-(p-2)*x)/(p-1)
            total = sum(components(p, l-n) for l in range(1, p))
            assert total/(p-1) == -x/(p-1)
        assert R(p-1, p)*(2-R(p-2, p-1)) == 1

    # The local square calculation with a genuine size cutoff.
    primes = (3, 5, 7, 11)
    moduli = [tuple(p for i, p in enumerate(primes) if mask >> i & 1)
              for mask in range(1 << len(primes))]
    mods = [ps for ps in moduli if prod(ps) <= 25]
    terms = defaultdict(R)
    for a, b in product(mods, repeat=2):
        g = sorted(set(a) & set(b))
        rest = set(a) ^ set(b)
        for bits in product([0, 1], repeat=len(g)):
            key = prod(rest)*prod(p for p, t in zip(g, bits) if t)
            terms[key] += prod(R(-(p-2) if t else 1, p-1) for p, t in zip(g, bits))
    assert terms[1] == kernel(1, mods)
    for ps in moduli:
        assert abs(terms[prod(ps)]) <= 3**len(ps)*terms[1]
    values = [kernel(n, mods)**2 for n in range(prod(primes))]
    for n, value in enumerate(values):
        assert value == sum(terms[prod(ps)]*prod(components(p, n) for p in ps)
                            for ps in moduli)
    assert sum(values) == len(values)*terms[1]
    print('Ramanujan square checked on', len(values), 'residues')


@lru_cache(None)
def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def check_sample():
    # Integer coefficients represent a common multiple of T - K*T^2.
    low, high = (1, 4, 7, 10), (13, 16, 19, 22)
    one = [(s*(2**j-2**i), (1 << i) | (1 << j))
           for i, j, s in product(low, high, (-1, 1))]
    a = len(one)
    coeffs = defaultdict(int)
    for r, b in one:
        coeffs[(r, b, 2)] += a*K.denominator
        for s, d in one:
            coeffs[(r+s, b | d, 4)] -= K.numerator
    assert sum(coeffs.values()) == a*a*K.denominator*(1-K)
    # The origins need not form a full dyadic interval for these identities.
    ns = list(range(10000001, 10000161, 2))
    mods = [(), (3,), (5,), (7,), (11,), (13,), (3, 5)]
    weights = [kernel(n, mods)**2 for n in ns]
    test = [kernel(1, mods)**2*prime(n) for n in ns]
    assert sum(test) > 0 and all(q >= f for q, f in zip(weights, test))
    normal = sum(test)
    weights, test = [[x/normal for x in w] for w in (weights, test)]
    c = sum(weights)
    total = [0]*len(ns)
    pieces = defaultdict(lambda: [0]*len(ns))
    for (r, b, nbits), t in coeffs.items():
        for i, n in enumerate(ns):
            if prime(n+r):
                total[i] += t
                if b.bit_count() == nbits:
                    pieces[b][i] += t
    cells = [[i for i, n in enumerate(ns) if n % 3 == k] for k in range(3)]
    mass = [sum(weights[i] for i in cell) for cell in cells]

    def projections(values):
        return [sum(weights[i]*values[i] for i in cell)/m
                for cell, m in zip(cells, mass)]

    avg = projections(total)
    d = [u-avg[n % 3] for u, n in zip(total, ns)]
    assert sum(q*x for q, x in zip(weights, d)) == 0
    var = sum(q*x*x for q, x in zip(weights, d))/c
    diff = sum(f*x for f, x in zip(test, d))
    assert diff**2 <= (c-1)*var
    for t in [R(-1), R(0), R(100), -diff/(c-1)]:
        cost = sum((q-f)*(x-t)**2+f*(x+(c-1)*t)**2
                   for x, f, q in zip(d, test, weights))
        assert cost == c*(var+2*t*diff+(c-1)*t*t) >= 0

    # Compare summing pairs of disjoint masks directly with inclusion-exclusion.
    def cov(v, w):
        return (sum(q*x*y for q, x, y in zip(weights, v, w))
                - sum(m*x*y for m, x, y in zip(mass, projections(v), projections(w))))/c

    direct = R(0)
    sizes = set()
    for b, v in pieces.items():
        for e, w in pieces.items():
            if not b & e:
                direct += cov(v, w)
                sizes.add((b | e).bit_count())
    assert sizes == {4, 6, 8}
    subsets = defaultdict(lambda: [0]*len(ns))
    for b, v in pieces.items():
        s = b
        while True:
            subsets[s] = [x+y for x, y in zip(subsets[s], v)]
            if not s:
                break
            s = (s-1) & b
    assert direct == sum((-1)**s.bit_count()*cov(w, w) for s, w in subsets.items())
    assert cov(total, total) == var
    print('Origins', len(ns), 'prime origins', sum(prime(n) for n in ns),
          'masks', len(pieces), 'distinct exponent totals', sorted(sizes))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    constants()
    local_check()
    check_sample()
