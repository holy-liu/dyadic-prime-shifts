"""Exact finite checks for the even-block truncation. Standard library only."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, gcd, lcm, prod


def log_bounds(x, terms=10):
    """Enclose log(x) by the odd series for twice the inverse tanh."""
    v = (x - 1) / (x + 1)
    assert Q(0) < v < Q(1)
    lo = 2 * sum(v**k / k for k in range(1, 2 * terms, 2))
    err = 2 * v ** (2 * terms + 1) / ((2 * terms + 1) * (1 - v**2))
    return lo, lo + err


def margins():
    lo, hi = log_bounds(Q(2))
    lt, _ = log_bounds(Q(5, 4))
    assert Q(693, 1000) < lo < hi < Q(694, 1000)
    assert lt > Q(22314, 100000)
    a, k, tiny = Q(51, 50), Q(13, 10), Q(1, 1000)
    assert a * (Q(5, 4) + tiny) - k * lt < Q(986, 1000)
    assert 4 - 2 * a - k * hi > Q(105, 100)
    assert (16 + tiny) / 2 < Q(81, 10)
    assert 2 - Q(81, 10) * a > -8
    theta = Q(2, 8192)
    assert Q(104, 100) * (1 - theta) - 8 * theta - a > Q(1, 100)
    assert 1 - 9 * theta - Q(986, 1000) > Q(1, 100)
    assert (a - 1) / 4 == Q(1, 200)
    rate = Q(1, 12) / a / 200
    assert rate == (1 - 1 / a) / 12 / 4 == Q(1, 2448)
    assert lo - Q(81, 120) > rate
    print("Rational strip exponents and decay rate 1/2448 checked")


def subset_sums(labels):
    sums = [0]
    for w in labels:
        sums += [u + w for u in sums]
    return sums


def strips():
    tests = pairs = 0
    for k in (2, 4, 6, 8):
        for labels in combinations_with_replacement(range(1, 8 if k < 8 else 5), k):
            # All log coordinates have a common integer denominator.
            h = sum(labels)
            weights = tuple(200 * a for a in labels)
            unit = 200 * h
            sums = subset_sums(weights)
            full = (1 << k) - 1
            signs = [(-1)**s.bit_count() for s in range(full + 1)]
            for width in (1, 2, 4):
                radius = 4 * width * h
                near = [i for i, u in enumerate(sums) if abs(u - unit//2) <= radius]
                for end in (0, width * h):
                    # One exact integral over a box ending at or before 1/2.
                    w = radius - end
                    values = [min(w, max(0, unit//2 - end - u)) for u in sums]
                    total = sum(s * x for s, x in zip(signs, values))
                    restricted = sum(signs[i] * (values[i] + values[full ^ i] - w)
                                     for i in near)
                    assert 2 * total == restricted
                    assert 2 * abs(total) <= w * len(near)
                    tests += 1
                for i, j in product(near, repeat=2):
                    a = sums[i & j]
                    b = sums[i & (full ^ j)]
                    c = sums[j & (full ^ i)]
                    d = sums[full ^ (i | j)]
                    assert a + b + c + d == unit
                    assert max(abs(a - d), abs(b - c)) <= 2 * radius
                    assert max(min(a, d), min(b, c)) * 8 >= unit
                    pairs += 1
    print("Even strip identities:", tests)
    print("Pairs of balanced divisors:", pairs)


def lists_and_periods():
    # Check the short-list inequalities at finite ranks.
    for q in (1, 2, 5):
        for v in range(401):
            j = v // (32 * q)
            z = 2
            x = z ** (32 * q)
            assert z**v <= x**(j + 1)
            assert sum(comb(v, k) * (z-1)**k for k in range(v+1)) == z**v
            for u in (2, 15, 45, 128):
                if v * 32 * q > u:
                    assert (j+1) * (32 * q)**2 > u
    # Coincident prime marks at different translates in the same period.
    primes = (3, 5, 7)
    modulus = prod(primes)
    divisors = [d for d in range(1, modulus+1) if modulus % d == 0]
    omega = {d: sum(d % p == 0 for p in primes) for d in divisors}
    ys = (1, 2, 4)
    count = 0
    for offsets in ((0, 2, 6), (0, 30, 42), (2, 8, 32), (4, 64, 1024)):
        actual = sum(prod((1+y)**omega[gcd(m-h, modulus)]
                          for y, h in zip(ys, offsets)) for m in range(modulus))
        model = 0
        for ds in product(divisors, repeat=3):
            if all((offsets[i] - offsets[j]) % gcd(ds[i], ds[j]) == 0
                   for i in range(3) for j in range(i)):
                model += (modulus // lcm(*ds)) * prod(y**omega[d]
                                                        for d, y in zip(ds, ys))
                count += 1
        assert model == actual
    print("Compatible divisor lists in complete periods:", count)


if __name__ == "__main__":
    margins()
    strips()
    lists_and_periods()
