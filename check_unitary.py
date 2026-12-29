"""Exact finite checks for the signed shift weights and unitary divisors."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt, prod


@lru_cache(None)
def factor(n):
    fs = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            fs[p] = fs.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        fs[n] = 1
    return fs


@lru_cache(None)
def divs(n):
    return tuple(d for d in range(1, n + 1) if not n % d)


def mu(n):
    fs = factor(n)
    return 0 if 1 < max(fs.values(), default=0) else (-1) ** len(fs)


def phi(n):
    return prod((p - 1) * p ** (e - 1) for p, e in factor(n).items())


def blocks(n):
    """Represent U(n) log n exactly as the coefficients of log p."""
    fs = factor(n)
    out = {p: 0 for p in fs}
    values = [p ** e for p, e in fs.items()]
    for k in range(len(fs) + 1):
        for subset in combinations(values, k):
            d = prod(subset)
            if d * d >= n:
                continue
            for p, v in fs.items():
                out[p] += (-1) ** k * (v - 2 * factor(d).get(p, 0))
    return out


def via_divisors(n):
    """Independently expand the gcd condition by inclusion-exclusion."""
    fs = factor(n)
    out = {p: 0 for p in fs}
    for d in range(1, isqrt(n) + 1):
        if n % d:
            continue
        c = sum(mu(a) for a in divs(d) if n % (a * d) == 0)
        assert c == (gcd(d, n // d) == 1)
        for p, v in fs.items():
            out[p] += (-1) ** len(factor(d)) * c * (v - 2 * factor(d).get(p, 0))
    return out


def check_blocks():
    cases = Counter()
    for n in range(2, 60001):
        b = blocks(n)
        assert b == via_divisors(n)
        f = factor(n)
        k = len(f)
        if k == 1:
            assert b == f
        if k >= 3 and k % 2:
            assert not any(b.values())
        if k == 2:
            p = min(f, key=lambda q: q ** f[q])
            assert b[p] == 2 * f[p] and sum(b.values()) == 2 * f[p]
        cases[k] += 1
    assert set(cases) == set(range(1, 7))
    print("Prime-power block identities through n = 60000")


def check_moduli():
    nmax = 2 * 10**6
    forward = set()
    for d in range(1, isqrt(nmax) + 1):
        s = F(0)
        for a in divs(d):
            if not mu(a):
                continue
            s += F(mu(a), phi(a * d))
            q = a * d
            g = prod(p ** e for p, e in factor(q).items() if a % p == 0)
            r = q // g
            assert all(e >= 2 for e in factor(g).values())
            assert a == prod(factor(g)) and gcd(g, r) == 1
            assert g * r * r <= d * d <= nmax
            assert (g, r) not in forward
            forward.add((g, r))
        assert s == F(1, d)
    backward = set()
    for v in range(1, 127):
        if not mu(v):
            continue
        for u in range(1, isqrt(nmax // (v**3)) + 1):
            g = u**2 * v**3
            a = prod(factor(g))
            for r in range(1, isqrt(nmax // g) + 1):
                if gcd(r, g) == 1 and g * r // a <= isqrt(nmax):
                    assert (g, r) not in backward
                    backward.add((g, r))
    assert forward == backward
    print("Powerful modulus pairs:", len(forward))


def check_shifts():
    for n in range(4, 23, 2):
        seen = Counter()
        signs = Counter()
        for four in combinations(range(1, n + 1), 4):
            for two in combinations(four, 2):
                h = 2 * sum(2**i for i in two) - sum(2**i for i in four)
                seen[h] += 4
                signs[h] += 4 * (-1) ** sum(i > n // 2 for i in four)
        assert 0 not in seen and max(seen.values()) <= 24
        assert sum(seen.values()) == n * (n - 1) * (n - 2) * (n - 3)
        assert sum(v * v for v in signs.values()) <= 24 * n**4
    print("Signed four-power weights through N = 22")


def check_conductors():
    primes = [p for p in range(503, 1006) if len(factor(p)) == 1 and p in factor(p)]
    weights = {2**j - 2**i: (-1)**(i+j) for i in range(1, 4) for j in range(4, 7)}
    weights.update({-h: 2*w for h, w in weights.items()})
    tested = 0
    for q in range(1, 65):
        counts = {m: Counter(p % m for p in primes) for m in divs(q)}
        eligible = [(h, w) for h, w in weights.items() if gcd(h, q) == 1]
        for c in range(q):
            if gcd(q, c) != 1:
                continue
            totals = {m: sum(w * counts[m][c*h % m] for h, w in eligible)
                      for m in divs(q)}
            predicted = F(len(primes) * sum(w for h, w in eligible), phi(q))
            direct = sum(w * counts[q][c*h % q] for h, w in weights.items())
            assert direct == totals[q]
            for g in divs(q):
                r = q // g
                if gcd(g, r) != 1:
                    continue
                principal = F(totals[g], phi(r)) - predicted
                by_conductor = sum(mu(s//d) * phi(d) * totals[g*d]
                                   for s in divs(r) if s > 1 for d in divs(s))
                assert direct - predicted == principal + F(by_conductor, phi(r))
                tested += 1
    print("Signed conductor decompositions:", tested)


if __name__ == "__main__":
    check_blocks()
    check_moduli()
    check_shifts()
    check_conductors()
