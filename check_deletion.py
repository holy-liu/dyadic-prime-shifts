"""Small exact audits of DELETION.md and OBSTRUCTION.md. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, factorial


def polynomial_product(a, b):
    out = Counter()
    for h, x in a.items():
        for k, y in b.items():
            out[h+k] += x*y
    return out


def differences(L):
    K = L // 2
    signs = {2**i: 1 if i <= K else -1 for i in range(1, L+1)}
    pairs = {x-y: signs[x]*signs[y] for x in signs for y in signs if x != y}
    assert len(pairs) == L*(L-1)
    return signs, pairs


def balanced(L):
    signs, pairs = differences(L)
    v = Q(1, 64)
    coeff = Counter()
    seen = set()
    counts = Counter()
    for digits in product((-1, 0, 1), repeat=L):
        if sum(digits):
            continue
        h = sum(x*d for x, d in zip(signs, digits))
        word = tuple(d for d in digits if d)
        assert (h, word) not in seen
        seen.add((h, word))
        k = len(word)//2
        counts[h, k] += 1
        assert counts[h, k] <= 4**k
        s = 1
        for x, d in zip(signs, digits):
            if d:
                s *= signs[x]
        coeff[h] += s*v**k
    assert coeff[0] == 1
    for h, p in coeff.items():
        if h:
            s = pairs.get(h, 0)
            assert abs(p-v*s) <= (4*v)**2/(1-4*v) <= 32*v**2
            c = 1+p/(v*(1+32*v))
            assert c >= 0 and abs(c-(1+s)) <= 64*v
            assert coeff[-h] == p
    assert set(pairs) <= set(coeff)
    return len(seen)


def periodic():
    for primes in ((2,), (2, 3), (2, 3, 5), (2, 3, 5, 7)):
        W = 1
        for p in primes:
            W *= p
        U = {n for n in range(W) if gcd(n, W) == 1}
        for h in range(W):
            count = sum((n+h) % W in U for n in U)
            B = Q(1, 2)
            for p in primes:
                B *= Q(p*(p-2+int(h % p == 0)), (p-1)**2)
            assert Q(count, len(U)) == 2*B*Q(len(U), W)


def deletion():
    # Exact Fourier algebra for a small common support of ordinary primes.
    def prime(n):
        return n > 1 and all(n % a for a in range(2, n) if a*a <= n)

    L = 6
    _, pairs = differences(L)
    D = {h for h, s in pairs.items() if s < 0}
    S = [n for n in range(160, 320) if prime(n)]
    mu = Counter(x-y for x in S for y in S)
    keep = {h: c for h, c in mu.items() if h not in D}
    cut = {h: mu[h] for h in D}
    assert len(D) == 2*(L//2)*(L-L//2) and sum(cut.values()) > 0
    t = {h: 1 for h in D}
    p = {0: 1}
    for _ in range(5):
        full = polynomial_product(mu, p)
        retained = polynomial_product(keep, p)
        removed = polynomial_product(cut, p)
        assert full == retained+removed
        assert sum(v**2 for v in removed.values()) == polynomial_product(
            removed, removed)[0]
        p = polynomial_product(t, p)
    # The degree-one mixed statistic has the same coefficient at every cross difference.
    assert sum(mu[h] for h in D) == polynomial_product(mu, t)[0]
    return len(D)


def constants():
    # Enclose 2*log(2) and exp(-5/b) by rational series bounds.
    lo = sum(4*Q(1, 3)**k/k for k in range(1, 60, 2))
    hi = lo + 5*Q(1, 3)**61/61
    def taylor(x, n):
        return sum((-x)**j/factorial(j) for j in range(n+1))
    z0, z1 = taylor(5/lo, 49), taylor(5/hi, 50)
    assert 0 < z0 <= z1 < 1
    a0 = (5+2*lo)/(5+2*hi-z0*(10+2*lo))
    a1 = (5+2*hi)/(5+2*lo-z1*(10+2*hi))
    assert Q('1.04668113') < a0 <= a1 < Q('1.04668114')
    assert Q('.01898407') < lo*z0*(1+a0*(1-z1))/4
    assert hi*z1*(1+a1*(1-z0))/4 < Q('.01898408')
    assert (5+2*lo)*z0/(4*hi) > Q('.03804')
    assert hi/2 < Q('.693148')
    assert Q(75, 64) - 5*hi/6 > Q('.01662')
    assert Q('1.2784733') - 5*hi/6 > Q('.12322')
    assert Q('1.2784733') * Q(49999, 50000) > Q('1.27844')
    assert Q(1, 2) + Q(2, 3) + Q(1, 2) == Q(5, 3)
    assert Q(1, 2) + Q(1, 3) - Q(5, 6) == 0
    for r in (Q(3, 2), 2, 16, 256, 1024, 8192):
        alpha = Q(6*r, 4*r-1)
        M = Q(3*r, 4*(r-1))
        assert M*(2/alpha-Q(1, r)) == 1
        assert M*(2/alpha+Q(1, r)-2) == -Q(1, 2)
        assert M > Q(3, 4)
        if r == 1024:
            assert M == Q(256, 341)
            assert Q('1.2784733') - hi/2*(Q(1, 2)+M) > Q('.41153')
            cost = Q('.693148')*(Q(1, 2)+M)
            for area, goal in ((Q(1), Q('.4115')), (Q(1, 2), Q('.0524')),
                               (Q(11, 16)**2, Q('.0174'))):
                assert (Q('1.2784733')-goal)**2 * area > cost**2
            assert Q(27, 64)-Q(5, 64) == Q(11, 32)
    def factor(n):
        return Q(3*(1+int(n % 2 == 0)), 4)*Q(5*(3+int(n % 4 == 0)), 16)
    assert sum(factor(n) for n in range(4))/4 == Q(75, 64)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    constants()
    periodic()
    print('Ramp and Haar constants enclosed. Local factors checked through W = 210.')
    print('Tilted moments checked. At r = 1024 the threshold exceeds 0.41153.')
    print('Deleted signed differences in finite Fourier test:', deletion())
    print('Balanced words, lengths 2 through 11:', sum(balanced(n) for n in range(2, 12)))
