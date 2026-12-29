"""Exact finite tests for the comparison on odd composites."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, prod

from check_unitary import divs, factor, mu, phi


def expansion(coeff):
    """Coefficients of c_q in a formal sum of odd unitary divisor tests."""
    out = defaultdict(F)
    for d, x in coeff.items():
        assert d % 2 == 1
        for a in divs(d):
            if mu(a):
                for q in divs(a*d):
                    out[q] += F(x * mu(a), a*d)
    return dict(out)


def ram(q, n):
    return sum(d * mu(q // d) for d in divs(gcd(q, n)))


def direct(coeff, n):
    return sum(x for d, x in coeff.items() if n % d == 0 and gcd(d, n // d) == 1)


@lru_cache(None)
def local(p, a, b, h):
    """Enumerate a whole prime-power period. Exponent 0 imposes no test."""
    period = p ** (max(a, b) + 1)

    def exact(x, v):
        return not v or (x % (p**v) == 0 and x % (p**(v+1)) != 0)

    return F(sum(exact(x, a) and exact(x+h, b) for x in range(period)), period)


def pair(d, e, h):
    a, b = factor(d), factor(e)
    return prod(local(p, a.get(p, 0), b.get(p, 0), h) for p in a.keys() | b.keys())


def periods():
    count = 0
    for T in (7, 15, 29, 41):
        c = {d: (-1)**len(factor(d)) * (T+1-d) for d in range(1, T+1, 2)}
        f = {d: 1 + (d * 13) % 29 for d in range(1, T+3, 2)}
        a, b = expansion(c), expansion(f)
        for q, x in a.items():
            block = prod(p for p, k in factor(q).items() if k >= 2)
            if x:
                assert q // block <= T
        for n in range(1, 240):
            assert direct(c, n) == sum(x * ram(q, n) for q, x in a.items())
        for h in (0, 2, -2, 4, 6, -10, 18, -30, 42, 90, 210, 600, 2**16-2**3):
            crt = sum(x * y * pair(d, e, h) for d, x in c.items() for e, y in f.items())
            spectral = sum(x * b.get(q, 0) * ram(q, h) for q, x in a.items())
            assert spectral == crt
            count += 1
    print("Two unitary tests by complete local periods:", count)


def signed_norms():
    count = 0
    for q in range(1, 160, 2):
        for L in range(2, 39):
            K = L // 2
            v = [L-K] * K + [-K] * (L-K)
            fibers = defaultdict(int)
            powers = [pow(2, i, q) for i in range(1, L+1)]
            for x, w in zip(powers, v):
                fibers[x] += w
            all_freq = q * sum(n * n for n in fibers.values())
            unit_freq = sum(a*b*ram(q, x-y)
                            for x, a in fibers.items() for y, b in fibers.items())
            assert 0 <= unit_freq <= all_freq <= 2*q*K*(L-K)*L
            count += 1
    print("Signed residue norms for odd q through 159:", count)


def artificial(n):
    """Use additive integer heights instead of logarithms for an exact test."""
    def height(d):
        return sum(k * p.bit_length() for p, k in factor(d).items())

    t = height(n)
    val = 0
    for d in range(1, isqrt(n)+1):
        if n % d or gcd(d, n // d) != 1:
            continue
        for a in (d, n // d) if d*d != n else (d,):
            val += (-1)**len(factor(a)) * max(0, t-2*height(a))
    return F(val, t)


def reflection():
    N = 8192
    d, f, v = {}, {}, {}
    counts = defaultdict(int)
    for n in range(N+1, 2*N, 2):
        k = len(factor(n))
        d[n] = artificial(n)
        f[n] = int(k == 1)  # Includes higher powers in this finite identity.
        v[n] = d[n] if k % 2 == 0 else 0
        assert f[n] + v[n] == d[n]
        if v[n]:
            counts[1 if v[n] > 0 else -1] += 1
    assert min(counts[1], counts[-1]) > 0

    def corr(x, y, h):
        return sum(x[n] * y.get(n+h, 0) for n in x)

    v0 = {n: z for n, z in v.items() if z}
    for h in (0, 2, 6, -6, -18, 60, 62, 126, -254):
        assert corr(v0, v0, h)-corr(f, f, h) == (
            corr(d, d, h)-corr(d, f, h)-corr(f, d, h)
        )
    signed = {2: 3, 4: 3, 8: -2, 16: -2, 32: -2}
    sums = defaultdict(F)
    for r, a in signed.items():
        for n, x in v0.items():
            sums[n+r] += a*x
    lhs = sum(z*z for z in sums.values())
    rhs = sum(a*b*corr(v0, v0, r-s) for r, a in signed.items() for s, b in signed.items())
    assert lhs == rhs
    print("Pair reflection and signed square with integer heights through", 2*N-1)


if __name__ == "__main__":
    periods()
    signed_norms()
    reflection()
