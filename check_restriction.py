"""Exact tests for the sparse prime restriction and the shift convolution."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm


def mobius(n):
    p, value = 2, 1
    while p * p <= n:
        if n % p == 0:
            n //= p
            value = -value
            if n % p == 0:
                return 0
        p += 1
    return -value if n > 1 else value


@lru_cache(maxsize=None)
def divisors(q):
    return [d for d in range(1, q + 1) if q % d == 0]


def ram(q, n):
    return sum(d * mobius(q // d) for d in divisors(q) if n % d == 0)


def projection():
    # Test two rational divisor functions. The identities are linear in
    # their coefficients and make no assumption on the logarithms.
    z, b = 10, 3
    per = lcm(*range(1, z + 1))
    cols, coefs = [], []
    for u in (1, 2):
        a = {d: mobius(d) * (z + 1 - d) ** u for d in range(1, z + 1)}
        beta = {q: sum(F(a[d], d) for d in a if d % q == 0)
                for q in range(1, z + 1)}
        full = [sum(a[d] for d in a if n % d == 0) for n in range(per)]
        tab = [[beta[q] * ram(q, n) for q in beta] for n in range(per)]
        assert all(full[n] == sum(row) for n, row in enumerate(tab))
        cols.append([sum(row[b:]) for row in tab])
        coefs.append({q: beta[q] for q in beta if q > b and beta[q]})
    tested = 0
    for w in (1, 2, 3, 5, 6, 10, 15, 30):
        assert per % w == 0 and mobius(w)
        for h in (-11, -3, 0, 1, 4, 7, 10, 19):
            for r in range(w):
                mean = sum(cols[0][n] * cols[1][(n + h) % per]
                           for n in range(r, per, w)) / per
                pred = F(0)
                for q, t in product(*coefs):
                    j, k = gcd(w, q), gcd(w, t)
                    if q // j == t // k:
                        pred += (coefs[0][q] * coefs[1][t] * ram(j, r)
                                 * ram(k, r + h) * ram(q // j, h) / w)
                assert pred == mean, (w, r, h)
                tested += 1
    return 2 * per, tested


def collision():
    # At a coincident root, every positive valuation has a positive partner.
    tested = 0
    for p in (2, 3, 5, 7, 11):
        mod = p ** 3
        for k in range(-14, 15):
            count = Counter((n % p == 0, (n + k) % p == 0)
                            for n in range(mod))
            assert count[True, True] == (mod // p if k % p == 0 else 0)
            for f, g in product(range(5), repeat=2):
                v = (count[True, False] * f + count[False, True] * g
                     + count[True, True] * f * g)
                assert v * p <= mod * (5 * f + g)
                tested += 1
    return tested


def gap():
    tests = 0
    for i, j in product(range(41), repeat=2):
        a, b = F(i, 20), F(j, 20)
        c, d = 1 - a*a/2, 1 - b*b/2
        assert a*b <= (a*a + b*b)/2 - (c-d)**2/8
        assert (1 + i + j)**2 - (1 + 2*i)*(1 + 2*j) == (i-j)**2
        tests += 1
    return tests


def shifts():
    checks = 0
    for lo, hi in product(range(2, 7), range(2, 7)):
        a = [2**i for i in range(1, lo + 1)]
        b = [2**i for i in range(lo + 1, lo + hi + 1)]
        diffs = {sign * (j-i) for i, j, sign in product(a, b, (-1, 1))}
        assert len(diffs) == 2*lo*hi
        weights = {h: (5*h + 9) % 13 - 6 for h in range(-19, 18)}
        coeffs = Counter()
        for d, (h, v) in product(diffs, weights.items()):
            coeffs[d+h] += v
        overlap = Counter(x-y for x, y in product(diffs, repeat=2))
        assert sum(v*v for v in coeffs.values()) == sum(
            weights[h]*weights[k]*overlap[k-h]
            for h, k in product(weights, repeat=2))
        error = {k: abs((13*k + 17) % 11 - 5) if k else 0 for k in coeffs}
        lhs = sum(error[d+h]*weights[h] for d, h in product(diffs, weights))
        assert lhs == sum(error[k]*v for k, v in coeffs.items())
        assert lhs*lhs <= sum(v*v for v in error.values()) * sum(
            v*v for v in coeffs.values())
        checks += 1
    return checks


if __name__ == "__main__":
    n, m = projection()
    print("Ramanujan expansions", n, "restricted period means", m)
    print("Local valuation tests", collision(), "frequency gaps", gap())
    print("Dyadic translated convolutions", shifts())
