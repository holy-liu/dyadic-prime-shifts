"""Finite checks for MARKED_ORIGIN, GRID_ORDERS, PRIME_GRIDS and GRID_TABLES.

Python 3.10+ with assertions on. The examples use the cutoff 29 and
finite factor sets. They do not test an asymptotic threshold.
"""

from itertools import product
from math import isqrt, lcm

from check_rectangles import F, log_interval, triple


def certify():
    z, b, D = F(1, 8), F(7, 24), F(498, 1000)
    assert z + 3*b == 1 and D+F(1, 1000) < F(1, 2)
    assert 2 < D/z < 4 and 1 < (D-b)/z < D/z-1 < 3
    f = 2*log_interval(D/z-1)[0]/D
    g = log_interval(b*(D-z)/(z*(D-b)))[1]/D
    # The integrand decreases on each interval. Use outward left sums.
    t = triple(z, b, True, 32768)/2 + triple(b, F(1, 3), False, 32768)
    lower = f-g-4*t*F(125, 124)
    print("Sieve margin in millionths >=", (lower*10**6)//1)
    assert lower > F(179, 1000)


def least_factors(limit):
    a = list(range(limit+1))
    for p in range(2, isqrt(limit)+1):
        if a[p] == p:
            for i in range(p*p, limit+1, p):
                if a[i] == i:
                    a[i] = p
    return a


def order(x, p, a):
    n = t = p-1
    while t > 1:
        q = a[t]
        if n % q == 0 and pow(x, n//q, p) == 1:
            n //= q
        t //= q
    assert pow(x, n, p) == 1
    return n


def periods(a):
    for B in (5, 9, 13, 65, 121):
        b = 2*lcm(*range(1, B+1, 2))
        counts = [0, 0, 0, 0, 0]
        for p in range(3, 50000, 2):
            if a[p] != p:
                continue
            v = pow(2, b, p)
            if p <= B and p % 8 == 5:
                assert v == p-1
            if v in (1, p-1):
                counts[int(v == 1)] += 1
                assert pow(v, 5, p) == v
                continue
            k = order(v*v % p, p, a)
            assert k > 1
            if k*k > B:
                counts[2] += 1
            elif k & (k-1) == 0:
                counts[3] += 1
                assert p % 16 == 1
                assert all(pow(v, t, p) != 1 for t in range(1, 16, 2))
            else:
                counts[4] += 1
                while k % 2 == 0:
                    k //= 2
                q = a[k]
                power = q
                while power <= B:
                    power *= q
                assert (p-1) % power == 0
        print("Order groups at B =", B, counts)


def grids(X, a, sign):
    L = (X.bit_length()-1)//2
    A, B = range(1, L//2+1), range(L//2+1, L+1)
    shifts = {(i, j): sign*((1 << j)-(1 << i)) for i in A for j in B}
    assert len(set(shifts.values())) == len(shifts)
    origins = blocks = packs = 0
    for y in range(X+2*isqrt(X), 2*X-2*isqrt(X)):
        s = a[y]
        d = y//s
        if s not in (3, 5, 7, 11) or a[d] != d:
            continue
        origins += 1
        rough = {e for e, h in shifts.items() if a[y+h] >= 29}
        primes = {e for e in rough if a[y+shifts[e]] == y+shifts[e]}
        row = {i: {j for u, j in rough if u == i} for i in A}
        col = {j: {i for i, v in rough if v == j} for j in B}
        cost = sum(sum(len(col[l]) for l in row[i]) +
                   sum(len(row[k]) for k in col[j]) for i, j in rough)
        assert cost == 2*sum(len(row[i])*len(col[j]) for i, j in rough)

        choices = []
        for i, j in sorted(primes):
            assert y+shifts[i, j]+sign*(1 << i) == y+sign*(1 << j)
            assert y+shifts[i, j]-sign*(1 << j) == y-sign*(1 << i)
            for k, l in product(sorted(col[j]-{i}), sorted(row[i]-{j})):
                if (k, j) not in primes or (i, l) not in primes or (k, l) in rough:
                    continue
                z = y+shifts[i, j]+shifts[k, l]
                assert z == y+shifts[k, j]+shifts[i, l]
                if a[z] >= 29:
                    continue
                choices.append((i, j, k, l))
        blocks += len(choices)
        used_a, used_b, used_p = set(), set(), set()
        for i, j, k, l in choices:
            if {i, k} & used_a or {j, l} & used_b:
                continue
            if any(u in used_a for v in (j, l) for u in col[v]):
                continue
            if any(v in used_b for u in (i, k) for v in row[u]):
                continue
            used_a.update((i, k))
            used_b.update((j, l))
            used_p.update(((i, j), (k, j), (i, l)))
        assert set(product(used_a, used_b)) & rough == used_p
        packs += int(len(used_p) >= 6)

    print("Sign", sign, "origins, blocks, two-block selections",
          origins, blocks, packs)
    assert blocks > 0 and packs > 0


def table(sign, i, j, k, l, first, second):
    """Check one explicit table in each direction with independent trial division."""
    X = 1 << 22

    def least(n):
        return next((u for u in range(2, isqrt(n)+1) if n % u == 0), n)

    assert all(least(p) == p for p in first+second)
    assert max(first) < min(second)
    assert i != k and j != l and 1 <= min(i, k) <= max(i, k) <= 5
    assert 6 <= min(j, l) <= max(j, l) <= 11
    ys = sorted(s*t for s, t in product(first, second))
    assert X+2*isqrt(X) <= ys[0] and ys[-1] < 2*X-2*isqrt(X)
    assert min(w-y for y, w in zip(ys, ys[1:])) > 4*isqrt(X)

    def h(u, v):
        return sign*((1 << v)-(1 << u))

    outputs = set()
    for y in ys:
        assert least(y+h(k, l)) < 29 and least(y+h(i, j)+h(k, l)) < 29
        for u, v in ((i, j), (k, j), (i, l)):
            n = y+h(u, v)
            assert least(n) == n
            outputs.add(n)
    assert len(outputs) == 12
    print("Sign", sign, "table origins", ys, "distinct prime outputs", len(outputs))


if __name__ == "__main__":
    certify()
    X = 1 << 18
    factors = least_factors(2*X+1)
    periods(factors)
    for sigma in (-1, 1):
        grids(X, factors, sigma)
    table(-1, 1, 7, 3, 11, (971, 1321), (4657, 5077))
    table(1, 3, 9, 1, 11, (137, 151), (33617, 46567))
