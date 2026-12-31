"""Exact local and finite checks for the ordinary arithmetic midpoint."""

from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from check_rectangles import log_interval, triple


def margins():
    z, u = F(1, 8), F(7, 24)
    T = triple(z, u, True, 32768)/2 + triple(u, F(1, 3), False, 32768)
    assert z+3*u == 1 and 4*u > 1
    for v, target in [(F(1, 2), F(2139, 10000)), (F(489, 1000), F(468, 10000))]:
        assert 2 <= v/z <= 4 and 1 < (v-u)/z <= (v-z)/z <= 3
        f = 2*log_interval(v/z-1)[0]/v
        g = log_interval(u*(v-z)/(z*(v-u)))[1]/v
        margin = f-g-2*T/v
        print(v, "margin in millionths", int(10**6*margin))
        assert margin > target
    assert F(489, 1000)+F(1, 100) < F(1, 2)
    assert F(2139, 10000)**2 == F(4575321, 10**8)
    assert F(2, 10000) < F(1, 200)


def local_checks():
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        w = F(1, p-2)
        assert (F(p, p-1)**2 / p) / (1-F(1, (p-1)**2)) == w
        for h in range(1, p):
            allowed = [x for x in range(p) if (x*x-h*h) % p]
            for v in allowed:
                b = [int(x == v)-w*int(x in allowed) for x in range(p)]
                assert sum(b) == 0
                assert b[h] == b[p-h] == 0
                assert sum(map(abs, b)) <= 2
                assert sum(a*a for a in b) == len(allowed)*w*(1-w)
    print("local centering and normalized column factors checked")


def period_check():
    # Use an actual Selberg square and all products of two optional marks.
    primes = (5, 7, 11)
    period = prod(primes)
    D = 11
    divs = [d for d in range(1, D+1) if period % d == 0]
    for h in (1, 2, 11):
        g = {p: F(len({h % p, -h % p}), p) for p in primes}
        H = {d: prod(g[p]/(1-g[p]) for p in primes if d % p == 0) for d in divs}
        G = sum(H.values())
        coeff = {}
        for d in divs:
            den = prod(g[p]-1 for p in primes if d % p == 0)
            coeff[d] = sum(H[e] for e in divs if e*d <= D and gcd(e, d) == 1)/(G*den)
        assert coeff[1] == 1
        marks = [1, 5, 7, 35]
        gram = {(a, b): F() for a in marks for b in marks}
        for n in range(period):
            f = n*n-h*h
            weight = sum(coeff[d] for d in divs if f % d == 0)**2
            values = {l: prod(int(n % p == 0) - F(int(f % p != 0), p-2)
                              for p in (5, 7) if l % p == 0) for l in marks}
            for a, b in gram:
                gram[a, b] += weight*values[a]*values[b]
        assert gram[1, 1] == period/G
        for (a, b), value in gram.items():
            if a != b:
                assert value == 0
            else:
                assert value <= period/G*prod(F(1, p-2) for p in (5, 7) if a % p == 0)
    print("three complete periods and full centered Gram matrices checked")


def determinant_check():
    trials = 0
    for states in product(range(4), repeat=5):
        a, b, d, f = [states.count(i) for i in range(4)]
        # 0,1,2,3 encode PP, PS, SP, SS.
        def alt(i, j):
            return (i == 0)*(j == 1)-(i == 1)*(j == 0)
        total = sum(alt(x//2, y//2)*alt(x % 2, y % 2)
                    for i, x in enumerate(states) for j, y in enumerate(states) if i != j)
        assert total == 2*(a*f-b*d)
        trials += 1
    print(trials, "two-row determinant examples checked")


if __name__ == "__main__":
    margins()
    local_checks()
    period_check()
    determinant_check()
