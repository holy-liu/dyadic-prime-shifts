"""Exact finite checks for the last-draw and profile comparisons."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod


def dist(parts, r):
    """Draw by draw on bit masks, independent of the subset formula."""
    total = sum(parts)
    dp = {0: 1}
    yield F(0)
    for j in range(1, r+1):
        nxt = Counter()
        for mask, count in dp.items():
            for i, n in enumerate(parts):
                nxt[mask | (1 << i)] += count*n
        dp = nxt
        assert sum(dp.values()) == total**j
        yield F(dp[(1 << len(parts))-1], total**j)


def subsets(parts):
    for j in range(len(parts)+1):
        for s in combinations(parts, j):
            yield (-1)**j, F(sum(s), sum(parts))


def lower(t, r, a):
    """Integral from t for the lower half of r*(1-t)^(r-1) - a."""
    return (1-t)**r-F(1, 2**r)-a*(F(1, 2)-t) if 2*t < 1 else 0


def reflected(t, r, a):
    return F(1, 2**r)-t**r-a*(F(1, 2)-t) if 2*t < 1 else 0


def occupancy():
    count = 0
    for k in range(1, 9):
        for parts in {tuple(sorted(p)) for p in product((1, 2, 3), repeat=k)}:
            u = list(dist(parts, 14))
            s = list(subsets(parts))
            for r in range(1, 15):
                assert u[r] == sum(sign*(1-t)**r for sign, t in s)
                assert 0 <= u[r-1] <= u[r] <= 1
                assert (u[r] > 0) == (r >= k)
                if r == k:
                    assert u[r] == F(factorial(r)*prod(parts), sum(parts)**r)
                a = F(r, 2**(r-1))
                low = sum(sign * lower(t, r, a) for sign, t in s)
                high = sum(sign * reflected(t, r, a) for sign, t in s)
                assert low+(-1)**(k+1)*high == u[r]-a*(k == 1)
                count += 1
    print("Exact collection and complement identities:", count)


def integrate_terms(terms, lo, hi):
    return sum(c*(hi**(j+1)-lo**(j+1))/(j+1) for j, c in terms)


def square(terms):
    return [(i+j, c*d) for i, c in terms for j, d in terms]


def coefficients():
    # Integrate in s=1-t.
    for r in range(2, 129):
        a = F(r, 2**(r-1))
        c = 1-a
        main = [(r-1, r), (0, -a)]
        gamma = r-a
        mu = integrate_terms(main, F(1, 2), F(1))
        l = integrate_terms(square(main), F(1, 2), F(1))
        base = F(r*r, 2*r-1)
        assert gamma**2-2*c*gamma == r*(r-2)+1-c*c
        assert mu == 1-F(r+1, 2**r)
        assert l-2*c*mu == base-2+F(1, 2**(r-1))+a-a*a/2-base/2**(2*r-1)
        step = [(r, r+1), (r-1, -r)]
        assert integrate_terms(square(step), F(0), F(1)) == F(r, 4*r*r-1)
    print("Profile constants through rank 128")


def bonferroni(n, order):
    return sum((-1)**j * comb(n, j) for j in range(min(n, order)+1))


def local():
    """Compare direct enumeration, conditioning and tilting."""
    primes = (3, 5, 7, 11)
    mod = prod(primes)
    for n in range(51):
        for j in range(10):
            exact = int(n == 0)
            value = bonferroni(n, 2*j+2)
            assert exact <= value <= exact+comb(n, 2*j+3)
    masses = Counter()
    for n in range(mod):
        mask = tuple(p for p in primes if n % p == 0)
        masses[mask] += prod(F(p, p-1) for p in mask)
    mass = sum(masses.values())
    assert mass == mod * prod(1+F(1, p*(p-1)) for p in primes)
    for p in primes:
        assert sum(v for m, v in masses.items() if p in m)/mass == F(p, p*p-p+1)

    count = 0
    for h in (2, -2, 6, 10, 14, 18, 30, -66, 110, 210):
        work = [p for p in primes if h % p]
        cases = Counter()
        for n in range(mod):
            mask = tuple(p for p in primes if n % p == 0)
            hits = sum((n+h) % p == 0 for p in work)
            cases[mask] += bonferroni(hits, 2)
        for mask, v in cases.items():
            cond = [F(1, p-1) for p in work if p not in mask]
            theory = 1-sum(cond)+sum(a*b for a, b in combinations(cond, 2))
            density = prod(F(1, p) if p in mask else 1-F(1, p) for p in primes)
            assert v == mod * density * theory
            count += 1
    print("Conditional sieve checks over a full period:", count)


if __name__ == "__main__":
    occupancy()
    coefficients()
    local()
