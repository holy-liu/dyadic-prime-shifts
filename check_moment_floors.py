"""Rational checks for the matrix estimate and even-moment lower bounds."""
from collections import Counter
from fractions import Fraction as F
from math import comb, factorial, gcd, lcm, prod

from check_cells import SCALE, tail
from check_clipping import primes, ord2


def binary():
    for m in range(1, 51):
        for j in range(m + 1):
            assert comb(2*m, 2*j) <= comb(m, j)*(2*m-1)**j
    count = 0
    coeff = {0: 2}
    letters = [s*2**j for s in (1, -1) for j in range(9)]
    for degree in range(1, 5):
        keys = set(coeff)
        keys.update(x + t for x in coeff for t in letters)
        for k in keys:
            if k:
                low = abs(k) & -abs(k)
                assert k - low in coeff or k + low in coeff
                count += 1
        coeff = {k: (k*k + 9*k + 3) % 11 - 5 for k in keys}
        diff = Counter()
        for k, a in coeff.items():
            for j, b in coeff.items():
                diff[k-j] += a*b
        assert sum(v*v for v in diff.values()) <= (
            6**degree * sum(a*a for a in coeff.values()))**2
    return count


def moments(fixed, r, weights):
    # Translate the first exponent of the first difference to 0.
    # The relative offset of the second pair is free modulo r.
    assert all(r % ord2(p) == 0 for p in fixed)
    phi = prod(p-1 for p in fixed)
    c = prod(F(p, p-1) for p in fixed)
    occ = [[(2**t-1) % p for t in range(r)] for p in fixed]
    table = [[[pow(2, j, p)*x % p for j in range(r)] for x in a]
             for p, a in zip(fixed, occ)]
    first = sum(weights[t]*prod(p-1-bool(a[t]) for p, a in zip(fixed, occ))
                for t in range(r))
    second = 0
    for t, x in enumerate(weights):
        for u, y in enumerate(weights[:t+1]):
            local = [1]*r
            for p, a, ds in zip(fixed, occ, table):
                if not (a[t] and a[u]):
                    b = p-1-bool(a[t]+a[u])
                    local = [z*b for z in local]
                else:
                    b, at = p-3, a[t]
                    local = [z*(b+int(au == at)) for z, au in zip(local, ds[u])]
            second += x*y*sum(local)*(1 if u == t else 2)
    return c*first/(r*phi), c**2*second/(r**3*phi)


def direct():
    checked = 0
    for ps in ([3], [5], [3, 5], [3, 7], [3, 5, 7], [5, 13], [3, 7, 13]):
        r = lcm(*(ord2(p) for p in ps))
        u = prod(ps)
        phi = prod(p-1 for p in ps)
        weights = [gcd(t, r)**2 + 1 for t in range(r)]
        diffs = [(2**i*(2**t-1) % u, w)
                 for i in range(r) for t, w in enumerate(weights)]
        values = [F(u, phi*r*r)*sum(w for d, w in diffs if gcd(a+d, u) == 1)
                  for a in range(u) if gcd(a, u) == 1]
        assert len(values) == phi
        assert moments(ps, r, weights) == (
            sum(values)/phi, sum(y*y for y in values)/phi)
        checked += phi
    return checked


def period():
    ps = primes(50000)
    r = 120
    orders = {p: ord2(p) for p in ps}
    fixed = [p for p in ps if r % orders[p] == 0]
    other = [p for p in ps if r % orders[p]]
    assert fixed == [3, 5, 7, 11, 13, 17, 31, 41, 61, 151, 241, 331, 1321]
    assert lcm(*(orders[p] for p in fixed)) == r
    ar = tail(other, orders, r, 200000)
    weights = [sum(g*b for g, b in ar.items() if t % g == 0)
               for t in range(r)]
    co = F(49998, 49999*SCALE)
    m, q = moments(fixed, r, weights)
    return m*co, q*co**2


def fixed(v, places):
    t = int(v*10**places)
    return f"{t//10**places}.{t%10**places:0{places}d}"


def thresholds(q):
    lo = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(30))
    hi = lo + F(9, 2*61*3**61)
    beta = F("1.278488746030")
    rho = F(5, 11)
    t = 4*q/rho
    assert q > F("1.635895084790")
    assert t > F("14.39587674")
    floors = [t**j/rho**(j-1) - rho*factorial(2*j)*hi**(2*j)
              for j in range(1, 5)]
    assert all(x > F(y) for x, y in zip(floors, [
        "12.64877487", "415.63957", "12116.78", "207319.48"]))
    assert 4*(beta-F("0.06305765"))**2/rho > 13
    assert 4*(beta-F("0.07493803"))**2/rho - 2*rho*hi**2 > 11
    eig = 2*F("2.0665040307")/(hi*hi*rho)-rho
    assert eig > F("4.27672767")
    print("Sifted threshold >", fixed(t, 8), "eigenvalue >", fixed(eig, 8))
    print("U2 U4 U6 U8 >", *(fixed(x, 8) for x in floors))
    print("Conditional P bounds > 0.06305765 0.07493803")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("Binary reductions", binary(), "direct unit classes", direct())
    m, q = period()
    print("Period 120 lower sums", fixed(m, 12), fixed(q, 12))
    thresholds(q)
