"""Finite checks for the sifted multiplier and two numerical margins."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from check_ellipse import exp_minus, fixed


def modes():
    count = 0
    for w, z, q in product((2, 6, 10, 30), range(1, 10), range(2, 17)):
        if gcd(z, w*q) != 1 or gcd(w, q) != 1:
            continue
        for g in (1, 7, 11):
            if gcd(g, w) != 1:
                continue
            for r in range(w):
                for h in (-13, -1, 5):
                    x = (-h*pow(w*z, -1, q)*w+r*pow(g*z*q, -1, w)*q) % (w*q)
                    assert (z*x+h) % q == 0 and (g*z*x-r) % w == 0
                    count += 1
    return count


def overlap():
    count = 0
    for primes in ((2,), (2, 3), (2, 3, 5), (2, 3, 5, 7)):
        w = prod(primes)
        units = [a for a in range(w) if gcd(a, w) == 1]
        for h in range(w):
            prob = F(sum(gcd(a-h, w) == 1 for a in units), len(units))
            assert prob == prod(F(p-2, p-1) for p in primes if h % p)
            for j in range(1, len(primes)+1):
                tail = primes[j:]
                assert prob <= (prod(F(p-2, p-1) for p in tail)
                                + sum(F(1, p-1) for p in tail if h % p == 0))
                count += 1
    return count


def powers():
    count = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        order = next(i for i in range(1, p) if pow(2, i, p) == 1)
        assert 2**order >= p+1
        for length in (2, 5, 17, 67, 102):
            occ = Counter(pow(2, i, p) for i in range(11, 11+length))
            for h in range(p):
                assert occ[h] <= (length+order-1)//order
                count += 1
    return count


def translations():
    # Test the exact separation into equal and unequal output frequencies.
    cases = 0
    for n in (3, 4, 5):
        band = Counter(sign*(2**j-2**i)
                       for i in range(1, n+1) for j in range(n+1, 2*n+1)
                       for sign in (-1, 1))
        for p in (band, Counter(a+b for a in band for b in band)):
            p.pop(0, None)
            assert p[0] == 0
            for shifts in ((0, 3, 5), (0, -2, 4, 14), (-24, 32)):
                b = {h: (-1)**i*(i+2) for i, h in enumerate(shifts)}
                q = Counter()
                for h, k in product(shifts, p):
                    q[k+h] += b[h]*p[k]
                local = lambda x: prod(F(t-2, t-1) for t in (2, 3, 5) if x % t)
                value = sum(q[k]**2*local(k) for k in q)
                main = sum(b[h]**2*p[k]**2*local(k+h)
                           for h in shifts for k in p)
                err = sum(abs(b[h]*b[j])*p[k]*p[k+h-j]
                          for h, j in product(shifts, repeat=2) if j != h
                          for k in p)
                assert abs(value-main) <= err
                cases += 1
    return cases


def margins():
    lo = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(30))
    hi = lo + F(9, 2*61*3**61)
    low_n = lo*exp_minus(5/lo, 61)/4
    high_n = hi*exp_minus(5/hi, 62)/4
    beta = F("1.278488746030")
    theta, rho = F(6, 11), F(5, 11)
    lower = beta-F(5, 2)*rho+theta*low_n
    upper = high_n*(1+rho*(5/lo+F(3, 2))*4096/4095)
    assert lower > F("0.1472557053") and upper < F("0.0312452623")
    assert 1/(5*rho) == F("0.44") and 1/(5*rho)**3 == F("0.085184")
    assert lower-F("0.0340367") > F("0.1132190053")
    assert F("0.0340367")-upper > F("0.0027914377")
    assert lower-upper > F("0.1160104430")
    print("Lower margin >", fixed(lower, 12))
    print("Upper offset < 0.0312452623")
    print("Conditional P >", fixed(lower-F("0.0340367"), 12))
    print("Deleted-shift allowances >", fixed(F("0.0340367")-upper, 12),
          fixed(lower-upper, 12))


if __name__ == "__main__":
    print("Two congruences", modes(), "unit factors", overlap())
    print("Order tests", powers(), "translated arrays", translations())
    margins()
