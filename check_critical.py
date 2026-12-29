"""Exact finite checks for the comparison at individual nonzero shifts."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod


def logarithm(x):
    y = (x-1) / (x+1)
    assert 0 < y < 1
    k = 24
    low = 2*sum(y**(2*i+1)/(2*i+1) for i in range(k))
    return low, low + 2*y**(2*k+1)/((2*k+1)*(1-y*y))


def exponents():
    a, b = logarithm(F(2))
    lo, hi = 1/b, 1/a
    c, d = logarithm(lo)[0], logarithm(hi)[1]
    assert hi < F(1442696, 10**6)
    assert c > F(366512, 10**6)
    assert F(86071332055, 10**12) < 1-hi+lo*c <= 1-lo+hi*d < F(86071332056, 10**12)
    print("Support exponent in (0.086071332055, 0.086071332056)")


def blocks(n):
    out = []
    d = 2
    while d*d <= n:
        b = 1
        while n % d == 0:
            b *= d
            n //= d
        if b > 1:
            out.append(b)
        d += 1
    if n > 1:
        out.append(n)
    return out


def unitary(n):
    for d in range(1, isqrt(n)+1):
        if n % d == 0 and gcd(d, n//d) == 1:
            yield d
            if n != d*d:
                yield n//d


def tuple_test():
    total = 0
    for n in range(1, 601):
        b = blocks(n)
        u = list(unitary(n))
        assert len(set(u)) == 2**len(b) == len(u)
        # The first and third factors carry a sign.
        intervals = [(0, isqrt(n)), (1, n), (isqrt(n)//2, 3*isqrt(n))]
        direct = prod(sum((-1)**(power*len(blocks(d))) for d in u if l < d <= r)
                      for (l, r), power in zip(intervals, (1, 0, 1)))
        grouped = 0
        count = 0
        for assignment in product(range(8), repeat=len(b)):
            cell = [1]*8
            sign = 1
            for pp, t in zip(b, assignment):
                cell[t] *= pp
                if (t & 5) in (1, 4):
                    sign = -sign
            ds = [prod(cell[t] for t in range(8) if t & mask) for mask in (1, 2, 4)]
            assert all(d in u for d in ds)
            assert sign == (-1)**(len(blocks(ds[0]))+len(blocks(ds[2])))
            if all(l < d <= r for d, (l, r) in zip(ds, intervals)):
                grouped += sign
            count += 1
        assert grouped == direct and count == len(u)**3
        total += count
    print("Three-divisor factorizations:", total)


def sieve_test():
    # Compare each class condition with a complete average over the unit classes.
    primes = [3, 5, 7, 11]
    modulus = prod(primes)
    units = [a for a in range(modulus) if gcd(a, modulus) == 1]
    checks = 0
    for h in [-31, -14, -1, 2, 6, 22, 35, 83]:
        allowed = [p for p in primes if h % p]
        for n in range(1, 105):
            probs = [F(int(n % p != 0), p-1) for p in allowed]
            for k in (0, 2, 4):
                bound = sum((-1)**j * sum(prod(c) for c in combinations(probs, j))
                            for j in range(k+1))
                actual = sum(all((n*a-h) % p != 0 for p in allowed) for a in units)
                assert F(actual, len(units)) == prod(1-p for p in probs) <= bound
                if k == 4:
                    assert F(actual, len(units)) == bound
                checks += 1
    print("Sieve checks with normalized unit classes:", checks)


def ordinary_square():
    # A complete period verifies the lcm densities and the signed cross terms.
    ds = list(range(2, 11))
    modulus = 1
    for d in ds:
        a = d*prod(p for p in range(2, d+1) if d % p == 0 and
                   all(p % r for r in range(2, isqrt(p)+1)))
        modulus *= a//gcd(modulus, a)
    assert modulus <= 1000000
    predicted = F(0)
    for d, e in product(ds, repeat=2):
        g = gcd(d, e)
        a, b = d//g, e//g
        if gcd(g, a*b) > 1:
            continue
        m = g*a*b
        phi = sum(gcd(k, m) == 1 for k in range(1, m+1))
        predicted += (-1)**(len(blocks(a))+len(blocks(b))) * F(phi, m*m)
    values = [0]*modulus
    for d in ds:
        sign = (-1)**len(blocks(d))
        for n in range(0, modulus, d):
            if gcd(d, n//d) == 1:
                values[n] += sign
    assert F(sum(t*t for t in values), modulus) == predicted
    print("Signed square over complete period:", modulus)


if __name__ == "__main__":
    exponents()
    tuple_test()
    ordinary_square()
    sieve_test()
