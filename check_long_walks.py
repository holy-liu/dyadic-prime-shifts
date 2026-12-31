"""Finite consistency checks for the long-walk notes, using exact arithmetic."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, lcm, prod


def check_exponents():
    a = 2 - Q('2.40001') * Q('0.501')
    assert a > Q('0.797') and a * Q('0.14') > Q('0.110')
    assert Q('0.4') * Q('2.40001') < 1
    assert 3 / (3 * Q('0.86') - 1) < 2
    for i in range(399, 501):
        s, d = Q(i, 1000), Q(1, 1000)
        loss = (Q('1.5') - 2*s + 2*d) + (s+d-1)
        assert loss == Q('0.5') - s + 3*d
        assert loss <= Q('0.104') < Q('0.110')
    assert Q(5, 100) < Q('0.79')
    for k in range(1, 16):
        assert sum(comb(2*k, i)**2 for i in range(2*k+1)) == comb(4*k, 2*k)
        assert comb(4*k, 2*k) >= 2*comb(4*k-4, 2*k-2)
    print('Height and bandwidth margins checked on 102 bands')


def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def check_poles():
    total = 0
    for b in range(1, 11):
        R = 2*((1 << b)-1)
        primes = list(factors(R))
        M = prod(primes)
        phi = prod(p-1 for p in primes)
        for q in range(1, R+1):
            if R % q == 0:
                assert (M % q == 0) == (prod(factors(q)) == q)
        for x in range(R):
            # Sum of the reduced-frequency coefficients including the factor 1/2.
            expansion = Q(1, 2) * prod(
                1-Q(p-1 if x % p == 0 else -1, p-1) for p in primes)
            assert expansion == (Q(M, 2*phi) if gcd(x, M)==1 else 0)
            total += 1
        assert all((2**(i+b)-2**i) % M == 0 for i in range(1, 30))
    print('Periodic pole samples', total)


def check_sieve():
    tested = 0
    for shifts in [(0, 2, 6, 8), (0, 6, 12, 18), (0, 4, 10, 16)]:
        for z in (2, 5, 13, 17):
            primes = [2, 3, 5, 7, 11, 13, 17]
            rho = {p: len({-t % p for t in shifts[:3+int(p <= z)]})
                   for p in primes}
            if any(rho[p]==p for p in primes):
                continue
            D = 52
            b = [d for d in range(1, D+1) if prod(primes) % d == 0]
            a = lambda d: prod((Q(rho[p], p) for p in factors(d)), start=Q(1))
            g = {d: prod((Q(rho[p], p-rho[p]) for p in factors(d)), start=Q(1))
                 for d in b}
            G = sum(g.values())
            lam = {d: (-1)**len(list(factors(d))) * sum(g[t] for t in b if t % d == 0)
                   / (a(d)*G) for d in b}
            assert lam[1] == 1
            for t in b:
                assert abs(lam[t]) <= g[t]/a(t)
                assert sum(lam[d]*a(d) for d in b if d%t==0) == (
                    (-1)**len(list(factors(t))) * g[t]/G)
            assert sum(lam[d]*lam[e]*a(lcm(d, e)) for d in b for e in b) == 1/G
            tested += 1
    assert tested >= 8
    print('Selberg squares', tested)


def check_extreme_steps():
    # In the finite group modulo M, the two independent class draws equal
    # their deterministic class representatives. The 2 sign choices per edge
    # may be made before sampling the matching.
    b = 3
    M = 14
    low = range(1, 13)
    high = range(13, 25)
    laws = []
    for perm in permutations(range(b)):
        for signs in product((-1, 1), repeat=b):
            raw = Counter(signs[i%b]*(2**j - 2**i) % M
                          for i in low for j in high if j%b == perm[i%b])
            simple = Counter(signs[s]*(2**(perm[s]+b)-2**(s+b)) % M
                             for s in range(b))
            assert raw == Counter({x: 16*y for x, y in simple.items()})
            laws.append(simple)
    assert len(laws) == factorial(b)*2**b

    def convolve(u, v):
        out = Counter()
        for x, a in u.items():
            for y, d in v.items():
                out[(x+y)%M] += a*d
        return out

    for u in laws:
        for v in laws:
            assert convolve(u, v) == convolve(v, u)
    # A mixture of laws, before and after convolution.
    left, right = sum(laws[:29], Counter()), sum(laws[29:], Counter())
    assert convolve(left, right) == sum(
        (convolve(u, v) for u in laws[:29] for v in laws[29:]), Counter())
    print('Signed matching laws', len(laws), 'ordered compositions', len(laws)**2)


def check_walks():
    X = 1 << 30
    low = (1, 3, 5, 7)
    high = (9, 11, 13, 15)
    q, p, r = 1074399749, 1074408317, 1074443099
    assert 1 <= min(low) and max(low) <= 7 < min(high) and max(high) <= 15
    sites = {}
    for i, j in product(range(5), repeat=2):
        for a in combinations(low, i):
            for b in combinations(high, j):
                value = q+sum(2**x for x in b)-sum(2**x for x in a)
                assert X < value < 2*X and value not in sites
                sites[value] = (a, b)
    balanced = {v for v, (a, b) in sites.items() if len(a)==len(b)}
    assert len(sites)==256 and len(balanced)==70
    assert sites[p]==((3, 7), (9, 13))
    assert sites[r]==(low, high)

    def smallest(n):
        return next((t for t in range(2, isqrt(n)+1) if n%t == 0), n)

    divs = {v: smallest(v) for v in balanced}
    assert {n for n, t in divs.items() if n==t}=={q, p, r}
    assert max(t for n, t in divs.items() if n!=t)==11743
    count = passing = 0
    seen = {q}
    for a in permutations(low):
        for b in permutations(high):
            t = q
            for j, (u, v) in enumerate(zip(a, b), 1):
                t += 2**v-2**u
                assert t in balanced
                seen.add(t)
                if t == p:
                    assert j == 2
                    passing += 1
            assert t==r
            count += 1
    assert seen == balanced and count==factorial(4)**2 and passing==factorial(2)**4
    print('Three primes in 70 balanced sites, orderings', count, 'through the middle', passing)


if __name__ == '__main__':
    check_exponents()
    check_poles()
    check_sieve()
    check_extreme_steps()
    check_walks()
