"""Rational checks for prime paths through the same vertex.

Python 3.10+, standard library, assertions enabled. The support lines
for the input polygon are verified by check_bidirectional.py.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, lcm, prod

from check_bidirectional import vertices




def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def data(e, den, j):
    # Powers (degree 1 through 3) and squared modulus, elevated to
    # Bernstein degree 3 with common denominator 3 den^3.
    v = (3-j)*[e[0]]+j*[e[1]]
    a, b, c = v
    first = tuple(sum(k)*den**2 for k in zip(*v))
    pairs = [(a, b), (b, c), (a, c)]
    second = tuple(sum(k)*den for k in zip(*(mul(x, y) for x, y in pairs)))
    norm = sum(x*u+y*v for (x, y), (u, v) in pairs)*den
    third = tuple(3*t for t in mul(a, mul(b, c)))
    return first, second, third, norm


def start(e, f, den):
    # Matrix entries (top left, twice off diagonal, bottom right)
    # scaled by 2000*(3 den^3)^2*3.
    size = 3*den**3
    rows = []
    for j, k in product(range(4), repeat=2):
        a, b, c, x = data(e, den, j)
        r, s, t, y = data(f, den, k)
        u = mul(a, r)[0]
        v, w = mul(b, s)
        g, h = mul(c, t)
        for i in range(4):
            # Bernstein coefficients of 1,t,t^2,t^3 are (3,i,C(i,2),3*[i=3])/3.
            tri = i*(i-1)//2
            d2 = size*(3*x+tri*y)
            m = i*u
            for l in range(3):
                p2 = 290*l*tri
                p3 = 4260*int(i == 3 and l == 2)
                rows.append((214*d2+426*m+p2*v+p3*g, p2*w+p3*h,
                             63*d2+124*m))
    return rows


def good(k):
    a, b, c = k
    return a > 0 and 4*a*c > b*b


def split(rows, axis):
    shape = [4, 4, 4, 3]
    step = [48, 12, 3, 1][axis]
    count = shape[axis]
    left, right = [None]*192, [None]*192
    for i in range(192):
        if (i//step) % count:
            continue
        v = rows[i:i+count*step:step]
        for j in range(count):
            factor = 2**(count-1-j)
            left[i+j*step] = tuple(factor*x for x in v[0])
            right[i+(count-1-j)*step] = tuple(factor*x for x in v[-1])
            v = [tuple(x+y for x, y in zip(u, w)) for u, w in zip(v, v[1:])]
    return left, right


def verify(rows, lev, hist):
    if all(map(good, rows)):
        hist[lev] += 1
        return
    assert lev < 40, [r for r in rows if not good(r)][:3]
    for child in split(rows, lev % 4):
        verify(child, lev+1, hist)


def test():
    verts = vertices()
    den = lcm(*(x.denominator for v in verts for x in v))
    verts = [(int(x*den), int(y*den)) for x, y in verts]
    edges = list(zip(verts, verts[1:]+verts[:1]))
    hist = Counter()
    for e, edge in product(edges, repeat=2):
        f = [(x, -y) for x, y in edge]  # conjugate
        verify(start(e, f, den), 0, hist)
    assert sum(hist.values()) == 1211 and max(hist) == 11
    print('Matrix cells, maximum depth', sum(hist.values()), max(hist))


def sixth(q):
    # Local character sum for D_1 + D_2 + D_3.
    a = [1]
    while (j := a[-1]*2 % q) != 1:
        a.append(j)
    primes = [p for p in range(2, q+1)
              if q % p == 0 and all(p % m for m in range(2, p))]
    assert prod(primes) == q and q % 2 == 1
    phi = prod(p-1 for p in primes)
    hist = Counter((i+j+k) % q for i in a for j in a for k in a)

    def ramanujan(k):
        return prod(p-1 if k % p == 0 else -1 for p in primes)

    total = sum(x*y*ramanujan(v-u) for u, x in hist.items() for v, y in hist.items())
    return Q(total, len(a)**6 * phi**2)


def constants():
    mods = [3, 5, 7, 15, 21, 31, 17, 11, 13, 33, 35, 39, 51, 73, 85, 93, 105, 127, 255]
    assert len(set(mods)) == len(mods)
    gamma3 = 1+sum(sixth(q) for q in mods)
    assert gamma3 > Q('1.0124')
    beta, log2 = Q('1.304'), Q('0.69315')
    lower = (Q('0.29')*Q('1.0524')+Q('0.71')*Q('1.0124')
             - Q('0.214')*(log2+Q('2.416')*beta)
             + Q('0.213')*beta
             - Q('0.063')*(2*log2+Q('3.416')*beta))
    assert lower == Q('0.111250472')
    assert lower-Q('0.275')*Q('0.4') > Q('0.00125')
    print('Sixth lower in millionths, margin', (gamma3*10**6)//1, lower)


def example():
    low = (1, 3, 6, 8)
    high = (10, 12, 14, 16)
    X = 2**32
    q, p, r = 4294969807, 4294974917, 4295056517
    assert X < q < p < r < 2*X
    assert max(low) <= 8 < min(high) and max(high) <= 16
    assert all(v-u >= 2 for u, v in zip(low+high, (low+high)[1:]))

    def total(t):
        return sum(2**a for a in t)

    def prime(n):
        return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))

    assert p-q == total(high[:2])-total(low[:2])
    assert r-p == total(high[2:])-total(low[2:])
    points = {q+total(a)-total(b) for i in range(5)
              for a in combinations(high, i) for b in combinations(low, i)}
    assert len(points) == 70 and {n for n in points if prime(n)} == {q, p, r}
    print('Primes among the 70 path positions', q, p, r)


if __name__ == '__main__':
    test()
    constants()
    example()
