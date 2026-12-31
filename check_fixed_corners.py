"""Rational checks for fixed primorials in the three-prime count."""

from array import array
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, lcm


H = 1 << 20
D = 10**22
SMALL = 43


def ceildiv(a, b):
    return (a + b - 1)//b


def prime_orders():
    """Return (p, order of 2 mod p, upper coefficient) for 5 < p < H."""
    least = array("I", range(H))
    for i in range(2, isqrt(H-1)+1):
        if least[i] == i:
            for j in range(i*i, H, i):
                if least[j] == j:
                    least[j] = i
    data = []
    for p in range(7, H, 2):
        if least[p] != p:
            continue
        a = b = p-1
        while b > 1:
            t = least[b]
            b //= t
            if a % t == 0 and pow(2, a//t, p) == 1:
                a //= t
        assert pow(2, a, p) == 1
        # D + c is the ceiling of D*(p/(p-1))**(3/2).
        c = isqrt((D*D*p**3 - 1)//(p-1)**3) + 1 - D
        assert (D+c)**2 * (p-1)**3 >= D*D*p**3
        data.append((p, a, c))
    return data


def order_bound(data, w):
    # Group the small primes by exact order of their squarefree product.
    table = {1: D}
    for p, t, c in data:
        if p > SMALL:
            break
        if p <= w:
            continue
        new = defaultdict(int, table)
        for a, mass in table.items():
            new[lcm(a, t)] += ceildiv(mass*c, D)
        table = new
    M = lcm(*table)
    cache = {}
    main = sum(ceildiv(mass, t) for t, mass in table.items())
    prod = D
    for p, t, c in data:
        if p <= SMALL:
            continue
        u = gcd(t, M)
        if u not in cache:
            cache[u] = sum(ceildiv(mass*gcd(a, u), a) for a, mass in table.items())
        main += ceildiv(prod*c*cache[u], D**2*t)
        prod = ceildiv(prod*(D+c), D)
    full = F(prod*sum(table.values()), D**2)
    # Each block costs at most 1.17 times the preceding product.
    # Keep six times the first term as a strict bound on the geometric sum.
    assert F(117, 100)**2 * 36 < 2*25
    tail = full*6*F(117, 100)*3*F(1501, 1000)/(20*1024)
    A = F(main, D) + tail
    return A*A


def log_bounds():
    # log 2 = 2 atanh(1/3)
    low = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(20))
    return low, low + F(2, 41*3**41)*F(9, 8)


def fixed_constants(W, phi, a, b):
    assert a <= b
    for x in range(1, a+2):
        for y in range(1, a+2):
            assert (x-1)*(y-1)*x*y + b*(x+y) >= a*x*y
    lo, hi = log_bounds()
    d0 = F(4*phi, W)*lo
    d1 = F(4*phi, W)*hi
    lower = (a-b*d1)*d0**2
    slope = b*d1**3*W/(8*lo**2)
    return lower, slope


def upwards(x, digits=6):
    return ceildiv(x.numerator*10**digits, x.denominator)/10**digits


def downwards(x, digits=6):
    return (x.numerator*10**digits//x.denominator)/10**digits


def discount(data, w, W, phi, b, r, t):
    # f(u)=r*(3-u)_+ + t*(2-u)_+ with r,t integers in fifths.
    assert 5*b >= 3*r + 2*t
    marks = (11, 13, 17, 19, 23, 31, 41, 43, 73, 89, 113, 127, 151, 241, 257, 331)
    rows = [(1, 1, 1)]
    assert set(marks) <= {q for q, _, _ in data}
    for q, order, _ in data:
        if q > max(marks):
            break
        if q <= w or q not in marks:
            continue
        rows = [(mass*h, num*q*j, den*q_i*(q-1))
                for mass, num, den in rows
                for h, j, q_i in ((order, order-1, order), (q-order, 1, 1))]
    # All choices are weighted by the product of their class counts.
    lo, _ = log_bounds()
    u, v = (F(W, 2*phi)/lo).as_integer_ratio()
    total = 0
    for mass, num, den in rows:
        a, z = num*u, den*v
        total += mass*((r*max(0, 3*z-a)+t*max(0, 2*z-a))*D//(5*z))
    return F(total, D*sum(mass for mass, _, _ in rows))

def cert(a, b, r, t):
    def f(i):
        return F(max(0, 3-i)*r + max(0, 2-i)*t, 5)

    charge = b-2*f(1)+f(2)
    assert f(0) <= b and 2*charge >= b and b-f(1) >= a
    # If one index is one, its cost is already a. If both exceed
    # one and the larger exceeds a, the product alone suffices.
    for x in range(1, a+2):
        for y in range(1, a+2):
            assert (x-1)*(y-1)+(b-f(x))/x+(b-f(y))/y >= a
    # A value above two can be reduced to three in the support test.
    for u, v in ((i, j) for i in range(4) for j in range(4)):
        lhs = sum(b-f(s) for s in (u, v) if s)
        assert lhs <= b-f(u+v)+charge*u*v
    return charge


def main():
    data = prime_orders()
    assert len(data) == 82022
    assert (1501**2)*(H-1)**5 > 1500**2*H**5
    z = F(3002, 20000)
    assert 1+z+z*z/(2*(1-z)) < F(117, 100)
    # Last four columns are outward bounds times 10^6.
    cases = [
        (5, 30, 8, 12, 12, 0, 0, 0, 1709762, 37855079, 1513184),
        (7, 210, 48, 20, 24, 8, 4, 184804, 1970942, 244744668, 1262329),
        (11, 2310, 480, 27, 36, 20, 5, 183186, 2112695, 2528354006, 1214060),
        (13, 30030, 5760, 27, 36, 20, 5, 72595, 2232447, 25852045686, 1180704),
    ]
    lo, _ = log_bounds()
    for w, W, phi, a, b, r, t, ed, el, es, eu in cases:
        charge = cert(a, b, r, t)
        delta = discount(data, w, W, phi, b, r, t)
        low, slope = fixed_constants(W, phi, a, b)
        low += (F(4*phi, W)*lo)**3*delta
        slope *= charge/b
        bound = order_bound(data, w)
        assert delta >= F(ed, 10**6)
        assert low > F(el, 10**6) and slope < F(es, 10**6)
        assert bound < F(eu, 10**6)
        if w == 5:
            assert low - slope*F(5, 1000) > F(152, 100)
        if w == 7:
            assert low - slope*F(286, 100000) > F(127, 100)
        print(W, downwards(delta), downwards(low), upwards(slope), upwards(bound))


if __name__ == "__main__":
    main()
