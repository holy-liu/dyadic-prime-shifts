"""Exact checks for the five-factor identity and its normalized mass."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, prod


def row(pi):
    single = pi.count(1)
    return 1, single, pi.count(2), comb(single, 2)


def merging():
    p = [(1,)*5, (1,1,1,2), (1,4), (2,3), (5,)]
    for column in zip(*(row(t) for t in p)):
        assert sum(x*y for x,y in zip(column, [3,-10,15,10,-18])) == 0
    a = F(5,11)
    assert (4*a-1)/3 < 1-3*a/2
    assert ((4*a-1)/3)/(1-2*a) == 3
    u = F(11,10)
    assert sum(u**i/factorial(i) for i in range(6)) > 3
    assert 1-u/3-u**3/6 == F(823,2000)


def vertices():
    a = F(5,11)
    c = F(2,5)
    # Ordered simplex in gap coordinates.
    d = [min(1,F(2,k))-c for k in range(1,5)]
    scale = [(a-c)/x for x in d]
    assert max(scale) < 1
    volume = prod(scale)/24
    assert volume == F(9,234256)
    v = [[F(1,5)]*5]
    for j,s in enumerate(scale, 1):
        v.append([(1-s)/5 + (s/j if i<j else 0) for i in range(5)])
    for x in v:
        assert sum(x) == 1 and x[0]+x[1] <= a
        assert min(x) >= F(1,11) and max(x) <= F(3,11)
    assert min(prod(5*t for t in x) for x in v) > F(3,4)
    return volume,v


def bounds(degree=6):
    volume,v = vertices()
    # Multiply by homogeneous linear factors in the five barycentric variables.
    # Each exponent takes six bits. The common denominator of 5*x_i divides 44.
    assert 5*degree < 64
    linear = []
    for col in zip(*v):
        assert all((x*220).denominator == 1 for x in col)
        linear.append([(1<<(6*i),int(x*220)) for i,x in enumerate(col)])
    poly = {0:1}
    powers = [F(1)]
    facts = [factorial(i) for i in range(5*degree+5)]
    for j in range(1,degree+1):
        for form in linear:
            nxt = defaultdict(int)
            for e,c in poly.items():
                for delta,m in form:
                    nxt[e+delta] += c*m
            poly = nxt
        integral = sum(c*prod(facts[(e>>(6*i))&63] for i in range(5))
                       for e,c in poly.items())
        powers.append(F(24*integral, facts[5*j+4]*44**(5*j)))
    moments = [sum((-1)**k*comb(j,k)*powers[k] for k in range(j+1))
               for j in range(degree+1)]
    assert all(0 < b < a/4 for a,b in zip(moments,moments[1:]))
    factor = volume*F(6*5**5,120)
    lo = factor*sum(moments)
    hi = lo+factor*moments[-1]/3
    return lo,hi


if __name__ == "__main__":
    merging()
    print("Five-factor row identity and merging costs checked")
    lo,hi = bounds()
    assert F("0.00626596849") < lo < hi < F("0.00626596890")
    print("0.00626596849 < five-factor cost < 0.00626596890")
