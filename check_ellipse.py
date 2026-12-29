"""An exact integral bound for the extra divisor interval and the clipped test."""
from fractions import Fraction as F
from math import comb


def exp_minus(x, n):
    # The error of the degree n Taylor sum has sign (-1)^(n+1).
    z = F(1)
    for j in range(n, 0, -1):
        z = 1 - x*z/j
    return z


def ceildiv(a, b):
    assert b > 0
    return -(-a//b)


def estimate(n, precision, q):
    # b = 2 log(2), using atanh(1/3).
    lo = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(30))
    hi = lo + F(9, 2*61*3**61)
    base = F("1.278488746030") - F(5, 4) + lo*exp_minus(5/lo, 61)/8
    step = exp_minus(5/(n*hi), 10)
    a = ceildiv(step.numerator*precision, step.denominator)

    def numerator(i):
        # Q = q/1000000. H = 10+Q. The two test values are
        # 1/(Q + 5 +/- 5i/n).
        return ceildiv(precision*n*10**6, q*n+5*(n+i)*10**6)

    total, w, z = 0, precision, 2*numerator(0)
    for i in range(1, n+1):
        v = ceildiv(w*a, precision)
        y = numerator(i)+numerator(-i)
        total += (2*z+y)*w+(z+2*y)*v
        w, z = v, y
    j = F(5*total, 12*n*precision**2)/lo + F(z*w, 2*precision**2)
    h = 10+F(q, 10**6)
    r = F(1, 2)-1/(24*h*j)
    return base, h, j, r


def fixed(x, digits=10):
    n = int(x*10**digits // 1)
    return f"{n//10**digits}.{n%10**digits:0{digits}d}"


def bernstein_minimum(coeffs, subdivisions):
    # Expand on each subinterval, then convert powers to Bernstein form.
    d = len(coeffs)-1
    minima = []
    for i in range(subdivisions):
        power = [sum(F(coeffs[m]*comb(m, j)*i**(m-j), subdivisions**m)
                     for m in range(j, d+1)) for j in range(d+1)]
        minima.append(min(sum(power[j]*F(comb(m, j), comb(d, j))
                              for j in range(m+1)) for m in range(d+1)))
    return min(minima)


def main():
    base, h, j, raw = estimate(16384, 10**24, 89000)
    b, r = F("0.033191792"), F("0.48955946")
    assert h == F("10.089") and base > b and raw < r
    assert j < F("0.395564804")
    assert F(1, 2)-1/(24*h*F("0.395564804")) < r

    k = F("0.400274")
    linear = b+F(5, 2)-r*(1+k*h/4)**2/(2*k)
    zero = b+F(5, 2)-r*h/2
    assert linear > F("0.06355284") and zero > F("0.06360909")

    u, v = F("0.401912"), F("0.064922")
    d = r*h*h/8
    coeffs = [b+F(5, 2), -r*h/2-u*d, u*d-v*d*d, 2*v*d*d, -v*d*d]
    floor = bernstein_minimum(coeffs, 512)
    assert floor > F("0.062489")
    print("J < 0.395564804, r < 0.48955946")
    print("Without energy >", fixed(zero))
    print("Linear bound >", fixed(linear))
    print("Quadratic bound >", fixed(floor))
    print("Conditional lower limit >", fixed(linear-F("0.0340367")))
    print("Deleted-shift margin >", fixed(linear-F("0.0333149")))


if __name__ == "__main__":
    main()
