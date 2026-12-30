"""Rational checks for the marked cells and the comparison constants."""
from fractions import Fraction as F
from itertools import accumulate, product
from math import factorial, gcd, lcm
from check_ellipse import exp_minus


def score(m, v, cap, rounds=8, n=10**8, compare=False):
    """A lower bound, scaled by n, for the nonempty projection in one interval."""
    if v <= m:
        return 0
    w = [0,0] + [2*n//(2*i-1) for i in range(2,v+1)]
    a = list(accumulate(w))

    def high(i):
        return a[max(m,min(v,cap-i))]-a[m]

    hh = sum(w[i]*high(i) for i in range(m+1,v+1))
    # Low neighbors of i have indices in (d,e].
    edges = [(i, m+1-i, min(m,v-i), n+high(i)) for i in range(2,m+1)]
    rows = [(i,d,e,c,a[e]-a[d]) for i,d,e,c in edges if e>d]
    g = [0]*(m+1)
    for _ in range(rounds):
        u = list(accumulate(w[i]*g[i] for i in range(m+1)))
        for i,d,e,c,t in rows:
            g[i] = (g[i]+(t*n-(u[e]-u[d]))//(c+t))//2
    u = list(accumulate(w[i]*g[i] for i in range(m+1)))
    y = list(accumulate(w[i]*g[i]**2 for i in range(m+1)))
    extra = 0
    for i,d,e,c,t in rows:
        x = n-g[i]
        b = x*t-(u[e]-u[d])
        sq = x*x*t-2*x*(u[e]-u[d])+y[e]-y[d]
        extra += w[i]*((2*n*b-sq)*c-2*b*b)//c
    z = n+(a[v]-a[m])+hh//(2*n)+extra//(2*n**3)
    assert z >= n
    out = n*(z-n)//z
    if compare:
        # Independently enumerate all ordered neighbors using physical units.
        lam = [F(t,n) for t in w]
        highs = range(m+1,v+1)
        direct = 1+sum(lam[i] for i in highs)
        direct += sum((lam[i]*lam[j]/2 for i,j in product(highs,repeat=2)
                       if i+j<=cap), F(0))
        for i in range(2,m+1):
            c = 1+sum(lam[j] for j in highs if i+j<=cap)
            b = q = F(0)
            for j in range(2,m+1):
                if m+2 <= i+j <= v:
                    h = 1-F(g[i]+g[j],n)
                    b += lam[j]*h
                    q += lam[j]*h*h
            direct += lam[i]*(b-q/2-b*b/c)
        assert 0 <= 1-1/direct-F(out,n) < F(4,n)
    return out


def grid():
    m, n, scale = 1536, 6600, 10**8
    total = 0
    assert (6*n)%11 == 0
    for j in range(6*n//11+1, (55*n-1)//93+1):
        b = 2*j-n
        v = min((n-2*b)*m//(3*b), (3*n-8*b)*m//(8*b), (17*n-64*b)*m//(29*b))
        cap = m*(j-1)//(2*b)
        assert v <= cap
        total += 11*score(m,v,cap,n=scale)
    mass = F(6,11)+F(total,11*n*scale)
    assert total == 144291273797 and mass > F("0.565329")
    print("Cell numerator", total, "comparison mass > 0.565329")


def finite():
    phases = cells = 0
    for m1,m2 in product(range(2,18),repeat=2):
        level = lcm(m1,m2)
        g = gcd(m1,m2)
        for k1,k2 in product(range(1,6),repeat=2):
            u = k1*(m2//g)-k2*(m1//g)
            assert F(u,level) == F(k1,m1)-F(k2,m2)
            assert F(gcd(10*u,level),level) == F(gcd(10*g*u,m1*m2),m1*m2)
            phases += 1
    for m in (3,5,8,12):
        for v in range(m+1,3*m+1):
            for cap in sorted({v,v+1,3*m}):
                score(m,v,cap,compare=True)
                cells += 1
    print("Reduced phases", phases, "direct projections", cells)


def margins():
    lo = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(30))
    hi = lo + F(9, 2*61*3**61)
    low_n = lo*exp_minus(5/lo, 61)/4
    high_n = hi*exp_minus(5/hi, 62)/4
    beta = F("1.278488746030")
    theta = F("0.565329")
    rho = 1-theta
    lower = beta-F(5, 2)*rho+theta*low_n
    upper = high_n*(1+rho*(5/lo+F(3, 2))*4096/4095)
    assert lower > F("0.1971287826") and upper < F("0.0302903708")
    assert 1/(5*rho) > F("0.4601181") and 1/(5*rho)**3 > F("0.0974109")
    assert lower-F("0.0340367") > F("0.1630920826")
    assert F("0.0340367")-upper > F("0.0037463292")
    assert lower-upper > F("0.1668384119")
    print("Lower margin > 0.1971287826 and upper offset < 0.0302903708")
    print("Conditional P > 0.1630920826")
    q = F("1.635895084790")
    assert 4*q/rho > F("15.05409916")
    assert 2*F("2.0665040307")/(hi**2*rho)-rho > F("4.51293004")
    floors = ["13.38338723","482.84387847","15835.49578537","386300.20003622"]
    for k,expected in enumerate(floors,1):
        assert (4*q)**k/rho**(2*k-1)-rho*factorial(2*k)*hi**(2*k) > F(expected)
    assert (beta-F("0.10507587"))**2 > rho*(11+2*hi**2*rho)/4
    assert (beta-F("0.08992627"))**2 > rho*13/4
    print("Marked U2 U4 U6 U8 >", *floors)


if __name__ == "__main__":
    finite()
    grid()
    margins()
