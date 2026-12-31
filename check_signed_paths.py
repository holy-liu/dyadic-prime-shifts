"""Three differences with prescribed signs. Python 3.10+ and NumPy.

Run from the repository root with assertions enabled. The pressure
routines propose directions numerically and certify the bounds in integers.
Integer comparisons verify every retained cell.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm, prod

import numpy as np

from check_bidirectional import vertices, fourth
from check_prime_paths import mul, verify, sixth
from check_far_phase import pressure


def second(q):
    a = [1]
    while (j := a[-1]*2 % q) != 1:
        a.append(j)
    primes = [p for p in range(2, q+1)
              if q % p == 0 and all(p % m for m in range(2, p))]
    assert prod(primes) == q and q % 2 == 1
    phi = prod(p-1 for p in primes)
    total = sum(prod(p-1 if (x-1) % p == 0 else -1 for p in primes) for x in a)
    return Q(total, len(a)*phi**2)


def constants():
    mods = [3, 5, 7, 15, 21, 31, 17, 11, 13, 33, 35, 39, 51, 73, 85, 93, 105, 127, 255]
    assert len(set(mods)) == len(mods)
    beta, log2 = Q('1.304'), Q('0.69315')
    upper = beta-sum(second(q)-fourth(q) for q in mods)
    assert beta-upper >= Q('0.1915') and upper < Q('1.113')
    assert 1+sum(sixth(q) for q in mods) > Q('1.0124')

    def margin(L, M, A, alpha, rho):
        return ((1-Q(rho))*Q('1.0124')-Q(alpha)*Q('1.113')
                -Q(L)*(log2+Q('2.416')*beta)+Q(M)*beta
                -Q(A)*(2*log2+Q('3.416')*beta))
    g = margin('0.19', '0.104', '0.0475', '0.048', '0.073')
    h = margin('0.11', '-0.106', '0.032', '0.075', '0')
    assert g == Q('0.01296385') and h == Q('0.180999012')
    print('Fourth upper in millionths, lower margins', -((-upper*10**6)//1), g, h)


def data(e, den, j):
    # v, v*|v|^2 and |v|^2, elevated to
    # Bernstein degree 3 with common denominator 3 den^3.
    v = (3-j)*[e[0]]+j*[e[1]]
    a, b, c = v
    first = tuple(sum(k)*den**2 for k in zip(*v))
    pairs = [(a, b), (b, c), (a, c)]
    dots = [x*u+y*v for (x, y), (u, v) in pairs]
    norm = sum(dots)*den
    cube = tuple(sum(p*q for p, q in zip(r, dots)) for r in zip(c, a, b))
    return first, cube, norm


def start(e, f, den):
    # Matrix entries (top left, twice off diagonal, bottom right)
    # scaled by 4000*(3 den^3)^2*3.
    size = 3*den**3
    rows = []
    for j, k in product(range(4), repeat=2):
        a, b, x = data(e, den, j)
        r, s, y = data(f, den, k)
        u = mul(a, r)[0]
        v, w = mul(b, s)
        d1, d3 = mul(b, r)
        e1, e2 = mul(a, s)
        for i in range(4):
            # Bernstein coefficients of 1,t,t^2,t^3 are (3,i,C(i,2),3*[i=3])/3.
            tri = i*(i-1)//2
            d2 = size*(3*x+tri*y)
            m = i*u
            for l in range(3):
                p2 = 75*l*(i*d1+3*int(i == 3)*e1)
                p3 = 75*l*(i*d3+3*int(i == 3)*e2)
                hit = 12000*int(l == 2 and i == 3)
                rows.append((220*d2-424*m-p2+hit*v, hit*w-2*p3,
                             64*d2-120*m+p2))
    return rows


def two_plus_one_minus():
    verts = vertices()
    den = lcm(*(x.denominator for v in verts for x in v))
    verts = [(int(x*den), int(y*den)) for x, y in verts]
    edges = list(zip(verts, verts[1:]+verts[:1]))
    hist = Counter()
    for e, edge in product(edges, repeat=2):
        f = [(x, -y) for x, y in edge]
        verify(start(e, f, den), 0, hist)
    assert sum(hist.values()) == 5238 and max(hist) == 16
    print('Mixed signs, cells and maximum depth', sum(hist.values()), max(hist))


S = 100000
O = 1000000
U = 2**19


def cp(q):
    """Lower endpoints at scale O for the unit direction."""
    return 2*U*q*O//(U*U+q*q), (U*U-q*q)*O//(U*U+q*q)


def limits(x, h, du, cert):
    """Certified upper radius on each sector at the given entropy floor."""
    A0, B0, P0 = cert.T
    key = (x+U)*(U+1)+h
    ids, ix = np.unique(key, return_inverse=True)
    x = ids//(U+1)-U
    h = ids % (U+1)
    assert min(x) >= -U and max(x)+du <= U and min(h) >= 0 and max(h) <= U
    p, q = cp(x)
    r, t = cp(x+du)
    w0 = h*(665*69314717)//(1000*U)
    ind = np.empty(len(ids), dtype=np.int64)
    for k in range(0, len(ids), 128):
        sl = slice(k, k+128)
        proj = np.maximum(1, np.minimum(p[sl, None]*A0+q[sl, None]*B0,
                                       r[sl, None]*A0+t[sl, None]*B0))
        # A floating ratio selects a row. The next lines redo the bound exactly.
        ind[sl] = np.argmin((P0-w0[sl, None])/proj, axis=1)
    a, b, w = A0[ind], B0[ind], P0[ind]-w0
    assert w.min() > 0 and w.max() < 3200000000
    pp = np.minimum(p*a+q*b, r*a+t*b)-abs(a)-b
    den = np.maximum(1, pp)
    assert np.max(den) < 4*10**13
    xcap = np.where(pp > 0, np.minimum(S, (w*10**9+den-1)//den), S)
    return np.maximum(2*S//5, xcap[ix])


def cosines(x, y, dx, dy, sign):
    lo = np.full_like(x, S)
    hi = np.full_like(x, -S)
    for a in [x, x+dx]:
        p, q = cp(a)
        for b in [y, y+dy]:
            r, t = cp(b)
            z = p*r+sign*q*t
            lo = np.minimum(lo, (z-4*O-2)//(O*O//S))
            hi = np.maximum(hi, -((-2-4*O-z)//(O*O//S)))
    hi = np.where((sign == 1) & (x <= y+dy) & (y <= x+dx), S, hi)
    lo = np.where((sign == -1) & (x+y <= 0) & (x+dx+y+dy >= 0), -S, lo)
    return np.maximum(lo, -S), np.minimum(hi, S)


def lp(a, b, c, d):
    return np.minimum(np.minimum(a*c, a*d), np.minimum(b*c, b*d))//S


def up(a, b, c, d):
    return -lp(a, b, -d, -c)


def good(x, y, c, e):
    """Matrix entries divided by d. All inputs have scale S."""
    assert np.all((2*S//5 <= x) & (x <= S) & (2*S//5 <= y) & (y <= S))
    assert np.all((-S <= c) & (c <= e) & (e <= S))
    r = x*y//S
    t = 2*x*y*S//(x*x+y*y)
    v = r*r//S*t//S
    w = ((((r+1)**2+S-1)//S)*(t+1)+S-1)//S
    # r, t are rounded down for |z|, |z|/d. v,w enclose |z|^3/d.
    k = np.maximum(0, np.maximum(c, -e))
    min2 = k*k//S
    max2 = (np.maximum(c*c, e*e)+S-1)//S
    f = (4*c**3-3*c*S*S)//(S*S)
    g = (4*e**3-3*e*S*S)//(S*S)
    v3 = np.minimum(f, g)
    w3 = np.maximum(f, g)+1
    v3 = np.where((2*c <= S) & (2*e >= S), -S, v3)
    w3 = np.where((2*c <= -S) & (2*e >= -S), S, w3)
    l3 = lp(v, w, v3, w3)
    a = 104*t-48*(r+1)
    b = 104*(t+1)-48*r
    D = (190*S+lp(a, b, c, e)+927*l3)//1000
    J = (95*S+96*lp(r, r+1, c, e)+146*l3)//2000
    l2 = lp(v, w, 4*min2-S, 4*max2-S)
    h2 = up(v, w, 4*min2-S, 4*max2-S)
    z = np.maximum(abs(854*l2-96*(r+1)), abs(854*h2-96*r))
    z = (z+999)//1000
    assert abs(D).max() < 2*S and abs(J).max() < S and z.max() < 4*S
    return (D > 0) & (J > 0) & (4*D*J*S > (S-min2)*z*z)


def three_plus():
    cert = pressure()
    assert cert.shape == (3185, 3) and cert.dtype == np.int64
    row = np.indices((8, 8, 8, 2), dtype=np.int64).reshape((4, -1))
    dx = dy = U//4
    dh = U//16
    x, y, h, sign = row[0]*dx-U, row[1]*dy-U, row[2]*dh, row[3]*2-1
    leaf = 0
    for depth in range(36):
        assert dx > 0 and dy > 0 and dh > 0
        a = limits(x, h, dx, cert)
        b = limits(y, U-h-dh, dy, cert)
        c, e = cosines(x, y, dx, dy, sign)
        ok = good(a, b, c, e)
        leaf += int(ok.sum())
        if ok.all():
            print('Three plus signs, cells and maximum depth', leaf, depth)
            return
        x, y, h, sign = [np.tile(r[~ok], 2) for r in (x, y, h, sign)]
        j = len(x)//2
        if depth % 3 == 0:
            assert dx % 2 == 0
            dx //= 2
            x[j:] += dx
        elif depth % 3 == 1:
            assert dy % 2 == 0
            dy //= 2
            y[j:] += dy
        else:
            assert dh % 2 == 0
            dh //= 2
            h[j:] += dh
    raise AssertionError('Unresolved cells')


if __name__ == '__main__':
    constants()
    two_plus_one_minus()
    three_plus()
