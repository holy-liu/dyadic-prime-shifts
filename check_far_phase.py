"""Pressure and rational record inequalities for FAR_PHASE.md.

Run with Python 3.10+ and NumPy. Floating point only proposes integers and
indices. Every inequality used in the certificate is then checked exactly.
"""
from math import isqrt, factorial
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np

S = 10**8
T = 10**6
PI = 3141592653589793
N = 512


def ceil(x, y):
    return -((-x)//y)


def trig():
    def atan(q, k):
        return sum(Q((-1)**i, q**(2*i+1)*(2*i+1)) for i in range(k))
    D = 10**15
    assert PI < D*(16*atan(5,16)-4*atan(239,17))
    assert D*(16*atan(5,17)-4*atan(239,16)) < PI+1

    def cos(j):
        x = PI*j//N
        lo = hi = total = D
        for i in range(1,17):
            den = (2*i-1)*(2*i)*D*D
            lo, hi = lo*x*x//den, ceil(hi*x*x,den)
            total += lo if i%2 == 0 else -hi
        return (total-ceil(hi*x*x,33*34*D*D)-2)*S//D

    c = np.array([cos(i) for i in range(N+1)],dtype=np.int64)
    c = np.r_[c,c[-2:0:-1]]
    assert abs(c).max() <= S+1
    return c,np.roll(c,N//2)


def logtab():
    # Upper bound on S*log(1+exp(-j/256)).
    D = 10**16
    rate = ceil(D / sum(Q(1,256**i*factorial(i)) for i in range(7)),1)
    x = D
    result = []
    for j in range(4097):
        y = ceil(x*D,2*D+x)
        assert y*2 < D
        t = y
        top = 0
        for i in range(14):
            top += 2*ceil(t,2*i+1)
            t = ceil(t*y*y,D*D)
        result.append(ceil((top+4*t)*S,D))
        x = ceil(x*rate,D)
    assert 0 <= min(result) <= max(result) < S
    return np.array(result,dtype=np.int64)


def softmax(u,v,table):
    h = S//256
    assert h*256 == S
    j,r = np.divmod(np.minimum(np.abs(u-v),16*S-1),h)
    return np.maximum(u,v) + ceil((h-r)*table[j]+r*table[j+1],h)


def pressure(extra=False):
    c,s = trig()
    table = logtab()
    # Floating point proposes integer directions and log potentials only.
    angles = np.arange(0,181,2)
    radii = [.15,.25,.5,.7,.8,.9,1,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,
             1.9,2,2.1,2.2,2.3,2.4,2.5,2.7,2.9,3.1,3.3,3.6,4,4.5,5.2,
             6,7,9,12,15]
    if extra:
        angles=[0,1,2,3,4,6,8,10,12]
        angles=np.array(angles+[180-t for t in angles])
        radii=np.r_[np.arange(102,130),np.arange(227,272)]/100
    z = (np.exp(1j*np.pi*angles/180)[None,:]*np.array(radii)[:,None]).ravel()
    A,B = (np.rint(T*y).astype(np.int64) for y in (z.real,z.imag))
    assert abs(A).max() <= 16*T and 0 <= B.min() <= B.max() <= 16*T
    cert = []
    for k in range(0,len(z),128):
        a,b = A[k:k+128,None],B[k:k+128,None]
        w = ceil(a*np.where(a>=0,-np.roll(c,N),c)-b*np.roll(s,N),T)
        assert abs(w).max() < 25*S
        # Adjacent log values are linearly interpolated at the half step.
        weights = np.exp(w/S)
        p = np.ones((len(a),N))
        y = np.empty_like(weights)
        for i in range(85):
            y[:,::2] = p
            y[:,1::2] = np.sqrt(p*np.roll(p,-1,axis=1))
            y *= weights
            p = y[:,:N]+y[:,N:]
            p /= p.max(axis=1)[:,None]
        f = np.rint(S*np.log(p)).astype(np.int64)
        assert np.max(np.abs(f)) < 300*S
        h = np.empty_like(w)
        h[:,::2] = f
        h[:,1::2] = ceil(f+np.roll(f,-1,axis=1),2)
        r = w+h
        up = (softmax(r[:,:N],r[:,N:],table)-f).max(axis=1)
        norm = np.array([isqrt(int(nn))+1 for nn in (a*a+b*b).ravel()],dtype=np.int64)
        up += ceil(10*S*norm,8*N*N*T)
        assert np.min(up)>0 and np.max(up) < 32*S
        cert.extend(up)
    return np.column_stack((A,B,np.array(cert,dtype=np.int64)))

def negative(cert,limit,f,width):

    # H is scaled from 0 to f/10000 and then to [0,width].
    # S=10^8, T=10^6. coordinates x,y,r,t in units 1/L.
    L=100000*width
    cut=(69314717*f)//10000
    A,B,P=map(np.ascontiguousarray,cert.T)
    # pressure cap with x,h scaled by width, r in units 1/L.
    # The calculation of the optimizing direction only proposes an index.
    # Each proposed direction is evaluated again by Python integers.
    rows=[(int(a)*100,int(b)*100,int(p)) for a,b,p in cert]
    idx=B>0
    real=[(a,p) for a,b,p in rows if not b]
    cos=np.where(idx,100*A,0)
    base=(1./np.maximum(B*100,1))*idx
    neg=np.minimum(cos,0)
    @lru_cache(None)
    def rcap(x,w):
        return min(-((a*(x+(w if a<0 else 0))-p*width)//cut) for a,p in real)
    @lru_cache(200000)
    def cap(x,w,h):
        vals=(P*width-cos*x-neg*w-cut*h)*base
        vals[~idx]=1e18
        id=int(np.argmin(vals))
        a,b,p=rows[id]
        assert b>0
        top=p*width-a*(x+(w if a<0 else 0))-cut*h
        if top<0:return -1
        return min(L,-((-top*100000)//b))


    cnt=[0,0]
    def solve(x,y,w,l,h):
        cnt[0]+=1
        if x<y:return
        l=max(l,width-rcap(y,w))
        h=min(h,rcap(x,w))
        if l>h:return
        u=cap(x,w,l)
        v=cap(y,w,width-h)
        if u<0 or v<0:return
        m=min(i*j for i in (x,x+w) for j in (y,y+w))
        worst=u*v-m*100000**2
        if worst<limit*100000*width**2:return
        if h-l>2*w:
            b=(l+h)//2
            cnt[1]+=1
            solve(x,y,w,l,b)
            solve(x,y,w,b,h)
            return
        if w<=1:raise RuntimeError(('box',x/width,y/width,l/width,h/width,cnt))
        b=w//2
        for i in (x,x+b):
            for j in (y,y+b):
                if i>=j:solve(i,j,b,l,h)
    assert (2*width) & (2*width-1)==0 and width>0
    solve(-width,-width,2*width,0,width)

    cap.cache_clear()
    rcap.cache_clear()
    return cnt[0]


def lifted2(cert,alpha):
    """For each (lambda,p), bound w*H(z)+alpha/100*lambda.z/log(2)."""
    scale=10**8
    # Include the zero direction.  Use an upper bound for log(2) there.
    real=[(int(a)*100,int(b)*100,int(p)) for a,b,p in cert]
    rows=[(0,0,69314719)]*91+real
    assert len(rows)%91==0
    # The row ordering only proposes pairs of parallel directions.
    # Check costs using the actual integer vectors, including their error.
    r=[0,15,25,50,70,80,90,100,110,120,130,140,150,160,170,180,
       190,200,210,220,230,240,250,270,290,310,330,360,400,450,520,
       600,700,900,1200,1500]
    assert len(rows)==91*len(r)
    out=[]
    for i,(a,b,p) in enumerate(rows):
        ans=[]
        def get(j):
            return rows[91*j+i%91]
        for w in [0,50,100]:
            # Choose coefficients v_j >= 0, sum v_j >= w/100.
            # Work with multiples of 1/(100*d).
            best=10**30
            def suggest(d,terms):
                nonlocal best
                assert d>0 and all(v>=0 for _,v in terms)
                assert sum(v for _,v in terms)>=w*d
                x,y,z=alpha*a*d,alpha*b*d,-alpha*p*d
                for j,v in terms:
                    x0,y0,p0=get(j)
                    x-=v*x0
                    y-=v*y0
                    z+=v*p0
                t=z+abs(x)+abs(y)
                cap=-( (-scale*t)//(100*d*(69314717 if t>=0 else 69314719)))
                best=min(best,cap)
            rr=alpha*r[i//91]
            suggest(1,[(0,w)])
            for j in range(1,len(r)):
                if rr>=w*r[j]:
                    suggest(r[j],[(j,rr)])
                if w*r[j-1]<=rr<=w*r[j]:
                    suggest(r[j]-r[j-1],[(j-1,w*r[j]-rr),(j,rr-w*r[j-1])])
            ans.append(best)
        out.append(ans)
    # Zero direction represents H <= 1 with exact pressure log 2.
    out[:91]=[[-alpha*10**6,(50-alpha)*10**6,(100-alpha)*10**6]]*91
    return out


# Rows in the pressure table with 91 zero rows prepended.
# Only these indices were chosen numerically.
PAIRS = [
 (364,1000),(368,999),(371,998),(467,997),(468,996),(563,1086),
 (564,1085),(657,1175),(657,1174),(750,1264),(842,1354),(935,1444),
 (935,1443),(1118,1624),(1119,1623),(1302,1804),(1394,1894),(1394,1893),
 (1577,2074),(1578,2073),(1578,2072),(1670,2071),(1671,2070),(1671,2069),
 (1854,2159),(1764,2067),(1764,2066),(1765,2065),(1857,2064),(1857,2063),
 (1858,2062),(1859,2061),(1860,1969),(1860,1968),(1952,2058),(1953,2057),
 (2045,2056),(2045,2055),(2046,2054),(2047,2053),(2048,2052),(2048,2051),
 (2049,1959),(2050,1958),(2051,1957),(2052,1956),(2052,1864),(2053,1863),
 (2054,1862),(2055,1861),(2056,1769),(2057,1768),(2057,1767),(2058,1766),
 (2059,1674),(2060,1673),(2061,1672),(2062,1580),(2063,1579),(2064,1578),
 (2064,1486),(2065,1485),(2066,1393),(1976,1301),(1886,1209),(1887,1117),
 (1796,1025),(1706,933),(1616,841),(1526,749),(1618,748),(1437,656),
 (1528,655),(1438,563),(1439,562),(1258,470),(1350,469),(1351,468),
 (1170,376),(1171,375),(1172,374),(1173,373),(1173,372),(1174,371),
 (1175,370),(1175,369),(1175,368),(1176,367),(1182,366),(1182,365),
 (1182,364),
]


def vertices():
    # Lines a*s+b*u=c. Units here are 1/10000.
    lines=[(1,0,1332),(1,0,2000),(0,1,0),(1,-1,0),
           (1,1,2500),(1,-2,2500-3000),(0,3,3000)]
    V=set()
    for a,b,c in lines:
        for d,e,f in lines:
            det=a*e-b*d
            if det:
                s=Q(c*e-b*f,det)
                u=Q(a*f-c*d,det)
                if 0<=u<=s and 1332<=s<=2000:
                    V.add((s,u))
    return sorted(V)

def parts(s,u,b):
    # Integer segment lengths on a common grid
    from math import lcm
    D=lcm(s.denominator,u.denominator)
    def t(v):
        x=v*D-b*2500*D
        assert int(x)==x
        return min(2500*D,max(0,int(x)))
    f=t(s+u)
    d=t(s-u)
    y=t(s+3000)
    z=t(s+3000-2*u)
    twice=d+max(f-z,0)
    once=f+d+y-z-2*twice
    zero=2500*D-twice-once
    assert min(zero,once,twice)>=0
    return (zero,once,twice)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def arcs(cert):
    assert Q(1332,10000)+Q(1,6)+Q(3,100000)<Q(3,10)
    vs=vertices()
    assert len(vs)==11
    scale=10**8
    costs=lifted2(cert,100)
    rows=[None]*91+[(int(a)*100,int(b)*100,int(p)) for a,b,p in cert]
    def support(i,j):
        # Output units of 1/scale.
        def contrib(v,h,k):
            lengths=parts(*v,h)
            return Q(dot(costs[k],lengths),scale*sum(lengths))
        best=max(contrib(v,0,i)+contrib(v,1,j)-4*v[0]/10000 for v in vs)
        return max(0,rows[i][2]+rows[j][2]+best*(69314719 if best>=0 else 69314717))

    t=Q(354,1000)
    assert t<Q(35435,100000)
    rays=[]
    for i,j in PAIRS:
        a=rows[i][:2]
        h=(-rows[j][0],rows[j][1])
        assert h[1]>=0
        B=support(i,j)
        d=4*t*dot(a,h)-B**2
        assert d>0
        rays.append((h,a,B,d))
    assert rays[0][0][0]>0>rays[-1][0][0]
    assert rays[0][0][1]==rays[-1][0][1]==0
    for (h,a,B,d),(k,b,C,f) in zip(rays,rays[1:]):
        assert h[0]*k[1]>k[0]*h[1]
        cross=2*t*(dot(a,k)+dot(b,h))-B*C
        assert cross>=0 or cross**2<d*f
    assert min(d for h,a,B,d in rays)*10000>7*scale**2
    print("Record vertices",len(vs),"cones",len(rays)-1,"normalized diagonal > 0.0007")



def constants():
    # log 2, the zero-density margin, grid arithmetic and two cutoffs.
    lo=sum(Q(2,(2*i+1)*3**(2*i+1)) for i in range(15))
    assert Q(69314717,S)<lo<lo+Q(9,4*31*3**31)<Q(69314719,S)
    assert Q("2.40001")*Q("0.83323") < 2
    assert 6*Q("0.1332") < 1
    assert Q("0.35435") < Q("0.38605")
    assert Q(2,5)*Q(5,2)==1 and Q(3,5)*Q(5,2)==Q(3,2)
    assert 2*16*T*(S+1)<2**63
    assert 10*S*24*T<2**63 and S*S//256<2**63


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    tab=pressure()
    extra=pressure(True)
    print("Directions",len(tab),"plus",len(extra),"near the real axes")
    boxes=negative(np.vstack([tab,extra]),35435,8000,width=2**19)
    print("Word boxes",boxes,"at 0.35435")
    arcs(tab)
