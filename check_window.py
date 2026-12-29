"""Integer interval calculation for WINDOW.md. Requires Python 3.10 and NumPy.

The coefficient tables use signed int64 only under a proved size bound.
Products of coarse-grid weights and the final ratios use Python integers.
"""
from fractions import Fraction as Q
from itertools import combinations

import numpy as np

DEN = 10**15
N = 20000
SCALE = 4000
SHORT = 528
LONG = 536
TAU = 34
FIRST = 73
LAST = 123
TOP = 243
CAP = 604

# (lower endpoint excluded, upper endpoint included, capacity)
SMALL = [
    (0,120,554), (120,135,559), (135,145,567), (145,155,572),
    (155,165,577), (165,175,582), (175,185,587), (185,195,592),
    (195,205,597), (205,210,602), (210,225,604), (225,233,594),
    (233,239,585), (239,243,579),
]
FULL = SMALL[:8] + [(195,201,587), (201,211,572), (211,219,560), (219,221,557)]


def capacity(bands, alpha):
    prev = 0
    for lo, hi, k in bands:
        assert prev == lo < hi <= TOP and 2*hi <= k <= CAP
        prev = hi
        low, high = (lo, hi) if lo else (109, 218)
        assert lo or hi <= high
        # Worst cases in the four inequalities of the convolution estimate.
        assert k-high >= 336 and 2*k-low <= 999
        assert alpha*Q(7,32)*1000+2*k+3*high <= 1999
        assert Q(39,16)*k+Q(17,8)*high <= 1999
    assert 4*151 >= CAP and Q(CAP+TOP,2)+TAU+SHORT <= 986
    assert 2*LONG-1000 < FIRST and 7*LONG+2*LAST <= 3998
    assert 2*SHORT-1000 < 61-1 and 7*SHORT+2*151 <= 3998
    assert CAP//TAU < N//1000


def main_mass(N,tau,cap,short,gam,mlo,mhi,first,last):
    # Entries are lower bounds times DEN. Transfer into a disjoint
    # array expression before writing to avoid reusing a prime slot.
    a=np.zeros((1+cap//tau,2,cap+1),np.int64)
    a[0,0,0]=DEN
    for j in range(mhi,tau,-1):
        b=cap-2*j+1
        size=min((b-1)//j+1,len(a)-1)
        src=a[:size,:,:b]
        if first < j <= last:
            a[1:size+1,1,j:j+b]+=2*(src[:,0]+src[:,1])//(2*j-1)
        else:
            a[1:size+1,:,j:j+b]+=2*src//(2*j-1)
        # After the last opportunity to start in (mlo,mhi], discard
        # the empty prefix. It cannot supply a positive contribution.
        if j == mlo+1:
            a[0,0,0]=0
    assert int(a.max())<DEN*80
    area=0
    for k,row in enumerate(a):
        for m,v in enumerate(row):
            g=gam if m else short
            for s in range(N//2-tau,g):
                span=max(0,min(2*tau,cap-s,2*g-2*s)-max(0,2*(N//2-s+k)))
                area+=int(v[s])*span
    return Q(area,2*N*DEN)

def density(N,tau,cap,gam,top):
    # Counts bound the mass over all prefixes. The least prime will
    # have density <= N/(j-1), and its parity flips the prefix parity.
    a=np.zeros((2,cap+1),np.int64)
    a[0,0]=DEN
    y=np.arange(N-gam,gam+1)
    counts=np.zeros((2,len(y)),np.int64)
    for j in range(top,tau,-1):
        b=cap-2*j+1
        for off in range(1 if j>tau+1 else 4+cap//tau):
            ix=y-j+off
            assert 0<=ix.min() and ix.max()<=cap
            counts+=((a[::-1,ix]+j-2)//(j-1))*(ix<b)
        a[:,j:j+b]+=(a[::-1,:b]+j-2)//(j-1)
    return counts


def limits():
    assert N%SCALE == SCALE%1000 == 0
    # After one transfer the total upper prefix mass grows by at
    # most j/(j-1), plus at most 2*N units of rounding. Use the
    # telescoping product for the accumulated rounding as well.
    cap_bound = 8*(DEN+2*N*N)
    assert 2*TOP <= CAP and TOP < 8*TAU
    assert 4*cap_bound+N < 2**63
    assert (N+4+CAP//TAU)*(cap_bound//(N*TAU//1000)+1) < 2**63


def projected(bands):
    n=N//1000
    total=Q()
    for lo,hi,k in bands:
        total+=main_mass(N,n*TAU,n*k,n*SHORT,n*LONG,n*lo,n*hi,n*FIRST,n*LAST)
    return total


def positive_errors():
    scale=SCALE
    n=N//1000
    r=(2*LONG-1000)*scale//1000
    w=TAU*scale//1000
    dens=density(N,n*TAU,n*CAP,n*LONG,n*TOP)
    z=N//scale
    W=10**9
    def ceil(x):
        return -(-x.numerator//x.denominator)
    f=[[ceil(Q(int(max(row[i*z:(i+1)*z]))*N*W,DEN)) for i in range(r)] for row in dens]
    # Exponential convolution of upper interval masses for C,H,K
    p=[Q(0) if i<w else Q(1,i) for i in range(r)]
    v=[Q(1)]+[Q(0)]*(r-1)
    a=v.copy()
    for j in range(1,r//w+1):
        a=[sum((a[i-k]*p[k] for k in range(w,i+1)),Q(0))/j for i in range(r)]
        v=[c+d for c,d in zip(v,a)]
    mass=[ceil(x*W) for x in v]
    spike=clip=0
    for u,cu in enumerate(mass):
        if cu==0: continue
        # B[t][i] sums over H for fixed C,D,t. A integrates in t.
        B=[[0]*r for t in range(w)]
        for i in range(r):
            for h,ch in enumerate(mass):
                if ch==0: continue
                lo=max(0,r//2-u-i-h-1-u//w-h//w)
                hi=min(w,r-u-i-h)
                for t in range(lo,hi):
                    B[t][i]+=ch
        A=[sum(col) for col in zip(*B)]
        for parity in [0,1]:
            # Given C,D the singleton condition limits E to [V,2V).
            D=[x*y for x,y in zip(A,f[parity])]
            for i in range(r):
                j0=r-u-i-1-u//w
                j1=r-u-i
                spike+=cu*D[i]*max(D[max(0,j0):j1+1],default=0) if j1>=0 else 0
        for t,bt in enumerate(B):
            # Tail of the array for E of odd parity, with D even.
            s=[x*y for x,y in zip(bt,f[1])]
            for j in range(r-2,-1,-1):
                s[j]+=s[j+1]
            for i in range(r):
                j0=max(0,r-u-i-u//w-t-2)
                if j0<r: clip+=2*cu*bt[i]*f[0][i]*s[j0]
    return Q(spike,scale**3*W**5),Q(clip,scale**3*W**5)


def small_checks():
    # Enumerate by subsets, independently of the two transfers.
    n,tau,cap,short,long,top=80,5,52,42,44,19
    first,last=7,10
    exact=[Q(),Q()]
    count=0
    dens=[[Q() for _ in range(n-long,long+1)] for _ in range(2)]
    for size in range(cap//tau+1):
        for js in combinations(range(top,tau,-1),size):
            if any(sum(js[:i])+2*j>cap for i,j in enumerate(js)):
                continue
            s=sum(js)
            coeff=Q(1)
            prefix=Q(1)
            for j in js:
                coeff*=Q(2,2*j-1)
                prefix*=Q(1,j-1)
            g=long if any(first<j<=last for j in js) else short
            span=max(0,min(2*tau,cap-s,2*g-2*s)-max(0,2*(n//2-s+size)))
            if span:
                count+=1
                exact[int(js[0]>16)]+=coeff*Q(span,2*n)
            for a in range(n-long,long+1):
                j=max(tau+1,a-s)
                if j>top or (js and j>=js[-1]) or s+2*j>cap:
                    continue
                if j==tau+1 and s-a+j>3+cap//tau:
                    continue
                dens[(size+1)%2][a-(n-long)]+=prefix/(j-1)
    for part,(lo,hi) in enumerate([(0,16),(16,top)]):
        q=main_mass(n,tau,cap,short,long,lo,hi,first,last)
        assert 0<q<=exact[part]<q+Q(1,10**10)
    raw=density(n,tau,cap,long,top)
    for row,targets in zip(raw,dens):
        for cell,goal in zip(row,targets):
            assert goal<=Q(int(cell),DEN)<goal+Q(1,10**10)
    print("Direct subset check",count,"positive windows and",raw.size,"density cells")

def show(x,up=False):
    v=x*10**12
    n=-(-v.numerator//v.denominator) if up else v.numerator//v.denominator
    return f"{n//10**12}.{n%10**12:012d}"


def scalar():
    # log 2 from the positive atanh series at 1/3.
    lo=sum(Q(2,(2*i+1)*3**(2*i+1)) for i in range(25))
    hi=lo+Q(2,51*3**51)*Q(9,8)
    c_lo,c_hi=5/(2*hi),5/(2*lo)
    def exp_minus(t,degree):
        term=total=Q(1)
        for i in range(1,degree+1):
            term*=-t/i
            total+=term
        return total
    a_lo,a_hi=exp_minus(c_hi,61)/2,exp_minus(c_lo,60)/2
    m_hi=a_hi*(c_hi+Q(3,2))*Q(4096,4095)
    theta=Q("0.5023797")
    k=Q("0.401912")
    assert 5*(1-theta)*k<1 and k>Q("0.400274")
    lower=Q("1.278488746030")-(1-theta)*Q(5,2)+theta*lo*a_lo
    upper=hi*(a_hi+(1-theta)*m_hi)
    assert lower>Q("0.0391634") and upper<Q("0.0333149")
    assert lower-upper>Q("0.0058485")
    assert upper+Q("0.0007218")<Q("0.0340367")
    print("Joint lower >",show(lower),"deletion cost <",show(upper,True))


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    limits()
    capacity(SMALL,Q(51,100))
    capacity(FULL,Q(101,100))
    small_checks()
    p,q=positive_errors()
    assert p<Q("0.000141023") and q<Q("0.000152943")
    print("Singleton <",show(p,True),"clipping <",show(q,True))
    for bands,label,floor,goal in [
        (SMALL,"Central","0.002644333","0.5023797"),
        (FULL,"Full","0.001658569","0.5014088"),
    ]:
        m=projected(bands)
        x=Q(floor)
        assert m>x and Q(1,2)+x*x/(x+Q("0.000293966"))>Q(goal)
        print(label,"mass >",show(m),"share >",show(Q(1,2)+m*m/(m+p+q)))
    scalar()


if __name__=="__main__":
    run()
