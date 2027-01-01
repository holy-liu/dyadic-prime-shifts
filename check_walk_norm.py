"""Exact certificate for a common prime for all lengths from five onward.

Only the proposed entries of the form came from numerical optimization.
Here all positive definiteness and polynomial tests use integers.
"""

from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path

WORDS=[(k,j) for k in range(5,11) for j in range(k+1)]
L=len(WORDS)
D=10**8
S=Q(437,100)
C=Q(8001,1000)
A=Q(387,1000)
B=Q(548,1000)


def read():
    data=Path(__file__).with_name('walk_form.txt').read_text(encoding='ascii')
    p,c,*rows=([int(x) for x in s.split()] for s in data.splitlines())
    assert len(p)==len(c)==len(rows)==L==51
    assert all(len(row)==i+1 for i,row in enumerate(rows))
    N=[[rows[max(i,j)][min(i,j)] for j in range(L)] for i in range(L)]
    return p,c,N


def adjugate(N):
    # Fraction-free Gauss-Jordan elimination. The successive pivots
    # are the leading principal minors. The right half ends as adj(N).
    n=len(N)
    rows=[r+[int(i==j) for j in range(n)] for i,r in enumerate(N)]
    det=1
    for k in range(n):
        t=rows[k][k]
        assert t>0
        for i in range(n):
            if i!=k:
                r=rows[i]
                rows[i]=[(x*t-r[k]*y)//det for x,y in zip(r,rows[k])]
        det=t
    adj=[r[n:] for r in rows]
    # Independently check the inverse and the leading principal criterion.
    assert all(sum(N[i][k]*adj[k][j] for k in range(n))==det*(i==j)
               for i in range(n) for j in range(n))
    return adj,det


def row_cost(p,c,N):
    adj,det=adjugate(N)
    costs=[]
    for j in range(-1,L):
        u=[D*(i==j)-p[i] for i in range(L)]
        z=sum(r*x*y for x,rr in zip(u,adj) for y,r in zip(u,rr))
        costs.append(3*Q(z,D*det)-S*Q(sum(x*y for x,y in zip(u,c)),D*D))
    assert max(costs)<A
    print('Positive pivots',L,'row tests',len(costs),'maximum below',A)


def powers(k,j):
    # (u+iv)^j (u-iv)^(k-j) divided termwise by i^l at v^l.
    return [sum((-1)**(l-h)*comb(j,h)*comb(k-j,l-h)
                for h in range(max(0,l-k+j),min(j,l)+1)) for l in range(k+1)]


def polynomial(p,c,N):
    # Encode B - [ (Cs/12) (t-c)^* N (t-c) - s p.Re(t) ],
    # where the file values for p,c,N must all be divided by D.
    # Variables are u and w=v^2. The positive overall factor is
    # 3 * D^3 * 1000 * 8000. Include the constant coordinate in each row.
    f=[[0]*11 for _ in range(21)]
    f[0][0]=int(B*1000)*3*D**3*8000
    terms=[]
    for i,(k,j) in enumerate(WORDS):
        row=[(0,0,-c[i])]
        for l,x in enumerate(powers(k,j)):
            if l%2==0:
                f[k-l][l//2]+=3*4370*D**2*p[i]*x*(-1)**(l//2)*8000
            if x:
                row.append((k-l,l,x*D))
        terms.append(row)
    for i,left in enumerate(terms):
        for j,right in enumerate(terms):
            coeff=-2*4370*N[i][j]*8001
            for a,b,x in left:
                for r,s,y in right:
                    if (b-s)%2==0:
                        f[a+r][(b+s)//2]+=coeff*x*y*(-1)**(abs(b-s)//2)
    assert all(x==0 for i,row in enumerate(f)
               for j,x in enumerate(row) if i+2*j>20)
    return f


def verify_polynomial(p,c,N,f):
    # Reconstruct t by integer complex multiplication on a unisolvent
    # grid (21 u values and 11 different squared v values).
    for u in range(-10,11):
        for v in range(11):
            real=[]
            imag=[]
            for i,(k,j) in enumerate(WORDS):
                a,b=1,0
                for l in range(k):
                    w=v if l<j else -v
                    a,b=u*a-w*b,w*a+u*b
                real.append(D*a-c[i])
                imag.append(D*b)
            quad=sum(sum(n*(real[i]*r+imag[i]*s)
                         for n,r,s in zip(row,real,imag))
                     for i,row in enumerate(N))
            linear=sum(x*(y+z) for x,y,z in zip(p,real,c))
            exact=B-(C*S/12)*Q(quad,D**3)+S*Q(linear,D**2)
            val=sum(z*u**i*v**(2*j) for i,row in enumerate(f)
                    for j,z in enumerate(row))
            assert val==exact*(3*8000*1000*D**3)
    print('Polynomial identities',21*11)


def multiply(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def bernstein(f,left,right,cap,scale):
    # u=(left+(right-left)*t)/scale, w=s*cap(u), 0<=s,t<=1.
    # cap is given as a quadratic in t with denominator scale^2.
    a=[[0]*11 for _ in range(21)]
    power=[1]
    for j in range(11):
        b=power
        for i in range(21-2*j):
            if f[i][j]:
                weight=f[i][j]*scale**(20-i-2*j)
                for k,y in enumerate(b):
                    a[k][j]+=weight*y
            b=multiply(b,[left,right-left])
        power=multiply(power,cap)
    # Multiply each conversion by n! to stay in integers.
    def convert(row):
        n=len(row)-1
        return [sum(comb(i,k)*factorial(k)*factorial(n-k)*row[k]
                    for k in range(i+1)) for i in range(n+1)]
    return [convert(r) for r in zip(*(convert(r) for r in a))]


def bisect(row):
    # de Casteljau at 1/2, both rows scaled by 2^n.
    n=len(row)-1
    left=[]
    right=[]
    while row:
        factor=1<<(len(row)-1)
        left.append(row[0]*factor)
        right.append(row[-1]*factor)
        row=[x+y for x,y in zip(row,row[1:])]
    assert len(left)==n+1
    return left,right[::-1]


def positive(rows,depth=0):
    if all(min(row)>0 for row in rows):
        return 1,depth
    assert depth<30
    parts=[bisect(row) for row in rows]
    a,b=[positive(list(zip(*part)),depth+1) for part in zip(*parts)]
    return a[0]+b[0],max(a[1],b[1])


def domain(f):
    # Every admissible point obeys every cap listed. We choose just
    # one on each interval, so exact positions of intersections are immaterial.
    knots=[-3672,-1855,2353,3410,5452,6380]
    bounds=[(6034,95),(4420,8),(5126,-22),(6149,-52),None]
    scale=10**6
    for l,r,cap in zip(knots,knots[1:],bounds):
        left,right=100*l,100*r
        if cap:
            h,slope=cap
            a=100*h+slope*l
            b=slope*(r-l)
            assert min(a,a+b)>=0
            sq=[a*a,2*a*b,b*b]
        else:
            w=right-left
            sq=[638000**2-left**2,-2*left*w,-w*w]
        rows=bernstein(f,left,right,sq,scale)
        count,depth=positive(rows)
        print('Interval',l,r,'in units 1/10000, boxes',count,'depth',depth)


def tail():
    r=Q(638,1000)**2
    total=S*C*r**11*(12-11*r)/(1-r)**2
    assert total<Q(381,10000)
    assert total/Q(99,100)**2<Q(39,1000)
    assert 1-A-B-Q(1,100)-Q(39,1000)>Q(15,1000)
    assert C>S and C*Q('.12499')>1
    assert C*(1-Q('.45434'))<S
    print('Threshold 0.01, joint lower proportion above 0.015')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    p,c,N=read()
    row_cost(p,c,N)
    f=polynomial(p,c,N)
    verify_polynomial(p,c,N,f)
    domain(f)
    tail()
