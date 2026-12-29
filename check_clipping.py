"""Verify the periodic projection and the constants in CLIPPING.md."""
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd,lcm,prod
def primes(n):
    sieve=bytearray([1])*(n+1)
    for p in range(2,int(n**.5)+1):
        if sieve[p]:
            sieve[p*p:n+1:p]=bytes(1+(n-p*p)//p)
    return [p for p in range(3,n+1,2) if sieve[p]]
def ord2(p):
    t=p-1
    j=2
    n=t
    while j*j<=n:
        if n%j==0:
            while n%j==0:n//=j
            while t%j==0 and pow(2,t//j,p)==1:t//=j
        j+=1
    if n>1 and pow(2,t//n,p)==1:t//=n
    return t
def period_bound(n=50000,cap=25000):
    pp=primes(n)
    scale=10**23
    coeff={1:scale}
    base=scale
    for p in pp:
        k=ord2(p)
        assert pow(2,k,p)==1 and (p-1)%k==0
        base=base*p*(p-2)//(p-1)**2
        add=defaultdict(int)
        for j,c in coeff.items():
            d=lcm(j,k)
            if d<=cap:
                add[d]+=c//(p-2)
        for d,c in add.items():
            coeff[d]=coeff.get(d,0)+c
    return Q(base*sum(c//j for j,c in coeff.items()),scale**2)

def orbit():
    for pp in ([3],[3,5],[3,5,7],[3,5,7,13]):
        b=lcm(*(ord2(p) for p in pp))
        W=2*prod(pp)
        G=Q(W,prod(p-1 for p in pp))
        def profile(i):
            return [G if gcd(r-pow(2,i,W),W)==1 else 0 for r in range(W)]
        v=[profile(i) for i in range(1,b+1)]
        bar=[sum(col,Q(0))/b for col in zip(*v)]
        beta=sum((x*x for x in bar),Q(0))/(2*W)
        for f in v:
            assert sum(x*y for x,y in zip(f,bar))/(2*W)==beta
        expected=sum(prod(Q(p*(p-2+int(d%ord2(p)==0)),(p-1)**2)
                          for p in pp) for d in range(b))/b
        assert beta==expected


def constants():
    beta=period_bound()
    assert beta>Q('1.2784733159593')
    # Truncate 2*atanh(1/3) from below.
    ell=sum(2*Q(1,3)**(2*i+1)/(2*i+1) for i in range(10))
    assert ell>Q('.693147')
    # Even Taylor truncation of exp(-x) gives an upper bound.
    from math import factorial
    x=5/(2*ell)
    up=sum((-x)**j/factorial(j) for j in range(33))
    assert 1/up>Q('.02714')>0
    t=Q('.500343')
    m=Q('.0003787')
    assert Q(1,2)+m*m/(m+Q('.00003865'))>t
    r=5*(1-t)/2
    assert r==Q('1.2491425')
    floor=Q('1.278473')+t*Q('.693147')*Q('.02714')/2-r
    assert floor>Q('.0340367') and 1/(2*r)>Q('.400274')
    assert 1-Q('.974207096998')-Q('.05')/2>Q('.0007929')
    print('Periodic lower bound > 1.2784733159593')
    print('Clipping intercept > 0.0340367, slope > 0.400274')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    orbit()
    constants()
