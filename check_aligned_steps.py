"""Finite checks for ORDER_SUMS, DIVISOR_PROJECTION and ALIGNED_STEPS.

Run with Python 3.10+ and assertions enabled. These checks use integers and
rational numbers. The estimates for primes and the limiting arguments are
given separately in the notes.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod


def partitions(n):
    def extend(prefix):
        if len(prefix)==n:
            yield tuple(prefix)
            return
        for a in range(2+max(prefix,default=-1)):
            yield from extend(prefix+[a])
    yield from extend([])


def trace():
    for s,w,a in [(3,2,Q('.08')),(2,4,Q('.12499'))]:
        assert 4*s*a<1
        counts={}
        for r,c in product(partitions(s),repeat=2):
            v=len(set(r))+len(set(c))
            edges=[(r[(i+h)%s],c[i]) for i in range(s) for h in range(2)]
            e=len(set(edges))
            assert v<=e+1
            if v==e+1:
                assert all(edges.count(z)>=2 for z in edges)
                assert v<=s+1
            if v<2*s:
                assert 2*s-e-w*(2*s-v)<=-1
            else:
                assert e==2*s
            counts[v,e]=counts.get((v,e),0)+1
        print('Walk length',2*s,'patterns',sum(counts.values()),sorted(counts))


def loglo(x):
    assert x>=1
    v=(x-1)/(x+1)
    return 2*sum(v**i/i for i in range(1,64,2))


def capacities():
    short=Q('.12499')
    def check(t,z):
        assert Q('.54')<=z<=Q('.616')
        assert 2*z-1+Q('.00005')<=t<=Q('.2321')
        assert Q('.2321')<=Q('.2321')+Q('.638')*(Q('.616')-z)
    check(short,short+Q('.437'))
    weight=Q('.437')
    bins=0
    for j in range(1,6):
        end=Q('.437')+Q(j,100)
        lo=Q(j,50)
        hi=Q('.105')
        m=loglo(hi/lo)
        weight+=Q(1,100)*m/(1+m)
        assert end-Q('.01')>2*hi
        while lo<hi:
            r=min(lo+Q('.0002'),hi)
            check(short+r,short+r+end-lo)
            lo=r
            bins+=1
    assert weight>Q('.45434057')
    assert (1-Q('.45434'))/short<Q('4.37')
    assert 2*Q('.487')<1
    assert (1-Q('.08'))/Q('.08')==Q('11.5')
    assert (1-Q(3,8))/Q(1,8)==5
    print('Marked bins',bins,'lower mass in 1e-8 units',int(weight*10**8))


def divisor_example():
    primes=(3,5,7)
    mod=prod(primes)
    subsets=[{p for p,u in zip(primes,r) if u}
             for r in product([False,True],repeat=len(primes))]
    def kernel(a,n):
        return prod(Q(1-p*(n%p==0),p-1) for p in a)
    for a,b in product(subsets,repeat=2):
        target=Q(int(a==b),prod(p-1 for p in a))
        result=0
        for n in range(mod):
            v=kernel(a,n)*kernel(b,n)
            w=prod(Q(1+p*(p-2)*(n%p==0),(p-1)**2) for p in a&b)
            assert v==kernel(a^b,n)*w
            result+=v
        assert Q(result,mod)==target
    print('Divisor check',len(subsets)**2,'pairs modulo',mod)


def signs():
    b=Q('.3672')
    t=Q('.638')
    assert Q('.442')**2/(1-Q('.08')**2)<Q('.197')
    assert max(b**3,b*t*t)<Q('.157')
    m=Q('.34')
    for intercept,slope,first in [(Q('.5126'),Q('.22'),True),
                                  (Q('.6149'),Q('.52'),False)]:
        def cubic(x):
            return x**3-3*x*(intercept-slope*x)**2
        def derivative(x):
            return (3-9*slope*slope)*x*x+12*intercept*slope*x-3*intercept**2
        assert 3-9*slope*slope>0
        assert intercept-slope*t>0
        if first:
            assert derivative(0)<0 and derivative(m)<0
        else:
            assert derivative(m)>0 and 12*intercept*slope>0
        assert cubic(m)>-Q('.157')
    constants=[Q('.197'),Q('.157'),t**4]
    for cost in [5,Q('4.37')]:
        margins=[1-cost*c for c in constants]
        assert min(margins)>0
        print('Mass',cost,'lower bounds at 2,3,4',*[str(a) for a in margins])
    assert 1-Q('4.37')*Q('.197')==Q('.13911')
    assert 1-5*Q('.197')==Q('.015')
    assert Q('4.37')*b*b/(1-2*b)<Q('2.219')
    assert Q('2.219')/(1+3*Q('2.219'))<Q('.29')


def corners():
    counts={}
    for i,l in product(range(1,10),repeat=2):
        for j,m in product(range(10,19),repeat=2):
            if min(abs(i-l),abs(j-m),min(j,m)-max(i,l))<3:
                continue
            a,b,c,d=(2**i,2**l,2**j,2**m)
            h=(c-a,d-b,d-a,c-b)
            assert h[0]+h[1]==h[2]+h[3] and len(set(h))==4
            total=h[0]+h[1]
            assert min(h)>0 and max(h)<total
            counts[total]=counts.get(total,0)+1
    assert counts and set(counts.values())=={4}
    print('Separated sums in the test',len(counts),'multiplicity',4)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    trace()
    capacities()
    divisor_example()
    signs()
    corners()
