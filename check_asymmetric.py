"""Finite calculations for the asymmetric sieve test and isolated marks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product


def averaged(x):
    return sum(x,Q(0))/len(x)


def toy_matrices():
    # A row diagonal is removed before the Cauchy step on the row pairs.
    n=3
    w=(Q(1),Q(3),Q(2))
    t=(Q(2),Q(4),Q(1))
    f=(Q(1),Q(-2),Q(2))
    g=(Q(-1),Q(3),Q(1,2))
    total=0
    for values in product((-1,2),repeat=n*n):
        def m(i,j):
            return values[n*i+j]
        r=range(n)
        test=averaged([f[i]*g[j]*m(i,j) for i in r for j in r])
        def K(i,l):
            return averaged([t[j]*m(i,j)*m(l,j) for j in r])
        diagonal=sum(f[i]**2*K(i,i) for i in r)/n**2
        off=sum(f[i]*f[l]*K(i,l) for i in r for l in r if i!=l)/n**2
        lhs=averaged([t[j]*averaged([f[i]*m(i,j) for i in r])**2 for j in r])
        assert diagonal+off==lhs
        assert test**2<=averaged([g[j]**2/t[j] for j in r])*lhs
        a=sum(w[i]*w[l] for i in r for l in r if i!=l)/n**2
        b=sum(w[i]*w[l]*K(i,l)**2 for i in r for l in r if i!=l)/n**2
        assert off**2<=a*b
        total+=1
    print('Matrix identities and two inequalities',total)


def marked_paths():
    count=0
    for k in range(3,17):
        for mask in range(1<<(k-1)):
            if mask==(1<<(k-1))-1:
                continue
            marked={i for i in range(1,k) if (mask>>(i-1))&1}
            u=min(set(range(1,k))-marked)
            while marked:
                j=min(marked,key=lambda t:(abs(t-u),t))
                left=max({0}|{i for i in marked if i<j})
                right=min({k}|{i for i in marked if i>j})
                a,b=j-left,right-j
                assert 2-2*min(a,b)<=0 and 3-2*max(a,b)<=-1
                assert (u<j and a>=2) or (u>j and b>=2)
                marked.remove(j)
                count+=1
    assert 3-2*1==1 and 2-2*1==0
    print('Nearest mark deletions',count)


def ids(n):
    for c in range(n+1):
        for domain in combinations(range(n),c):
            for image in permutations(range(n),c):
                yield dict(zip(domain,image))


def common_exponents():
    # An exact equality needs the same depth and matching signed support.
    for k in (2,3,4):
        cases=0
        low=list(ids(k))
        freq=Counter()
        for a,b in product(low,repeat=2):
            c=len(a)+len(b)
            if not c:
                continue
            d=0
            for j in range(1,k+1):
                r=set(range(j))
                if {a.get(i) for i in r}==r and {b.get(i) for i in r}==r:
                    assert c>=2*j
                    d+=1
            assert d<=c//2 and d-c<=-1
            freq[c,d]+=1
            cases+=1
        print('Steps',k,'nonempty identifications',cases,'maximum loss',max(d-c for c,d in freq))


def transfer_examples():
    # Inserting independent signed steps in a small finite cycle.
    n=13
    options=(1,4,6)
    weight=lambda x: Q((3*x+4)%n,n)
    fs=lambda x: Q((2*x+1)%n,n)
    gs=lambda x: Q((5*x+2)%n,n)
    total=0
    for eps in product((1,-1),repeat=4):
        prob=Q(1,n*len(options)**4)
        direct=split=Q(0)
        for d in product(options,repeat=4):
            a,b,c,h=[x*y for x,y in zip(eps,d)]
            for p in range(n):
                direct+=prob*fs(p)*weight(p+a)*weight(p+a+b+c)*gs(p+a+b+c+h)
                split+=prob*fs(p-a)*weight(p)*weight(p+b+c)*gs(p+b+c+h)
        assert direct==split
        total+=1
    print('Re-rooted path identities',total)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    toy_matrices()
    marked_paths()
    common_exponents()
    transfer_examples()
