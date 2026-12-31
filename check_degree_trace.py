"""Exact finite checks for the degree trace and the two intermediate starts.

The small matrices are examples. No test on finite samples infers the
asymptotic statements about the primes.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod

from check_aligned_steps import partitions


def walks(s):
    for r,c in product(partitions(s),repeat=2):
        word=[v for pair in zip(r,(-1-h for h in c)) for v in pair]
        yield word


def pattern(word):
    vertices=Counter(word)
    edges=Counter()
    children=Counter()
    seen={word[0]}
    for x,y in zip(word,word[1:]+word[:1]):
        edges[max(x,y),min(x,y)]+=1
        if y not in seen:
            children[x]+=1
            seen.add(y)
    assert len(seen)==len(vertices)
    assert sum(children.values())==len(vertices)-1
    assert all(children[x]<=m for x,m in vertices.items())
    return vertices,edges


def shapes():
    n,p,P=Q(131),Q(3,97),Q(2,7)
    for s in range(1,6):
        groups=Counter()
        for word in walks(s):
            vertices,edges=pattern(word)
            l,e=len(vertices),len(edges)
            r,g=2*s-e,e+1-l
            assert g>=0
            singleton=min(edges.values())==1
            assert not singleton or g>=1
            assert singleton or e<=s
            groups[r,g]+=1
            left=n**(l-2*s)*p**(e-2*s)*P**(-g)
            assert left==(n*p)**(-2*s)*n*(n*p)**(l-1)*(p/P)**g
            assert left*(2*s)**(r+g)==n**(1-g)*(2*s/P)**g*(2*s/(n*p))**r
        assert all(k<=2**(2*s)*(2*s)**(r+g) for (r,g),k in groups.items())
        print('Walk length',2*s,'shapes',sum(groups.values()))


def degree_graphs():
    # All edge and vertex masks of a 2 by 2 bipartite graph.
    N,P=2,Q(2,3)
    count=0
    graphs=[list(walks(i)) for i in (1,2,3)]
    examples=[]
    for word in sum(graphs,[]):
        vertices,edges=pattern(word)
        if max(vertices)>1 or min(vertices)<-2:
            continue
        assignments=[]
        for a in permutations((0,1),max(vertices)+1):
            for b in permutations((-1,-2),-min(vertices)):
                assignments.append({x:(a[x] if x>=0 else b[-1-x]) for x in vertices})
        examples.append((vertices,edges,assignments))
    for mask in product((0,1),repeat=4):
        def edge(x,y):
            return mask[2*max(x,y)-1-min(x,y)]
        for k in (0,1):
            for choices in product((0,1),repeat=4*k):
                nodes=choices if k else (1,1,1,1)
                active=dict(zip((0,1,-1,-2),nodes))
                degree={}
                for x in active:
                    usable=sum(edge(x,y)*active[y] for y in active if (x>=0)!=(y>=0))
                    degree[x]=max(1,usable/(N*P**(1+k)))
                    assert usable<=N*P**(1+k)*degree[x]
                for vertices,edges,assignments in examples:
                    total=Q(0)
                    for f in assignments:
                        if not all(active[v] for v in f.values()):
                            continue
                        if not all(edge(f[x],f[y]) for x,y in edges):
                            continue
                        total+=P**(-len(edges)-k*len(vertices))/prod(
                            degree[f[x]]**m for x,m in vertices.items())
                    g=len(edges)+1-len(vertices)
                    assert total<=N**len(vertices)*P**(-g-k)
                    count+=1
    print('Degree bounds on small graphs',count)


def centered():
    # High-cutoff success lies inside low-cutoff success.
    for p,Q0 in [(Q(1,9),Q(2,5)),(Q(2,27),Q(2,27)),(Q(1,47),Q(1))]:
        for m in range(1,17):
            actual=p*(1/p-1/Q0)**m+(Q0-p)*(-1/Q0)**m
            total=0
            for j in range(m+1):
                cost=p**(1-j)*Q0**(j-m) if j else Q0**(1-m)
                assert cost<=p**(1-m)
                total+=(-1)**(m-j)*comb(m,j)*cost
            assert total==actual
            assert m>1 or actual==0
            assert (2**m+2*(-1)**m)/Q(3)>=int(m>=2)
    for l,e in [(3,2),(2,1)]:
        assert -(4-l)+Q(4-e,4)<0


def matchings(a,b):
    for k in (0,1,2):
        for indices in combinations(range(2),k):
            for targets in permutations(a,k):
                m=list(b)
                for j,x in zip(indices,targets):
                    m[j]=x
                yield tuple(m)


def rectangles():
    stats=Counter()
    for low,high in product(matchings((0,1),(4,5)),matchings((2,3),(6,7))):
        x,y=low
        z,w=high
        second={x,y,z,w}
        c=len({0,1,2,3}&second)
        nonzero=[{0,2},{1,3},{0,1,2,3},{x,z},{y,w},second]
        distinct={frozenset(v) for v in nonzero}
        d=6-len(distinct)
        assert d<=[0,0,1,1,3][c] and d-c<=-int(c>0)
        def value(t):
            return sum((-1 if i in (0,1,4,5) else 1)*2**(3*i) for i in t)
        assert len({value(t) for t in nonzero})==len(distinct)
        stats[c,d]+=1
    print('Shared exponents and mergers',dict(sorted(stats.items())))
    assert sum(stats.values())==49


def scalars():
    a=Q('.3672')
    assert a-1+Q('1.99')*a>0
    assert Q('4.37')*a*a/(1-2*a)<Q('2.219')
    for f,h,g,d in product(map(Q,[0,1,2]),map(Q,[0,1,2]),
                           (Q(-3),Q(-2,5),Q(1,7)),(Q(0),Q(3,5),Q(1))):
        if h>=f:
            gap=(1-2*d)*f+d*d*h-2*(f-d*h)*g+h*g*g
            assert gap==f*(g+d-1)**2+(h-f)*(g+d)**2 and gap>=0
    y=Q('.29')
    assert y*y-Q('2.219')*(y-3*y*y)==Q('.0004437')
    assert Q('2.219')/(1+3*Q('2.219'))<Q('.28981')<y
    print('Mixed estimate and density gap checked')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    shapes()
    degree_graphs()
    centered()
    rectangles()
    scalars()
