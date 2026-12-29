"""Finite checks for SHIFTS.md, standard library only."""
from fractions import Fraction as Q
from math import cos, pi
from cmath import exp

def character(t):
    return exp(2j*pi*t)

def gram():
    # All subsets of test frequencies on a 13-point circle.
    M=13
    E=[character(k/M) for k in range(M)]
    w=[1,0,3,2,5,0,2,3,5,0,1,2,0]
    A=[(j-5)/6 for j in range(M)]
    d=sum(w)
    b=max(abs(sum(w[i]*E[i*j%M] for i in range(M))) for j in range(1,M))
    x=[sum(w[i]*A[i]*E[i*j%M] for i in range(M)) for j in range(M)]
    c=sum(p*q*q for p,q in zip(w,A))
    for mask in range(1<<M):
        J=[j for j in range(M) if mask>>j&1]
        z=[x[j].conjugate()/abs(x[j]) if abs(x[j])>.0001 else 1 for j in J]
        g=sum(w[i]*abs(sum(v*E[i*j%M] for j,v in zip(J,z)))**2 for i in range(M))
        assert g<=len(J)*d+len(J)**2*b+1e-7
        assert sum(abs(x[j]) for j in J)**2<=c*g+1e-6
    return 1<<M

def check_sets():
    count=0
    for n in range(1,11):
        for mask in range(1<<n):
            A={i for i in range(1,n+1) if mask>>(i-1)&1}
            if not A:continue
            for k in range(23):
                a=sum(character(k*t/23) for t in A)
                phi=sum(cos(2*pi*k*(x-y)/23) for x in A for y in A)
                assert abs(phi-abs(a)**2)<1e-8
            for l in range(1,n+1):
                D=[d for d in range(1,n//l+1)
                    if any(d*j in A for j in range(1,l+1))]
                assert len(D)<=l*len(A)
            count+=1
    return count

def patterns():
    # A finite atomic measure and simultaneous linear, quadratic and cubic phases.
    polys=[(1,), (0,1),(-2,1),(1,0,-3)]
    def val(p,n):
        return sum(a*n**j for j,a in enumerate(p,1))
    for pts in (((1,3),(2,5)), ((2,7),(1,2),(4,5))):
        N=2000
        for bad in ({0,2,3,6},{0,4,-15,70,490,-210}):
            lost={n for n in range(1,N+1) if any(val(p,n) in bad for p in polys)}
            assert len(lost)<=len(bad)*sum(map(len,polys))
            l=1
            for _,b in pts:l*=b
            good=set()
            for d in range(1,N//l+1):
                n=d*l
                assert all(abs(character((a*val(p,n)%b)/b)-1)<1e-8 for a,b in pts for p in polys)
                good.add(n)
            assert len(good-lost)>=N//l-len(lost)
    for m in range(1,11):
        for n in range(1,61):
            for k in range(1,9):
                # C_{+-}(v) and C_{-+}(v) are C_{+-}(v) and C_{+-}(-v).
                a=character(m/11)
                d=character(n/61)
                v=character(k/9)
                z=a*d.conjugate()
                assert abs((z*v).real+(z*v.conjugate()).real-2*z.real*v.real)<1e-8

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    assert Q(974207096998,10**12)<Q('.97421')
    assert 1-Q('.97421')-Q('.0006')>Q('.025')
    assert 1-Q('.97421')-Q('.0004')>Q('.0253')
    assert Q('.0253')-Q('.001')>5*Q('.0048')
    print('Gram subsets',gram(),'difference sets',check_sets())
    patterns()
    print('fiber counts, dilation, signed shifts and margins checked')
