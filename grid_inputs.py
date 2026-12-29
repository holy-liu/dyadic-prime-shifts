"""Rational trigonometric and entropy enclosures for hermite_entropy.c."""
from math import floor,ceil,factorial
from fractions import Fraction as F
from functools import lru_cache
T=10**9
N=240
def atinv(x):
    return sum(F((-1)**k,(2*k+1)*x**(2*k+1)) for k in range(22))

def trig(j):
    # pi = 16 arctan(1/5) - 4 arctan(1/239)
    if j%(N//2)==0:return ((0,T),(T,0),(0,-T),(-T,0))[j//(N//2)]
    pi=16*atinv(5)-4*atinv(239)
    z=F(floor((j% (N//2))*pi/N*10**20),10**20)
    eps=F(1,10**18)
    assert F(2**30,factorial(30))+F(20,5**45)+F(1,10**20)<eps
    x,y=[sum((-1)**(i//2)*z**i/factorial(i) for i in range(a,30,2)) for a in [1,0]]
    u,v=[(x,y),(y,-x),(-x,-y),(-y,x)][j//(N//2)]
    def tick(b):
        if j%(N//6)==0 and abs(abs(b)-F(1,2))<eps:
            return T//2 if b>0 else -(T//2)
        assert floor((b-eps)*T)==floor((b+eps)*T)
        return floor(b*T)
    return tick(u),tick(v)
def arct(y):
    w=(y-1)/(y+1)
    return 2*sum((w**i)/i for i in range(1,46,2))
@lru_cache(None)
def log2(k):
    d=k.bit_length()-1
    ln=arct(F(2))
    a=arct(F(k,1<<d))
    e=F(1,10**20)
    assert F(3,3**47)<e
    return d+a/(ln+e),d+(a+e)/ln

def Htable(j):
    l0,h0=log2(2000)
    l1,h1=log2(1000+j)
    l2,h2=log2(1000-j)
    f=F(1000+j,2000)
    h=h0-f*l1-(1-f)*l2
    return min(T,ceil(h*T)),floor(T*(l1-h2)*250/j),ceil(T*(h1-l2)*250/j)
def inp():
    return "\n".join(" ".join(map(str,row))for row in
        [trig(j) for j in range(2*N)]+[Htable(j) for j in range(1,999)])
