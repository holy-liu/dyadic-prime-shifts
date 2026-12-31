"""Integer upper estimates for the two phase sequences. Run with assertions on."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os, shutil, subprocess
from math import isqrt
import numpy as np
import check_far_phase as fp
import check_bidirectional as bd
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

def build(target):
    src=Path(__file__).resolve().with_name('sync_entropy.c')
    cc=shutil.which('clang') or shutil.which('gcc')
    if not cc: raise RuntimeError('Clang or GCC with signed __int128 required')
    opts=[cc,'-O3','-std=c11']
    lib=Path(cc).parent.parent/'lib'
    if os.name=='nt' and (lib/'lean').is_dir():
        # MinGW runtime bundled with Lean. No external C headers required.
        rt=next((lib/'clang').glob('*/lib/windows/libclang_rt.builtins-x86_64.a'))
        opts+=['-fuse-ld=lld','-nostdinc','-nostdlib','-L',str(lib),
               str(lib/'crt2.o'),str(lib/'crtbegin.o'),str(src)]
        opts+=['-lmingw32','-lmingwex','-lmsvcrt','-lkernel32']*2
        opts+=[str(lib/'crtend.o'),str(rt)]
    else:
        opts+=[str(src),'-lm']
    subprocess.run(opts+['-o',str(target)],check=True)


# Objective, charges in thousandths, number of candidates, upper bound in
# millionths including the 22-unit interpolation allowance.
ROWS = [
    (0,195,195,38,529800), (0,195,390,38,639700),
    (0,390,390,38,781100), (0,223,223,45,545500),
    (1,140,140,44,590900), (1,140,280,38,631000),
    (1,280,280,40,648500), (1,260,260,40,634200),
]
MATRIX = [
    ((5000,5174,6222), (5174,5298,6397), (6222,6397,7811)),
    ((4850,5183,5922), (5183,5909,6310), (5922,6310,6485)),
]


def bellman():
    assert F('1.004')**2 > 1+F('.08')**2
    assert F('1.004')*F(22,7)**2/(8*N*N) < F('.000022')
    with TemporaryDirectory() as tmp:
        target=Path(tmp)/('words.exe' if os.name=='nt' else 'words')
        build(target)
        data=[str(len(ROWS)),inp()]
        data.extend(' '.join(map(str,row[:4])) for row in ROWS)
        process=subprocess.run(
            [str(target)], check=True, input='\n'.join(data), text=True,
            stdout=subprocess.PIPE,
            creationflags=getattr(subprocess,'BELOW_NORMAL_PRIORITY_CLASS',0))
        answers=process.stdout.strip().splitlines()
        assert len(answers)==len(ROWS)
        for row,line in zip(ROWS,answers):
            k,i,j,r,bound=row
            h,u,v,m=map(int,line.split())
            assert (h,u,v)==(k,i,j) and m+22<=bound
            print('Objective',k,'charges',i,j,'residual',m)
        results={(k,i,j):t for k,i,j,r,t in ROWS}
        for k,charge in enumerate([195,140]):
            for x,y in [(1,1),(1,2),(2,2)]:
                assert results[k,x*charge,y*charge]<=100*MATRIX[k][x][y]
        for k,d,threshold in [(0,223,3672),(1,260,4420)]:
            assert results[k,d,d]-800*d < 100*threshold


def pressure():
    # Constant directions with tau*charge <= log 2.
    fp.constants()
    bd.support()
    assert max(abs(y)-F(8,100)*x for x,y in bd.vertices())<=F(485,1000)
    assert min(x for x,y in bd.vertices())>=-F(1,2)
    points=[(-3554600,0),(-1777300,0),(-396000,4950000),(-198000,2475000)]
    N,S,T=fp.N,fp.S,fp.T
    c,s=fp.trig()
    table=fp.logtab()
    assert N==512 and S==10**8 and T==10**6
    a,b=np.array(points,dtype=np.int64).T
    a,b=a[:,None],b[:,None]
    assert abs(a).max()<=4*T and b.min()>=0 and b.max()<=5*T
    w=fp.ceil(a*c-b*np.roll(s,N),T)
    assert abs(w).max()<10*S
    # This iteration only selects rounded log potentials.
    weights=np.exp(w/S)
    p=np.ones((len(points),N))
    y=np.empty_like(weights)
    for i in range(550):
        y[:,::2]=p
        y[:,1::2]=np.sqrt(p*np.roll(p,-1,axis=1))
        y*=weights
        p=y[:,:N]+y[:,N:]
        p/=p.max(axis=1)[:,None]
    f=np.rint(S*np.log(p)).astype(np.int64)
    assert np.max(np.abs(f))<300*S
    h=np.empty_like(w)
    h[:,::2]=f
    h[:,1::2]=fp.ceil(f+np.roll(f,-1,axis=1),2)
    r=w+h
    up=(fp.softmax(r[:,:N],r[:,N:],table)-f).max(axis=1)
    for i,(x,y) in enumerate(points):
        norm=isqrt(x*x+y*y)+1
        upper=int(up[i])+fp.ceil(10*S*norm,8*N*N*T)
        k,j=i//2,i%2+1
        tau=max(-x,y)
        assert (x,y)==((-tau,0) if k==0 else (-tau*8//100,tau))
        assert not k or 8*tau%100==0
        assert F(tau*j*[195,140][k],T*1000) < F(69314717,S)
        assert F(upper*T,tau*S)<F(MATRIX[k][0][j],10000)
        print('Direction',x,y,'pressure upper in 1e-8 units',upper)


def records():
    vs=fp.vertices()
    assert len(vs)==11
    def lengths(v,b):
        w=fp.parts(*v,b)
        return [F(t,sum(w)) for t in w]
    def mix(v,w,C):
        p,q=lengths(v,0),lengths(w,1)
        return sum(C[i][j]*r*t for i,r in enumerate(p) for j,t in enumerate(q))/10000
    for k,(C,charge,cut) in enumerate(zip(MATRIX,[390,280],[3628,4409])):
        assert all(C[i][j]==C[j][i] for i in range(3) for j in range(3))
        top=max((mix(v,w,C)+mix(w,v,C))/2-2*charge*(v[0]+w[0])/10**7
                for i,v in enumerate(vs) for w in vs[:i+1])
        assert top<F(cut,10000)
        print('Objective',k,'record upper coefficient',top)
    assert F(3628,10000)<F('.3672') and F(4409,10000)<F('.442')
    assert F('.941')*F('.35')>F('.32')
    assert F('.99')*F('.15')>F('.14')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    pressure()
    records()
    bellman()
