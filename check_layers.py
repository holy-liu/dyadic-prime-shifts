"""Verify the arithmetic and the entropy certificate in LAYERS.md.
Input numerical inequality for the simplex section is due to Aolin Han,
https://github.com/AolinHAN/Linnik-Goldbach-K3/tree/70309482945fc9009e916425d70f4536e67680e5
cert/results/integrals.txt, columns 2 and 5. Optional argument compares that file.
No use of the external program or the internet.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import os, re, shutil, subprocess, sys
from grid_inputs import inp

ROOT=Path(__file__).resolve().parent
# t*800, Han upper bound*10^10, beta*10^6 (zero for word count), cutoff, mass cap
ROWS=[
    (60,4043785322,43732,141356,3594476),
    (62,4002461375,45626,144855,3442978),
    (64,3960991369,47545,148363,3300827),
    (66,3879854796,49490,151879,3135237),
    (68,3838983700,51460,155408,3047194),
    (70,3797995805,53456,158950,3014660),
    (72,3730067244,55477,162508,2960741),
    (74,3689656732,57525,166080,2928666),
    (76,3630387578,59599,169671,2881621),
    (78,3590516099,61699,173283,2849973),
    (80,3550599469,63827,176914,2818289),
    (82,3498120947,65981,180571,2776634),
    (84,3458710686,68164,184252,2745352),
    (86,3410728066,70373,187963,2707266),
    (88,3371712061,72612,191704,2676297),
    (90,3326956027,74879,195481,2640772),
    (92,3284223399,77174,199296,2606853),
    (94,3245654872,79500,203153,2576239),
    (96,3204547373,81855,207059,2543610),
    (98,3166060401,84242,211021,2513061),
    (100,3126137288,86659,215053,2481372),
    (102,3086965652,89108,219185,2450279),
    (104,3048879974,90880,223443,2420049),
    (106,3010546038,92613,227703,2389621),
    (108,2972749875,94345,231963,2359621),
    (110,2935564121,96078,236223,2330105),
    (112,2898724152,97811,240483,2300863),
    (114,2862576466,99544,244743,2272171),
    (132,2550871970,0,248190,2024755),
    (134,2515379493,0,248934,1996583),
    (136,2479228435,0,251164,1967888),
    (138,2442265625,0,253394,1938549),
    (140,2404320279,0,255624,1908430),
    (142,2365207371,0,257854,1877384),
    (144,2324722894,0,260084,1845249),
    (146,2282639921,0,262314,1811846),
    (148,2238699969,0,264544,1776969),
    (150,2192612410,0,266774,1740387),
    (152,2144036104,0,269004,1701829),
    (154,2092578300,0,271234,1660985),
    (156,2037763512,0,273464,1617475),
    (158,1979017831,0,275694,1570846),
    (160,1915633759,0,277924,1520535),
    (162,1849826536,0,280154,1468300),
    (164,1784470971,0,282383,1416424),
    (166,1719608689,0,284614,1364940),
    (168,1655263109,0,286844,1313866),
    (170,1591455424,0,289074,1263218),
    (172,1528196564,0,291304,1213007),
    (174,1465486097,0,293534,1163230),
    (176,1403321650,0,295764,1113887),
    (178,1341697552,0,297994,1064973),
    (180,1280608812,0,300224,1016484),
    (182,1220070627,0,302454,968432),
    (184,1160128248,0,304684,920852),
    (186,1100877527,0,306914,873822),
    (188,1042512503,0,309144,827495),
    (190,985355418,0,311374,782126),
    (192,929932783,0,313604,738135),
    (194,877043937,0,315834,696154),
    (196,827861472,0,318064,657116),
    (198,784052536,0,320294,622342),
]
S=10**6
U=10**24

def root(x):
    assert x>=0
    n=isqrt(int(x*U*U))
    assert n*n<=x*U*U<(n+1)**2
    return Q(n,U),Q(n+1,U)

def smalllog(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    a=2*sum(z**k/k for k in range(1,54,2))
    n=int(a*U)
    assert 2*z**55/(55*(1-z*z))<Q(1,U)
    return Q(n,U),Q(n+2,U)

L,H=smalllog(Q(2))

def logs(x):
    assert x>0
    if x<1:
        a,b=logs(1/x)
        return -b,-a
    k=0
    while x>2:
        x/=2
        k+=1
    a,b=smalllog(x)
    return a+k*L,b+k*H

def hermite(t,b,s):
    # Monotone operations on rational endpoints.
    assert 0<b<Q(1,3)
    v=(1-b)/(1-2*b)
    rho=v*(v-1)/2
    assert 1<v<2 and 0<rho<1
    count=logs(v)[1]-b*logs(rho)[0]
    assert count<4*t*L
    A=s*L/Q('.852')
    B=s*H/Q('.852')
    assert 2*b<A
    y=(root(A)[0]+root(A-2*b)[0])/root(2*b)[1]
    assert y>1
    gain=A-root(B*(B-2*b))[1]+2*b*logs(y)[0]-H*Q('.00192')/Q('.852')
    assert gain>2*t*H
    return min(4*t*L-count,gain-2*t*H)

def layers(fi=None):
    assert Q(22,7)**2/(16*240**2)+Q('.8539')<Q('.85392')
    assert len(ROWS)==62
    rows=[]
    cost=p=0
    w=4123000
    test=[]
    if fi:
        data=[tuple(map(int,r.split())) for r in Path(fi).read_text().splitlines() if r.strip()]
        assert len(data)==104
    for a,D,k,q,m in ROWS:
        if fi:
            M,T,Y,f,d,g=data[(a-60)//2]
            assert (M,T,Y,d)==(800,a,122,D)
        t=Q(a,800)
        s=Q(q,S)
        assert 60<=a<200 and a%2==0 and 0<p+1<=q<322522
        assert 0<m<w
        if k:
            test.append(hermite(t,Q(k,S),s))
        else:
            assert s>Q('.099522')+Q('.892')*max(t,Q(1,6))
        assert max(Q(127,16),2/(3*t))*Q(D,10**10)<=Q(m,S)
        cost+=(q-p)*w
        rows.append((q,w))
        p,w=q,m
    cost+=(322522-p)*w
    rows.append((322522,w))
    assert cost==974207096998<974210000000
    lean=(ROOT/'DyadicChecks.lean').read_text(encoding='utf-8')
    raw=lean.split('def hhTable :')[1].split('theorem hh_total')[0]
    assert [(int(i),int(j)) for i,j in re.findall(r'\((\d+), (\d+)\)',raw)]==rows
    print('Hermite rows:',len(test),'min strict log margin >',int(min(test)*10**9),'* 10^-9')
    print('layers:',len(ROWS),'cost:',cost,'/ 10^12, gap:',10**12-cost,'/ 10^12')

def build(target):
    src=ROOT/'hermite_entropy.c'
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


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>2:
        raise RuntimeError('enable assertions; optional argument is cert/results/integrals.txt')
    layers(sys.argv[1] if len(sys.argv)==2 else None)
    with TemporaryDirectory(dir=ROOT) as folder:
        exe=Path(folder)/('entropy.exe' if os.name=='nt' else 'entropy')
        build(exe)
        subprocess.run([str(exe)],input=inp(),text=True,check=True)
