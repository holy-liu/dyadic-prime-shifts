"""Upper sums for three disjoint bands. Use assertions throughout."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os, shutil, subprocess
from fractions import Fraction as Q
from math import factorial as fac, comb, ceil, floor
from functools import lru_cache

G=10**8
def integral(E,M,lo,hi,n):
    return sum(Q(c)*((hi**(j+n+1)-lo**(j+n+1))/Q(j+n+1)) for j,c in enumerate(E))*M

@lru_cache(None)
def density(k,r,i,j):
    # On j<y<j+1 the conditional density of the sum of i coordinates
    # times section volume has the listed polynomial coefficients.
    a=[sum((-1)**u*comb(i,u)*comb(i-1,t)*(-u)**(i-1-t)
           for u in range(j+1)) for t in range(i)]
    m=k-i
    b=[sum((-1)**(u+t)*comb(m,u)*comb(m-1,t)*(r-u)**(m-1-t)
           for u in range(r-j)) for t in range(m)]
    ans=[0]*(k-1)
    for u,x in enumerate(a):
        for w,y in enumerate(b):
            ans[u+w]+=x*y
    return ans,Q(1,fac(i-1)*fac(m-1))

def volume(k,r):
    return Q(sum((-1)**j*comb(k,j)*(r-j)**(k-1) for j in range(r)),fac(k-1))

@lru_cache(None)
def partial(k,r,i,z,ex):
    # Conditional truncated moment on [z,infinity).
    res=Q(0)
    for j in range(max(0,r-k+i),min(i,r)):
        l=max(z,Q(j))
        if l<j+1:res+=integral(*density(k,r,i,j),l,Q(j+1),ex)
    return res/volume(k,r)
WEIGHTS = (
    ((2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38),
     (9991166, 9622135, 9092982, 8564217, 7907476, 7250872, 6764493, 6278658, 5664633, 5050401, 4504986, 3960120, 3491009, 3018045, 2119556, 1268104, 379320, -67209, 0),
     ()),
    ((4, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43),
     (9981895, 9797398, 9428176, 9059206, 8690384, 8320887, 7951436, 7582124, 7212998, 6843884, 6474769, 6105568, 5694712, 5274657, 4845829, 4221202, 3559836, 2855914, 1892866, 973810, 0),
     ((4, 3, 3022734), (4, 6, -3056546), (4, 12, -4855813), (4, 18, -1503494), (8, 3, -295658), (8, 6, -6783992), (8, 12, 2244687), (8, 18, -263837), (12, 3, -5705541), (12, 6, 12986728), (12, 12, -666444), (12, 18, 200647), (16, 3, -2460228), (16, 6, -2374865), (16, 12, -187707), (16, 18, -95267), (20, 3, -2636841), (20, 6, 5160663), (20, 12, 95832), (20, 18, 136029), (24, 3, 6956679), (24, 6, -4133179), (24, 12, 1039264), (24, 18, -1241384), (28, 3, 11492183), (28, 6, -21825131), (28, 12, -5289214), (28, 18, -4413283), (32, 3, -8682187), (32, 6, 31537486), (32, 12, -45575678), (36, 3, -339116), (36, 6, 14069661))),
    ((6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44),
     (9979533, 9596537, 9211707, 8826720, 8441969, 8056470, 7670738, 7284849, 6899161, 6513765, 6128459, 5791175, 5468153, 5158090, 4590798, 3975882, 3321858, 2224228, 1083138, 0),
     ((4, 3, 1012734), (4, 6, -2828054), (4, 12, -6615737), (4, 18, 2203438), (8, 3, -1659928), (8, 6, -4683131), (8, 12, 2425202), (8, 18, -423744), (12, 3, -724533), (12, 6, 8141529), (12, 12, -1401112), (12, 18, 660634), (16, 3, 305555), (16, 6, -3420979), (16, 12, -418507), (16, 18, -1496450), (20, 3, 106659), (20, 6, 1369344), (20, 12, 1912849), (20, 18, -2208694), (24, 3, 794083), (24, 6, -587373), (24, 12, 1178603), (24, 18, 2248788), (28, 3, 245453), (28, 6, -16949801), (28, 12, 906242), (32, 3, 6448633), (32, 6, -4443667), (32, 12, -1771519), (36, 3, 5538097), (36, 6, 2201760))),
    ((8, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (9985898, 9788502, 9374523, 8957758, 8540346, 8123017, 7705138, 7286785, 6867899, 6448601, 6030563, 5604683, 5178427, 4751253, 4495829, 4260387, 4045192, 2828206, 1440158, 0),
     ((4, 3, 2482398), (4, 6, -12214066), (4, 12, 4191262), (4, 18, -332059), (8, 3, -7308414), (8, 6, 4653566), (8, 12, 112370), (8, 18, -278833), (12, 3, 6472260), (12, 6, -376895), (12, 12, -65072), (12, 18, 333509), (16, 3, -2636577), (16, 6, 833566), (16, 12, -1958462), (16, 18, -1105588), (20, 3, 1523341), (20, 6, 91814), (20, 12, 2986173), (20, 18, -7054527), (24, 3, -1170104), (24, 6, -2730868), (24, 12, 8045075), (24, 18, 1562714), (28, 3, -9901354), (28, 6, -7001466), (28, 12, 1945206), (32, 3, 10113065), (32, 6, -65127), (32, 12, -30880), (36, 3, 12396684))),
    ((10, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (9992823, 9779124, 9351731, 8885302, 8418470, 7951088, 7483558, 7016762, 6549951, 6083938, 5607104, 5125457, 4640516, 4133908, 3619191, 3094285, 2406258, 1569047, 0),
     ((4, 3, -2444802), (4, 6, -1666001), (4, 12, -563339), (4, 18, -677140), (8, 3, -1745656), (8, 6, 1259572), (8, 12, 68332), (8, 18, -172923), (12, 3, 3289226), (12, 6, 2714710), (12, 12, -13319), (12, 18, -305009), (16, 3, 2720503), (16, 6, -5931417), (16, 12, 28442), (16, 18, -1614491), (20, 3, -4781202), (20, 6, 7834497), (20, 12, -5356084), (20, 18, -3467958), (24, 3, -1267368), (24, 6, -310995), (24, 12, 5296367), (24, 18, 3530912), (28, 3, -25551063), (28, 6, 946618), (28, 12, -282871), (32, 3, 16349276), (32, 6, 8173327), (36, 3, 0))),
    ((12, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10085803, 9833077, 9327580, 8821622, 8280712, 7746543, 7208746, 6672885, 6143479, 5608926, 5075099, 4536090, 3978224, 3417992, 2841286, 2125967, 1391792, 0),
     ((4, 3, -2476182), (4, 6, -804392), (4, 12, -885540), (4, 18, -585573), (8, 3, 3352816), (8, 6, -2248218), (8, 12, 1191995), (8, 18, 64470), (12, 3, 4560022), (12, 6, 1739768), (12, 12, 490240), (12, 18, -3079434), (16, 3, -3524102), (16, 6, 1425457), (16, 12, -482523), (16, 18, -1696106), (20, 3, 8887337), (20, 6, -10710148), (20, 12, -5487600), (20, 18, -3494572), (24, 3, -2079921), (24, 6, -4463971), (24, 12, -2427080), (28, 3, -7092282), (28, 6, -2913505), (28, 12, -1456752), (32, 3, 0))),
    ((14, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10382962, 10063398, 9424069, 8783750, 8141264, 7523693, 6898727, 6265214, 5643994, 5025468, 4420012, 3791887, 3147429, 2519625, 1811292, 1017117, 0),
     ((4, 3, -575618), (4, 6, -1611094), (4, 12, -1408262), (4, 18, -592596), (8, 3, 1028845), (8, 6, 2565233), (8, 12, 3322953), (8, 18, -1027109), (12, 3, 9608062), (12, 6, -7363486), (12, 12, -187276), (12, 18, -280077), (16, 3, 8116292), (16, 6, -6945590), (16, 12, -3506741), (16, 18, -2345299), (20, 3, 1660538), (20, 6, 67481), (20, 12, 33329), (20, 18, 22220), (24, 3, -3916853), (24, 6, -1963755), (24, 12, -981877), (28, 3, 0), (28, 6, 0), (32, 3, 0))),
    ((16, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10435062, 10088938, 9396462, 8702883, 8006957, 7307138, 6603255, 5892296, 5201782, 4562286, 3911409, 3295662, 2677226, 2062227, 1202542, 0),
     ((4, 3, -5086196), (4, 6, -2850231), (4, 12, 1619079), (4, 18, 451897), (8, 3, 2778667), (8, 6, 4841573), (8, 12, 7092476), (8, 18, 4523036), (12, 3, -4594078), (12, 6, -1356628), (12, 12, 263915), (12, 18, 175943), (16, 3, -2830316), (16, 6, -2711346), (16, 12, -1374595), (16, 18, -916397), (20, 3, -450299), (20, 6, -225150), (20, 12, -112575), (24, 3, 30588), (24, 6, 15294), (24, 12, 7647), (28, 3, 0))),
    ((18, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10596025, 10176837, 9338150, 8498013, 7654966, 6807439, 5953954, 5093338, 4224290, 3338910, 2442624, 1591665, 943617, 810301, 0),
     ()),
    ((20, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (8390263, 8038748, 7336558, 6638586, 5949966, 5277635, 4630367, 4018797, 3455413, 2954504, 2531823, 2203417, 1983614, 0),
     ()),
    ((22, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (9981002, 9650306, 8988924, 8327591, 7666367, 7005332, 6344582, 5684238, 5024435, 4365328, 3707088, 3049912, 0),
     ()),
    ((24, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10000006, 9664885, 8994643, 8324402, 7654160, 6983919, 6313677, 5643435, 4973193, 4302951, 3632709, 0),
     ()),
    ((26, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10000000, 9660326, 8980978, 8301630, 7622283, 6942935, 6263587, 5584239, 4904891, 4225543, 0),
     ()),
    ((28, 29, 31, 33, 35, 37, 39, 41, 43, 45),
     (10000000, 9655647, 8966942, 8278237, 7589532, 6900826, 6212121, 5523416, 4834711, 0),
     ()),
)

from math import isqrt
def rootq(z):
    assert z>=0
    a=isqrt(z.numerator//z.denominator)
    return a+int(a*a<z)

@lru_cache(None)
def recips(j,k,r):
    # G/(j^(1-r/k)(j+1)^(r/k)), G log(1+1/j)
    z=Q(G**k,j**(k-r)*(j+1)**r)
    a=int(float(z)**(1/k))
    while a**k<z:a+=1
    while (a-1)**k>=z:a-=1
    u=Q(1,2*j+1)
    p=2*G*sum(u**(2*i+1)/(2*i+1)for i in range(18))
    b=ceil(p)
    assert p+2*G*u**37/(37*(1-u*u))<=b
    return a,b
def powers():
    # Use exp(1/200) < sum through degree 5 plus a geometric tail.
    v=sum(Q(1,200**j*fac(j))for j in range(6))+Q(2,200**6*fac(6))
    d=10**17
    z=d
    for i in range(1401):
        yield str(ceil(Q(z*G,d)))
        z=ceil(z*v)

@lru_cache(None)
def moment(k,r,e,x,y):
    a=max(x,y)
    return partial(k,r,e,a,2)-(x+y)*partial(k,r,e,a,1)+x*y*partial(k,r,e,a,0)
@lru_cache(None)
def hinge(k,r,e,x):
    return partial(k,r,e,x,1)-x*partial(k,r,e,x,0)
@lru_cache(None)
def rad(n,k,r,e,l):
    # Units are G. The derivative is with respect to the fractional sum.
    if e>len(WEIGHTS):return (0,0,{},(),{})
    points,val,extra=WEIGHTS[e-1]
    m=Q(e*r,k)
    z=[Q(n*x,80)-l for x in points]
    assert z[0]<=0
    factor=(-1)**(e+1)*G//10**7
    d0=0
    jumps={}
    b=g=0
    for a,w,h,y in zip(z,z[1:]+[n+1],val,val[1:]+(0,)):
        d=Q((y-h)*factor,e)/(w-a)
        if a<=m<w:
            b=Q(h*factor,e)+d*(m-a)
            g=d
        if 0<a<e:jumps[a]=d-d0
        d0=d
    ratios=sorted(set(R for p,R,v in extra))
    ramps=[]
    for R in ratios:
        x=z[-1]-Q(n*R,80)
        y=z[-1]
        c=1/(y-x)
        P=min(Q(1),max(Q(0),(y-m)*c))
        D=-c if x<=m<y else 0
        ramps.append((x,y,c,P,D,R))
    return b,g,jumps,tuple(ramps),extra
@lru_cache(None)
def cross(k,r,e,A,B):
    # E[(ramp_1-ramp_1(mu))(ramp_2-ramp_2(mu))].
    x,y,c,P,_,_=A
    z,w,d,Q1,_,_=B
    if min(x,z)>=e or y<=0 or w<=0 or x>=e or z>=e:return 0
    term=moment(k,r,e,x,z)-moment(k,r,e,x,w)-moment(k,r,e,y,z)+moment(k,r,e,y,w)
    return ((1-P)*(1-Q1)+(1-P)*d*(hinge(k,r,e,w)-hinge(k,r,e,z))
           +(1-Q1)*c*(hinge(k,r,e,y)-hinge(k,r,e,x))+c*d*term)
@lru_cache(None)
def getangles(n,k,r,e,j):
    if e>len(WEIGHTS):return {}
    factor=(-1)**(e+1)*G//10**7
    z={}
    for p,R,b in WEIGHTS[e-1][2]:
        assert (p*n)%80==0
        if j>=n*p//80:
            a,d=z.get(R,(0,0))
            d1=Q(b*factor,n)
            z[R]=a+d1*(j-n*p//80+Q(r,k)),d+d1
    return z
def tableentry(n,k,r,e,l,j,var):
    m=Q(e*r,k)
    b,d,jumps,ramps,extra=rad(n,k,r,e,l)
    C=h=0;vals=[]
    if extra:
        jumps=jumps.copy()
        ang=getangles(n,k,r,e,j)
        for A in ramps:
            x,y,inv,P,D,R=A
            if R not in ang:continue
            a,a1=ang[R]
            b+=a*P;d+=a*D;C+=a1*P
            if 0<x<e:jumps[x]=jumps.get(x,0)-a*inv
            if 0<y<e:jumps[y]=jumps.get(y,0)+a*inv
            if x<e and y>0 and a1:vals.append((A,a1))
        if vals:
            m2=sum(y*z*cross(k,r,e,A,B)for A,y in vals for B,z in vals)
            h+=rootq(var*m2)
    for x,a in jumps.items():
        if a>0:h+=a*(hinge(k,r,e,x)-max(0,m-x))
    assert h>=0
    return '%d %d %d %d'%(ceil(b)+2*(e+1),ceil(d),ceil(C),ceil(h))
def data70(k,n,r):
    assert n%40==0
    v=n//40
    assert partial(k,r,1,Q(0),0)==1 and partial(k,r,1,Q(0),1)==Q(r,k)
    var=partial(k,r,1,Q(0),2)-Q(r,k)**2
    yield '%d %d %d %d'%(n,k,r,ceil(G*var/(k-1)))
    for j in range(v,n+1):yield '%d %d'%recips(j,k,r)
    for e in range(1,k):
        if e>len(WEIGHTS):
            yield '0'
            continue
        t,coeff,extras=WEIGHTS[e-1]
        L=(n*t[-1]-1)//80
        yield str(L)
        pk=sorted(set(p*n//80 for p,R,b in extras))
        for l in range(e*v,L+1):
            j=v;hi=l-(e-1)*v
            for end in [u-1 for u in pk if u<=hi]+[hi]:
                a=tableentry(n,k,r,e,l,j,var)
                b=' '+tableentry(n,k,r,e,l,end,var) if end>j else ''
                yield f'{end} {a}{b}'
                j=end+1
    rad.cache_clear()
    getangles.cache_clear()
    cross.cache_clear()
    moment.cache_clear()

grids70=[(2,800),(3,1200),(4,800),(5,520),(6,320),(7,240),(8,200),
         (9,160),(10,120),(11,80),(12,80),(13,80),(14,40),(15,40),(16,40)]
def slices(program,grid=grids70):
    costs=[]
    for k,n in grid:
        assert n%40==0 and 2<=k<=16
        assert (k*(k+3)*2**(k-2)*2*G)**2*(G//(4*(k-1))+1)<2**127
        total=Q(0);num=0
        for r in range(1,k):
            data='\n'.join(powers())+'\n'+'\n'.join(data70(k,n,r))+'\n'
            out=subprocess.run([program],input=data,text=True,stdout=subprocess.PIPE,check=True)
            a,b,c,boxes,q=map(int,out.stdout.split())
            assert (a,b,c)==(n,k,r) and boxes>0 and q>=0
            num+=boxes
            total+=volume(k,r)*Q(q,10**15)
        print(k,n,num,round(float(total),11),flush=True)
        costs.append(total)
    return sum(costs)

# Each model is a polynomial in 0<=u<=1 at s=(j+u)/DENS.
# Coefficients and uniform errors are in units 1/T.
DENS=10000
T=10**22
D=6
V=DENS//40
LIM=9*DENS//16
LEVELS=(6160,)
ZERO=(0,)*(D+2)
ONE=(T,)+(0,)*(D+1)
def U(x,y):
    return -((-x)//y)
def plus(p,q):
    return tuple(a+b for a,b in zip(p,q))
def divmodel(p,j):
    assert j>0
    a=loss=0
    q=[]
    for b in p[:D+1]:
        a,h=divmod(DENS*b-a,j)
        loss+=h
        q.append(a)
    return tuple(q)+(U(DENS*p[-1]+loss+abs(a),j),)
def cumstep(val,err,p):
    # One full cell of integration.
    z=[val]
    rem=U(err*DENS+p[-1]+abs(p[D]),DENS)
    for h in range(1,D+1):
        a,q=divmod(p[h-1],DENS*h)
        z.append(a)
        rem+=int(q!=0)
    return sum(z),rem,tuple(z)+(rem,)
def sievemodel():
    f=[[ZERO]*(DENS+1)for i in range(2)]
    for j in range(1,2*V):f[0][j]=divmodel(plus(ONE,ONE),j)
    vals=[2*T,0]
    errs=[0,0]
    for j in range(2*V,DENS+1):
        for a in range(2):
            vals[a],errs[a],z=cumstep(vals[a],errs[a],f[1-a][j-V])
            f[a][j]=divmodel(z,j)
    return f
def ordinary(n):
    c=[[ONE]*(n+1)];w=[[ZERO]*(n+1)]
    for k in range(1,17):
        val=err=0
        f=[ZERO]*(n+1);q=[ZERO]*(n+1)
        for j in range(k*V,n+1):
            f[j]=divmodel(c[-1][j-V],j)
            val,err,q[j]=cumstep(val,err,f[j])
        w.append(f);c.append(q)
    return w,c
def linproduct(p,h,l,F):
    # p(u) times (h+l*u)/F
    c=[];d=0
    for a in p[:D+1]:
        c.append((a*h+d*l)//F)
        d=a
    return tuple(c)+(D+1+U((abs(h)+abs(l))*p[-1]+abs(l*d),F),)
def massmodels():
    w,C=ordinary(LIM)
    Z=[[ZERO]*(LIM+1)for _ in range(len(WEIGHTS)+1)]
    step=DENS//80
    for e,(t,u,extra) in enumerate(WEIGHTS,1):
        for x,y,a,b in zip(t,t[1:],u,u[1:]):
            H=(y-x)*step
            for j in range(x*step,y*step):
                Z[e][j]=linproduct(w[e][j],a*H+(b-a)*(j-x*step),b-a,H*10**7)
    for p in sorted({p for t,u,extra in WEIGHTS for p,R,b in extra}):
        h=p*step
        B=[ZERO]*(LIM+1)
        val=err=0
        for j in range(h,LIM+1):
            val,err,B[j]=cumstep(val,err,divmodel(ONE,j))
        for e in range(2,9):
            val=err=0
            bnew=[ZERO]*(LIM+1)
            t,u,extra=WEIGHTS[e-1]
            end=t[-1]*step
            opt=[(R*step,z)for a,R,z in extra if a==p]
            for j in range(h+(e-1)*V,LIM+1):
                p0=C[e-1][j-h]
                b=divmodel(plus(p0,B[j-V]),j)
                val,err,bnew[j]=cumstep(val,err,b)
                if not opt or j>=end:continue
                q=plus(p0,linproduct(b,-h,0,DENS))
                for a,z in opt:
                    r=min(a,end-j)
                    Z[e][j]=plus(Z[e][j],linproduct(q,z*r,-z if end-j<=a else 0,a*10**7))
            B=bnew
    return Z
def span(p):
    r=sum(abs(a)for a in p[1:])
    return p[0]-r,p[0]+r
def basic70(f):
    Z=massmodels()
    H=fac(2*D+1)
    A=[[H*fac(i)*fac(j)//fac(i+j+1)for j in range(D+1)]for i in range(D+1)]
    out=[]
    for u in LEVELS:
        res=(f[0][u][0]+f[0][u][-1])*T*H*DENS
        err=0
        for e in range(1,len(Z)):
            sgn=(-1)**e
            for j in range(e*V,WEIGHTS[e-1][0][-1]*(DENS//80)):
                a=Z[e][j]
                b=f[e%2][u-j-1]
                val=sum(v*sum(w*t for w,t in zip(b,row))for v,row in zip(a,A))
                cost=a[-1]*sum(map(abs,b))+b[-1]*sum(map(abs,a[:-1]))
                res+=sgn*val+H*cost
                err+=cost
        out.append(Q(res,T*T*H*DENS))
        print('base',u,float(out[-1]),'model error',err/(T*T*DENS),flush=True)
    return out

import itertools
def poly70(t,c,x):
    for i in range(len(t)-1):
        if t[i]<=x<=t[i+1]:
            return c[i]+Q((x-t[i])*(c[i+1]-c[i]),t[i+1]-t[i])
    assert 0
def gcheck(e,cap=Q(31)):
    t,c,marks=WEIGHTS[e-1]
    if not marks:
        if e==1: assert all(v>=0 for j,v in zip(t,c)if j<=32)
        else: assert min(c)>=0
        return 0
    knots=sorted({2,cap,*[p for p,R,z in marks if p<cap]})
    cuts=sorted({*t,*[t[-1]-R for p,R,z in marks if t[-1]-R>t[0]]})
    hv={s:{p:sum(Q(z,80)*min(1,Q(t[-1]-s,R))for x,R,z in marks if x==p)for p in knots}for s in cuts}
    def hor(s,x):
        return sum(h*max(0,x-p)for p,h in hv[s].items())
    best=Q(10**8)
    chosen=None
    for y in itertools.combinations_with_replacement(knots,e-1):
        total=sum(y)
        if total+2>t[-1]:continue
        aa={s:poly70(t,c,s)+sum(hor(s,z)for z in y)for s in cuts}
        xs=sorted({p+total for p in knots}|set(cuts))
        for lo,hi in zip(xs,xs[1:]):
            if lo<total+2 or hi>min(total+cap,t[-1]):continue
            left=max(s for s in cuts if s<=lo);right=min(s for s in cuts if s>=hi)
            def val(x):
                z=x-total
                return ((aa[left]+hor(left,z))*(right-x)+(aa[right]+hor(right,z))*(x-left))/(right-left)
            a,b=val(lo),val(hi)
            h=val(Q(lo+hi,2))
            p=2*(a+b-2*h);q=b-a-p
            m=min(a,b,a-q*q/(4*p) if p>0 and -2*p<q<0 else a)
            if m<best:best=m;chosen=(y,lo,hi)
    assert chosen is not None
    return best

import numpy as np
# z, T extended as T(z') = t + a*(z-z')/1000
PARAM=((6160,2321,638,6110),)
def sieve_intervals(f):
    def ends(which,sign):
        a=np.array([sign*U(sign*y,10**16)for p in f[which] for y in [span(p)[int(sign>0)]]],dtype=np.int64)
        return a
    au,al,bu,bl=ends(0,1),ends(0,-1),ends(1,1),ends(1,-1)
    au=np.maximum.accumulate(au[::-1])[::-1].copy()
    bl=np.minimum.accumulate(bl[::-1])[::-1].copy()
    al[270:]=np.minimum.accumulate(al[270:])
    bu=np.maximum.accumulate(bu)
    au[:270]=75000000
    bl=np.maximum(bl,0)
    bl[:270]=0
    return au,al,bu,bl
def potential(level,lo,nom,tables,sgn,pos,neg):
    # lo stands for the lower bound on new r, nom the UPPER
    # bound on the old r. level is the new chi. All are integer ticks.
    au,al,bu,bl=tables
    ix=np.where(level<5400,0,np.maximum(0,lo))
    a,l=au[ix],bl[ix]
    old=al[nom] if sgn==1 else bu[nom]
    x,y=(pos,neg) if sgn==1 else (neg,pos)
    assert pos.min()>=0 and neg.min()>=0 and max(pos.max(),neg.max())<=6*10**7
    return (x*np.maximum(0,a-old)+y*np.maximum(0,old-l)+10**7-1)//10**7

def angular_data(e,n,idx):
    t,co,marks=WEIGHTS[e-1]
    h=n//80
    q=36*h
    coef={}
    b=np.zeros_like(idx)
    for x,y,l,r in zip(t,t[1:],co,co[1:]):
        assert q%((y-x)*h)==0
        v=(l*q+(r-l)*(idx-x*h)*(q//((y-x)*h)))*n
        b=np.where((idx>=x*h)&(idx<=y*h),v,b)
    for p,R,a in marks:
        assert q%(R*h)==0
        coef[p*h]=coef.get(p*h,0)+a*np.minimum((t[-1]*h-idx),R*h)*(q//(R*h))
    def H(x):
        z=0
        for p,v in coef.items():z=z+v*np.maximum(0,x-p)
        return z
    return b,H

def corner(e,n,idx,u):
    t,co,marks=WEIGHTS[e-1]
    h=n//80
    q=36*h
    v=n//40
    b,H=angular_data(e,n,idx)
    first=b+H(idx-u)
    if e<=2:
        second=H(u) if e==2 else 0
        return first+second,first+second
    knots=[v]+sorted({p*h for p,R,z in marks if p*h<=int(u.max())-(e-2)*v})
    low,high=10**18,-10**18
    for z in itertools.combinations_with_replacement(knots,e-2):
        s=sum(z)
        if s+v>int(u.max()):continue
        rest=sum(H(x)for x in z)+H(u-s)
        low=np.where(u>=s+v,np.minimum(low,rest),low)
        high=np.where(u>=s+v,np.maximum(high,rest),high)
    assert np.all(low<=high)
    return first+low,first+high

def spans(e,n,i,u):
    h=n//80
    den=n*(36*h)
    if e==1:
        a,b=corner(e,n,i,u)
        c,d=corner(e,n,i+1,u)
        return -(np.minimum(a,c)//den),-(-np.maximum(b,d)//den)
    a,b=corner(e,n,i,u)
    c,d=corner(e,n,i+1,u+1)
    l,g=corner(e,n,i,u+1)
    p,q=corner(e,n,i+1,u)
    lo=np.minimum(np.minimum(a,c),np.minimum(l,p))
    hi=np.maximum(np.maximum(b,d),np.maximum(g,q))
    delta=ceil(sum(Q(80*abs(v),4*R*n*n)for _,R,v in WEIGHTS[e-1][2]))
    return -(lo//den)+delta,-(-hi//den)+delta

def high70(tables,n=2000,blocks=24,show=0):
    assert DENS%n==0 and n%80==0
    scale=DENS//n
    v=n//40;step=n//80
    w,C=ordinary(DENS*36//100)
    W=[np.array([U(span(p)[1],T//10**6)for p in row],dtype=np.int64)for row in w[:9]]
    C1=[np.array([U(span(p)[1],T//10**6)for p in row],dtype=np.int64)for row in C[:9]]
    # For each u-cell use all fine cells it meets.
    W1=[p[:len(p)-len(p)%scale].reshape((-1,scale)).max(axis=1)for p in W]
    out=[]
    for z,t,a,ff in PARAM:
        sums=[]
        for kind in [1,2]:
            for e in range(1,9):
                if e<kind:continue
                end=WEIGHTS[e-1][0][-1]*step
                start=(((2*(10000-z)-1)*n)//20000+(e-1)*v if kind==1 else (2*t*n)//10000+(e-2)*v)
                if start>=end:continue
                tot=0
                lim=((10000-z-1) if kind==1 else t)
                ub=(end-lim*n//DENS+1) if e>1 else 1
                us=np.arange((e-1)*v,ub,dtype=np.int64)[None,:]
                if kind==2:us=us[:,us[0]>=(t*n//DENS)+(e-2)*v-1]
                if not us.size:continue
                for l in range(start,end,blocks):
                    i=np.arange(l,min(end,l+blocks),dtype=np.int64)[:,None]
                    s=(i+1)*scale
                    x0=(i-us-int(e>1))*scale
                    x1=(i+1-us)*scale
                    if kind==1:
                        allowed=2*x1>2*(10000-z)-1
                    else:
                        allowed=(x1>t)&((us+1)*scale>=x0+(e-2)*V)
                    if not np.any(allowed):continue
                    # Only evaluate columns containing a live entry.
                    valid=np.any(allowed,axis=0)
                    u=us[:,valid]
                    allowed=allowed[:,valid]
                    x0=np.where(allowed,x0[:,valid],lim)
                    x1=x1[:,valid]
                    assert x0.min()>=2000
                    neg,pos=spans(e,n,i,u)
                    pos=np.maximum(pos,0);neg=np.maximum(neg,0)
                    if kind==1:
                        # HB is useful when the long factor otherwise fails.
                        # For lower levels than ff the available free range
                        # starts at 1-chi-0.00005.
                        plain=np.minimum(z,9999-x1)
                        lv=np.minimum(ff,z+((2*t-x1)*500)//a)
                        lv=np.minimum(lv,z+((20000-2*z-1+t-2*s)*1000)//(2000+a))
                        lv=np.where(x1<=5000,lv,0)
                        level=np.maximum(plain,lv)
                        if e==1:den=np.full_like(i,10**6)
                        else:den=W1[e-1][u]
                        dens=(den*10000+x0-1)//x0
                    else:
                        level=z+((t-x1)*1000)//a
                        if e==2:
                            div=x0*u*scale
                            dens=(10**14+div-1)//div
                        else:
                            top=np.maximum(0,(u+1)*scale-x0)
                            h=C1[e-2][top]
                            div=x0*x0
                            dens=(h*10**8+div-1)//div
                    price=potential(level,level-s,z-i*scale,tables,(-1)**e,pos,neg)
                    assert dens.max()<=400*10**6 and price.max()<=10**9
                    item=np.where(allowed,(price*dens+10**5-1)//10**5,0)
                    assert item.size<10**6
                    tot+=int(item.sum())
                q0=Q(tot,10**7*(n if e==1 else n*n))
                sums.append(q0)
                if show:print('special',z,kind,e,float(q0),flush=True)
        out.append(sum(sums))
    print('large factors',*[float(s)for s in out],flush=True)
    return out

def boxes70(e,n,z,t):
    end=WEIGHTS[e-1][0][-1]*n//80
    v=n//40
    a=n*(19999-2*z)//20000
    b=n*t//10000
    L=end-a
    def dfs(prev,total,sub,choice,prod,rem,rep):
        if total+rem*prev+e<=n//2:return
        if rem==0:
            for j,k in sub:
                if j+k<=b and total+e-j-k<=a:return
            yield choice+(prod,)
            return
        hi=min(prev,end-total-(rem-1)*v-1)
        lo=max(v,(n//2-total-e)//rem+1)
        for j in range(lo,hi+1):
            if L<=j and j+1<=b:continue
            if any(x+j>=L and x+k+j+1<=b for x,k in sub):continue
            nxt=sub+[(x+j,k+1)for x,k in sub if x+k+j+1<=b]
            repeat=rep+1 if j==prev else 1
            yield from dfs(j if rem!=e else min(b,j),total+j,nxt,choice+(j,),prod*j*repeat,rem-1,repeat if rem!=e or j<=b else 0)
    yield from dfs(a,0,[(0,0)],(),1,e,0)
def pack34(e,n,z,t,a,tables):
    assert e in (3,4) and n%80==0
    h=n//80
    end=WEIGHTS[e-1][0][-1]*h
    it=boxes70(e,n,z,t)
    count=total=0
    while True:
        chunk=list(itertools.islice(it,50000))
        if not chunk:break
        count+=len(chunk)
        x=np.array(chunk,dtype=np.int64)
        j=x[:,:-1];div=x[:,-1]
        l=j.sum(axis=1);r=np.minimum(end,l+e)
        pos=np.zeros_like(l)
        for d in range(e+1):
            b,H=angular_data(e,n,np.minimum(l+d,r)[:,None])
            q=(b[:,0]+np.maximum(H(j),H(j+1)).sum(axis=1))
            pos=np.maximum(pos,-((-q)//(n*36*h)))
        level=np.zeros_like(l)
        for m in range(1<<e):
            p=np.array([(m>>i)&1 for i in range(e)],dtype=np.int64)
            parts=(j+1)@p
            comp=l+e-parts
            lev=np.minimum((19999*n-20000*comp)//(2*n),z+((t*n-10000*parts)*1000)//(n*a))
            level=np.maximum(level,np.minimum(z,lev))
        lo=level-((r*10000+n-1)//n)
        nom=z-(l*10000//n)
        fee=potential(level,lo,nom,tables,(-1)**e,pos,np.zeros_like(l))
        assert fee.max()<10**9 and div.max()<=10**15
        total+=int(((fee*10**9+div-1)//div).sum())
    print('residual',e,n,z,count,total/10**15,flush=True)
    return Q(total,10**15)

Ufee=(0,0,4,5,6,7,7,10,5,4,8,13,15,17,20)
def estimate(e,n,z,t,show=0):
    end=WEIGHTS[e-1][0][-1]*n//80
    v=n//40
    a=n*(19999-2*z)//20000 # r
    b=n*t//10000
    d=n*(19999-2*z+2*t)//20000-end
    L=end-a
    qty=0;places=0;sums=Q(0)
    for left in [0,1,2]:
        count=e-left
        if count<3 or count*d+left*v>=end:continue
        def dfs(prev,total,sub,prod,rem,rep):
            nonlocal qty,places,sums
            qty+=1
            if total+rem*prev+count<=n//2:return
            if rem==0:
                if total+count<=n//2:return
                for j,k in sub:
                    if j+k<=b and total+count-j-k<=a:return
                q=end-total-left*v
                assert q>0
                f=Q(q**left,v**left*fac(left)**2)
                sums+=Ufee[e]*(end-max(n//2,total+left*v))*f/n/prod
                places+=1
                return
            hi=min(prev,end-total-(rem-1)*d-left*v-1)
            lo=max(d,(n//2-total-count)//rem+1)
            for j in range(lo,hi+1):
                if L<=j and j+1<=b:continue
                if any(x+j>=L and x+k+j+1<=b for x,k in sub):continue
                nxt=sub+[(x+j,k+1)for x,k in sub if x+k+j+1<=b]
                repeat=rep+1 if j==prev else 1
                dfs(j if rem!=count else min(b,j),total+j,nxt,prod*j*repeat,rem-1,repeat if rem!=count or j<=b else 0)
        dfs(a,0,[(0,0)],1,count,0)
    val=(23 if e%2 else 75)*sums
    if show:print(z,e,n,qty,places,float(val),flush=True)
    return val

def tail70():
    # The full composite weight, in absolute value, is at most 6*2^k.
    for e,(t,c,marks) in enumerate(WEIGHTS,1):
        assert t[0]==2*e and c[-1]==0
        assert max(map(abs,c))*80+sum(abs(z)*max(0,t[-1]-p-2*(e-1))
                                      for p,R,z in marks)<6*80*10**7
    # Ordinary m_k(1), continued past order sixteen.
    _,C=ordinary(DENS)
    M=C[16]
    del C
    total=0
    for k in range(17,40):
        val=err=0
        B=[ZERO]*(DENS+1)
        for j in range(k*V,DENS+1):
            y=divmodel(M[j-V],j)
            val,err,B[j]=cumstep(val,err,y)
        total+=6*2**k*Q(y[0]+y[-1],T)
        M=B
    print('tail',float(total),flush=True)
    assert total<Q('.00013')
    return total

def shapes():
    for e,(t,c,marks) in enumerate(WEIGHTS,1):
        if e==8:
            assert gcheck(e,Q(31))>=-40300
            assert gcheck(e,Q(27))>=0
        else:
            assert gcheck(e,Q(31))>=0
        if e<5:continue
        # For 1/2<=s<=end and x<=31/80 bound H_s(x) by K(s)(x-v).
        ticks=sorted({40,*[p for p in t if p>=40],
                      *[t[-1]-R for p,R,z in marks if t[-1]-R>=40]})
        for j in ticks:
            pts=[31]+[p for p,R,z in marks if 2<p<31]
            slope=max([0]+[sum(Q(b*max(0,x-p),x-2)*min(1,Q(t[-1]-j,R))
                              for p,R,b in marks)for x in pts])
            assert (80*poly70(t,c,j)+slope*(t[-1]-2*e)
                    <=10**7*Ufee[e]*(t[-1]-j))
    q8=Q(40**7,fac(7)*fac(8))*Q(1,20)**8*Q(80,27)*Q(403,100000)*75
    assert q8<Q('.00000003')
    return q8

def levels():
    for z in [Q('.54'),Q('.616')]:
        t=Q('.2321')+Q('.638')*(Q('.616')-z)
        A=Q('.173')+Q('.38')*(z-Q('.616'))
        h=Q(7,32)
        assert 2*z-1+Q('.00005')<=t<z and 0<A<Q(1,2)
        assert 2*z+3*t+h*(Q(1,2)-A)<2
        assert 2*z+2*t+h*(3+t-4*z)+(1-h)*A<2
        assert 2*z+2*t+h<2
        assert 2*z+3*t+h*(3-2*t-4*z)<2
    assert Q(2,1)/Q('.616')<Q('3.25')
    assert 40*Q('.57')*Q('3.25')<75

def charge70():
    levels()
    q8=shapes()
    f=sievemodel()
    basic=basic70(f)[0]
    assert basic<Q('2.354847')
    tab=sieve_intervals(f)
    assert max(tab[2][j] for j in range(500,6301))<23000000
    fx=high70(tab,n=10000)[0]
    assert fx<Q('.005481')
    z,t,a,_=PARAM[0]
    q3=pack34(3,1600,z,t,a,tab)
    q4=pack34(4,800,z,t,a,tab)
    assert q3<Q('.000519') and q4<Q('.000401')
    rest=sum(estimate(e,480 if e==5 else 320,z,t)for e in range(5,15))
    print('remaining',float(rest),'negative eighth',float(q8),flush=True)
    assert rest<Q('.000147')
    upper=basic+fx+q3+q4+rest+q8
    print('combined',float(upper),flush=True)
    assert upper<Q('2.3614')
    return upper

def verify(program):
    upper=charge70()
    tail=tail70()
    total=slices(program)
    print('Finite, total negative and second moment bounds',float(total),
          float(total+tail),float(upper+Q('3.25')*(total+tail)),flush=True)
    assert total+tail<Q('.21123')
    assert Q('.334')*Q('2.3614')+Q('.21123')+Q('.00002')<1
    assert Q('2.3614')+Q('3.25')*Q('.21123')<Q('3.0479')

def build(target):
    src=Path(__file__).resolve().with_name('center_slices.c')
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
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    with TemporaryDirectory() as tmp:
        target=Path(tmp)/('slice.exe' if os.name=='nt' else 'slice')
        build(target)
        verify(str(target))
