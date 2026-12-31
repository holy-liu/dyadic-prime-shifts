/* Ordered slices of the log-factor simplex. The input tables are generated
   by check_marked_center.py. Integer comparisons certify the square roots. */
#ifdef _WIN32
extern int printf(const char *, ...), scanf(const char *, ...), fflush(void *);
extern void exit(int);
#else
#include <stdio.h>
#include <stdlib.h>
#endif
typedef long long I;
typedef __int128 Z;
enum { K=16, NMAX=1600, RMAX=920, G=100000000, EH=1400 };
static const Z BASE=(Z)1000000000000000LL*10000000;
static void demand(int p){if(!p)exit(3);}
static I root(Z a){
    demand(a>=0);
    I b=(I)__builtin_sqrt((double)a);
    while((Z)b*b<a)++b;
    while(b>0 && (Z)(b-1)*(b-1)>=a)--b;
    demand((Z)b*b>=a);
    return b;
}
typedef struct {int m,d,c,h;} row;
typedef struct {I m,h,t[K];} form;
static int n,k,r,cut[K+1],x[K];
static row f[K+1][RMAX+1][RMAX+1];
static I grev[NMAX+1],ln[NMAX+1],pwr[EH+1],v,total,count;
static I ceilq(Z a,I b){
    demand(a>=0 && b>0 && a<((Z)1<<62)*b);
    return (I)((a+b-1)/b);
}
static void cost(const form *p){
    I bs=0,ls=0,lg=0;
    Z bb=0,ll=0;
    ++count;
    Z w=BASE;
    int mult=0;
    for(int i=0;i<k;i++){
        I t=p->t[i],l=ln[x[i]];
        bs+=t;bb+=(Z)t*t;
        ls+=l;ll+=(Z)l*l;
        if(i>=k-r)lg+=l-1;
        if(!i||x[i]!=x[i-1])mult=0;
        ++mult;
        I den=(I)mult*G;
        w=(w*grev[x[i]]+den-1)/den;
    }
    Z A=(k*bb-(Z)bs*bs);
    Z B=(k*ll-(Z)(ls-k)*(ls-k));
    demand(A>=0 && B>=0 && ls>=k);
    demand(A<=((Z)1<<124)/(v+1));
    Z var=(A*v+G-1)/G;
    I vl=ceilq(B*v,(I)G*G);
    I idx=ceilq((Z)r*ls-k*lg,(I)k*(G/200));
    demand(idx>=0 && idx<=EH && vl>=0 && vl<=10*G);
    I m=p->m;
    I a=(m+root((Z)m*m+var)+1)/2;
    demand(a>=0 && a<1000000000000000LL);
    demand(var<=((Z)1<<125)/(vl+1));
    I b=root((var*vl+G-1)/G);
    I price=a+ceilq((Z)pwr[idx]*(2*(Z)G*(b+p->h)+(Z)vl*a),2*(I)G*G);
    demand(price>=0 && (Z)n*price<10000000000000000LL);
    I add=ceilq((Z)n*price*w,1000000000000000LL);
    demand(add>=0 && add<1000000000000000000LL && total<1000000000000000000LL);
    total+=add;
}
static int stack[K];
/* The first d slots of stack list indices of one subset, including the
   most recently appended coordinate. Each is processed exactly once. */
static void extend(form *p,int d,int s,int max){
    if(s>RMAX || d>=k || s>n*9/16) return;
    if(s<=cut[d]){
        row *a=f[d][s];
        I u=0;
        for(int i=0;i<d;i++){
            int j=stack[i];row z=a[x[j]];
            p->m+=z.m;p->h+=z.h;
            u+=z.d;p->t[j]+=z.c;
        }
        for(int i=0;i<d;i++)p->t[stack[i]]+=u;
    }
    if(d+1>=k)return;
    for(int j=0;j<max && s+x[j]<=n*9/16;j++){
        stack[d]=j;
        extend(p,d+1,s+x[j],j);
    }
}
static void walk(int i,int left,int lo,const form *p){
    int a=k-i;
    int bot=(a==1?left:lo);
    for(int j=bot;j*a<=left;j++){
        x[i]=j;form z=*p;
        stack[0]=i;
        extend(&z,1,j,i);
        if(a==1)cost(&z);
        else walk(i+1,left-j,j,&z);
    }
}
static row readrow(void){
    row y;
    demand(scanf("%d%d%d%d",&y.m,&y.d,&y.c,&y.h)==4);
    demand(y.m>=-8*G && y.m<=8*G && y.d>=-2*G && y.d<=2*G &&
           y.c>=-2*G && y.c<=2*G && y.h>=0 && y.h<=4*G);
    return y;
}
static int inter(int a,int b,int j,int h){
    I s=(I)(h-j)*a+(I)j*b;
    return (int)(s<0?s/h:(s+h-1)/h);
}
int main(void){
    for(int i=0;i<=EH;i++){
        demand(scanf("%lld",&pwr[i])==1 && pwr[i]>=G && pwr[i]<1200LL*G);
    }
    while(scanf("%d%d%d%lld",&n,&k,&r,&v)==4){
        demand(n%40==0 && n>=40 && n<=NMAX && k>=2 && k<=K && r>=1 && r<k);
        demand(v>=0 && v<=G/(4*(k-1))+1);
        for(int i=n/40;i<=n;i++){
            demand(scanf("%lld%lld",&grev[i],&ln[i])==2);
            demand(grev[i]>0 && grev[i]<=G && ln[i]>1 && ln[i]<G);
        }
        for(int d=1;d<k;d++){
            demand(scanf("%d",&cut[d])==1 && cut[d]<=n*9/16);
            for(int s=d*(n/40);s<=cut[d];s++){
                int j=n/40;
                int hi=s-(d-1)*(n/40);
                while(j<=hi){
                    int t;
                    demand(scanf("%d",&t)==1 && t>=j && t<=hi);
                    row y=readrow();
                    if(t==j)f[d][s][j]=y;
                    else{
                        row z=readrow();
                        for(int u=j;u<=t;u++){
                            row a={inter(y.m,z.m,u-j,t-j),inter(y.d,z.d,u-j,t-j),
                                   inter(y.c,z.c,u-j,t-j),inter(y.h,z.h,u-j,t-j)};
                            f[d][s][u]=a;
                        }
                    }
                    j=t+1;
                }
            }
        }
        total=count=0;
        form init={-G,0,{0}};
        walk(0,n-r,n/40,&init);
        printf("%d %d %d %lld %lld\n",n,k,r,count,total);
        fflush(0);
    }
    return 0;
}
