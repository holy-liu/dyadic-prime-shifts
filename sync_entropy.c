/* Upper bounds for periodic sequences of two dyadic first moments.
   Only the choice of tangent planes uses floating-point arithmetic. */
#ifdef _WIN32
extern int printf(const char *, ...);
extern int scanf(const char *, ...);
extern void exit(int);
extern double sqrt(double);
#else
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#endif
typedef __int128 Z;
typedef long long I;
enum { M=34, N=240, P=(M-1)*(M-1), K=1000000, T=1000000000, L=100000, Q=100000000 };
static int charge,angular;
static int X[M],sn[2*N],cs[2*N],h[1000];
static I sl[1000],su[1000];
static int table[2][M][M][N/2+1];
static int c[M][M][N/2+1],g[M][M][2*N];
static int U[M][M][N],V[M][M][N],W[M][M][N];
static void demand(int ok) { if(!ok)exit(4); }
static int bigger(int x,int y) { return (x>y?x:y); }
static double lo(double a,double b){return a<b?a:b;}
static double hi(double a,double b){return a>b?a:b;}
static double ab(double x){return x<0?-x:x;}
static I up(Z v,Z d) {
    demand(d>0);
    Z k=(v>0?(v+d-1)/d:v/d);
    demand(k<((Z)1<<60) && k>-((Z)1<<60));
    return (I)k;
}
/* Given a cell, choose a common trilinear upper bound. */
static void cube(int i,int j,int k) {
    double a=.5*(X[i]+X[i+1])/P,b=.5*(X[j]+X[j+1])/P;
    double sy=.5*(sn[k]+sn[k+1])/T,cy=.5*(cs[k]+cs[k+1])/T;
    double pi=3.141592653589793;
    double f=a*cy/(1+b),d=lo(1.4,a*sy/(1-b+2.2*pi/N));
    double v=4*a*(f*cy+d*sy)-2*f*f*(1+b)-2*d*d*(1-b);
    double r=lo(.99999,1.-v);
    double D=((X[i+1]-X[i])*2*(f*cy+d*sy)+(X[j+1]-X[j])*ab(d*d-f*f))/P
                +2*a*ab(d*cy-f*sy)*pi/N;
    double q=lo(.99999,.5*(r+sqrt(r*r+.8*D*D)));
    I A=(I)(f*L+.5),B=(I)(d*L+.5);
    int m=(int)(1000*lo(.998,hi(.001,sqrt(1-q)))+.5);
    demand(A>=0 && B>=0 && A<=2*L && B<=2*L && m>0 && m<=998);
    for(int u=i;u<=i+1;u++)for(int l=j;l<=j+1;l++)for(int t=k;t<=k+1;t++){
        Z w=(Z)4*X[u]*L*(A*cs[t]+B*sn[t])
             -(Z)2*T*(A*A*(P+X[l])+B*B*(P-X[l]));
        I btm=-up(w*(-Q),(Z)P*L*L*T);
        demand(btm>=-34LL*Q && btm<=18LL*Q);
        I diff=m*m*100LL-btm;
        I v1=up((Z)charge*K*((Z)h[m]*Q+(Z)diff*(diff>=0?su[m]:sl[m])),(Z)1000*Q*T);
        demand(v1>-100*K && v1<100*K);
        c[u][l][t]=bigger(c[u][l][t],(int)v1);
    }
}
static void read_data(void) {
    for(int k=0;k<2*N;k++){
        demand(scanf("%d%d",&sn[k],&cs[k])==2);
        demand(-T<=sn[k]&&sn[k]<=T && -T<=cs[k]&&cs[k]<=T);
    }
    for(int m=1;m<=998;m++){
        demand(scanf("%d%lld%lld",&h[m],&sl[m],&su[m])==3);
        demand(0<=h[m]&&h[m]<=T && 0<sl[m] && sl[m]<=su[m] && su[m]<3LL*T);
    }
}
static void prepare(void) {
    for(int i=0;i<M;i++)X[i]=i*(2*(M-1)-i);
    for(int i=0;i<M;i++)for(int j=0;j<M;j++){
        for(int t=0;t<=N/2;t++)c[i][j][t]=-100*K;
        for(int t=0;t<2*N;t++){
            Z w=angular ? (100LL*(sn[t]+1)-8LL*cs[t])*(Z)X[i]*X[j]
                        : -100LL*cs[t]*(Z)X[i]*X[j];
            g[i][j][t]=(int)up(w*K,(Z)100*P*P*T);
        }
    }
    for(int i=0;i<M-1;i++)for(int j=0;j<M-1;j++)for(int t=0;t<N/2;t++)cube(i,j,t);
    for(int i=0;i<M;i++)for(int j=0;j<M;j++)for(int t=0;t<=N/2;t++){
        demand(c[i][j][t]>-100*K);
        c[i][j][t]=bigger(-6*K,c[i][j][t]);
        demand(c[i][j][t]<=3*K);
    }
}
static void apply(int pass,int u[M][M][N],int w[M][M][N]){
    /* Each shift is considered unless the row maximum already loses at every site. */
    for(int j=0;j<M;j++){
        int r[M][2*N],top[M];
        for(int l=0;l<M;l++){
            top[l]=-500*K;
            for(int k=0;k<N;k++){
                int a=u[j][l][k];
                demand(-500*K<a&&a<500*K);
                r[l][k]=r[l][k+N]=a;
                top[l]=bigger(a,top[l]);
            }
        }
        for(int i=0;i<M;i++){
            int *v=w[i][j];
            int bound=-600*K;
            for(int k=0;k<N;k++)v[k]=bound;
            for(int l=0;l<M;l++){
                int *s=r[l];
                for(int t=0;t<N;t++){
                    int h0=table[pass][i][l][t<=N/2?t:N-t];
                    if(top[l]+h0<=bound)continue;
                    for(int k=0;k<N;k++)v[k]=bigger(v[k],s[k+t]+h0);
                }
                int f=v[0];
                for(int k=1;k<N;k++)if(v[k]<f)f=v[k];
                bound=f;
            }
        }
    }
}
static int step(void) {
    /* The inner maximization charges the second radius. */
    apply(0,U,V);apply(1,V,W);
    int k0=g[0][0][0]+W[0][0][0]-U[0][0][0];
    int worst=-1000000000;
    for(int i=0;i<M;i++)for(int j=0;j<M;j++){
        int S[N],F[N];
        for(int k=0;k<N;k++){
            S[k]=g[i][j][2*k]+W[i][j][2*k%N];
        }
        for(int k=0;k<N;k++){
            int t=g[i][j][2*k+1]+W[i][j][(2*k+1)%N];
            F[k]=bigger(0,t-(int)(-up(-((Z)S[k]+S[(k+1)%N]),2)));
        }
        for(int k=0;k<N;k++){
            int a=S[k]+bigger(F[k],F[(k+N-1)%N])-U[i][j][k];
            demand(a<400*K && a>-400*K);
            worst=bigger(a,worst);
            U[i][j][k]+=(int)((a-(I)k0)*7/10);
            demand(-60*K<U[i][j][k]&&U[i][j][k]<60*K);
        }
    }
    return worst;
}
int main(void){
    int tests;
    demand(scanf("%d",&tests)==1);
    read_data();
    while(tests--){
        int a,b,rounds;
        demand(scanf("%d%d%d%d",&angular,&a,&b,&rounds)==4);
        demand(0<a && a<=390 && 0<b && b<=390 && rounds>=1);
        for(int s=0;s<2;s++){
            charge=s==0?a:b;
            prepare();
            for(int i=0;i<M;i++)for(int j=0;j<M;j++)for(int k=0;k<=N/2;k++)
                table[s][i][j][k]=c[i][j][k];
        }
        for(int i=0;i<M;i++)for(int j=0;j<M;j++)for(int k=0;k<N;k++)U[i][j][k]=0;
        int best=500*K;
        for(int i=1;i<=rounds;i++){
            int y=step();
            if(y<best)best=y;
        }
        printf("%d %d %d %d\n",angular,a,b,best);
    }
    return 0;
}
