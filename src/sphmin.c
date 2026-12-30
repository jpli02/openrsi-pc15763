/* sphmin.c - local minima of Riesz-s energies of N points on S^2 and
 * Riemannian gradient flow between them.  (Physics Commons PC-15763)
 *
 *   E_1 = sum_{i<j} 1/r_ij          (Coulomb / Thomson,  s = 1)
 *   E_0 = sum_{i<j} log(1/r_ij)     (logarithmic,        s = 0)
 *
 * Modes
 *   sphmin enum N s nstarts seed out.bin
 *       nstarts independent uniform random starts, L-BFGS descent of E_s,
 *       distinct minima (by energy and a second invariant) written to out.bin
 *       with hit counts.
 *   sphmin flow in.bin rtol gswitch out.txt [first last]
 *       for every configuration in in.bin: integrate the Riemannian gradient
 *       flow dx/dt = -grad E_0 on (S^2)^N (round metric) with adaptive
 *       Dormand-Prince 5(4), until max-norm of the gradient < gswitch, then
 *       polish with L-BFGS.  Also runs plain L-BFGS on E_0 from the same
 *       start, for comparison of the two descent maps.
 *
 * Binary record: int32 N, then per minimum: double E, double I2, int64 hits,
 * int64 first_start, double x[3N].
 * Build: gcc -O3 -march=native -fopenmp -o sphmin sphmin.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

/* ---------- RNG: splitmix64 seeded per start, reproducible for any thread count */
static inline uint64_t splitmix(uint64_t *s){
    uint64_t z=(*s+=0x9E3779B97F4A7C15ULL);
    z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL;
    return z^(z>>31);
}
static inline double urand(uint64_t *s){ return ((splitmix(s)>>11)+0.5)*(1.0/9007199254740992.0); }
static void random_sphere(int N,double *x,uint64_t seed,uint64_t idx){
    uint64_t s=seed*0xD1342543DE82EF95ULL+idx*0x2545F4914F6CDD1DULL+12345;
    splitmix(&s);
    for(int i=0;i<N;i++){
        double z=2*urand(&s)-1, ph=2*M_PI*urand(&s), r=sqrt(1-z*z);
        x[3*i]=r*cos(ph); x[3*i+1]=r*sin(ph); x[3*i+2]=z;
    }
}

/* ---------- energy and Riemannian gradient at normalised points
 * y: 3N ambient coords (any positive norms). x=y/|y| is written to xn.
 * g: gradient of f(y)=E(y/|y|) w.r.t. y  (= P_x grad E / |y|).
 * returns E. gmax: max over points of |P_x grad_i E| (norm on the sphere). */
static double egrad(int N,int s,const double *y,double *xn,double *g,double *gmax){
    double *inv=(double*)alloca(sizeof(double)*N);
    for(int i=0;i<N;i++){
        double n=sqrt(y[3*i]*y[3*i]+y[3*i+1]*y[3*i+1]+y[3*i+2]*y[3*i+2]);
        inv[i]=1.0/n; xn[3*i]=y[3*i]*inv[i]; xn[3*i+1]=y[3*i+1]*inv[i]; xn[3*i+2]=y[3*i+2]*inv[i];
        g[3*i]=g[3*i+1]=g[3*i+2]=0;
    }
    double E=0;
    for(int i=0;i<N;i++){
        double xi=xn[3*i],yi=xn[3*i+1],zi=xn[3*i+2],gx=0,gy=0,gz=0;
        for(int j=i+1;j<N;j++){
            double dx=xi-xn[3*j],dy=yi-xn[3*j+1],dz=zi-xn[3*j+2];
            double r2=dx*dx+dy*dy+dz*dz, w;
            if(s==1){ double ir=1.0/sqrt(r2); E+=ir; w=-ir/r2; }      /* dE/dx_i = -d/r^3 */
            else    { E-=0.5*log(r2); w=-1.0/r2; }                    /* dE/dx_i = -d/r^2 */
            gx+=w*dx; gy+=w*dy; gz+=w*dz;
            g[3*j]-=w*dx; g[3*j+1]-=w*dy; g[3*j+2]-=w*dz;
        }
        g[3*i]+=gx; g[3*i+1]+=gy; g[3*i+2]+=gz;
    }
    double gm=0;
    for(int i=0;i<N;i++){
        double d=g[3*i]*xn[3*i]+g[3*i+1]*xn[3*i+1]+g[3*i+2]*xn[3*i+2];
        double a=g[3*i]-d*xn[3*i], b=g[3*i+1]-d*xn[3*i+1], c=g[3*i+2]-d*xn[3*i+2];
        double n=sqrt(a*a+b*b+c*c); if(n>gm) gm=n;
        g[3*i]=a*inv[i]; g[3*i+1]=b*inv[i]; g[3*i+2]=c*inv[i];
    }
    *gmax=gm; return E;
}
/* second invariant: sum of pair distances */
static double inv2(int N,const double *x){
    double S=0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
        double dx=x[3*i]-x[3*j],dy=x[3*i+1]-x[3*j+1],dz=x[3*i+2]-x[3*j+2];
        S+=sqrt(dx*dx+dy*dy+dz*dz);
    }
    return S;
}
static void renorm(int N,double *x){
    for(int i=0;i<N;i++){
        double n=1.0/sqrt(x[3*i]*x[3*i]+x[3*i+1]*x[3*i+1]+x[3*i+2]*x[3*i+2]);
        x[3*i]*=n; x[3*i+1]*=n; x[3*i+2]*=n;
    }
}

/* ---------- L-BFGS on f(y)=E_s(y/|y|).  returns iterations, <0 if not converged */
#define MEM 24
static int lbfgs(int N,int s,double *y,double gtol,int maxit,double *Eout,double *gout){
    int n=3*N;
    double *g=malloc(sizeof(double)*n*4), *gn=g+n, *d=g+2*n, *yn=g+3*n;
    double *xn=malloc(sizeof(double)*n);
    double *S=malloc(sizeof(double)*n*MEM*2), *Y=S+n*MEM;
    double rho[MEM], al[MEM];
    int hist=0, head=0, it, ret=-1;
    double gm, E=egrad(N,s,y,xn,g,&gm);
    for(it=0; it<maxit; it++){
        if(gm<gtol){ ret=it; break; }
        /* two-loop */
        memcpy(d,g,sizeof(double)*n);
        for(int k=0;k<hist;k++){
            int q=(head-1-k+MEM)%MEM; double a=0;
            for(int i=0;i<n;i++) a+=S[q*n+i]*d[i];
            a*=rho[q]; al[q]=a;
            for(int i=0;i<n;i++) d[i]-=a*Y[q*n+i];
        }
        if(hist>0){
            int q=(head-1+MEM)%MEM; double sy=0,yy=0;
            for(int i=0;i<n;i++){ sy+=S[q*n+i]*Y[q*n+i]; yy+=Y[q*n+i]*Y[q*n+i]; }
            double ga=sy/yy; for(int i=0;i<n;i++) d[i]*=ga;
        }
        for(int k=hist-1;k>=0;k--){
            int q=(head-1-k+MEM)%MEM; double b=0;
            for(int i=0;i<n;i++) b+=Y[q*n+i]*d[i];
            b*=rho[q];
            for(int i=0;i<n;i++) d[i]+=(al[q]-b)*S[q*n+i];
        }
        double gd=0,gg=0,dmax=0;
        for(int i=0;i<n;i++){ d[i]=-d[i]; gd+=g[i]*d[i]; gg+=g[i]*g[i]; if(fabs(d[i])>dmax) dmax=fabs(d[i]); }
        if(gd>=0){ for(int i=0;i<n;i++) d[i]=-g[i]; gd=-gg; hist=0; dmax=gm; }
        double a=1.0;
        if(hist==0) a=fmin(1.0,0.05/(dmax+1e-300));
        if(a*dmax>0.2) a=0.2/dmax;             /* trust: no point moves more than 0.2 */
        int ok=0; double En=E,gmn=gm;
        for(int ls=0; ls<40; ls++){
            for(int i=0;i<n;i++) yn[i]=y[i]+a*d[i];
            En=egrad(N,s,yn,xn,gn,&gmn);
            if(En<=E+1e-4*a*gd){ ok=1; break; }
            /* near round-off of E: accept if gradient decreases */
            if(fabs(En-E)<=8e-15*fabs(E) && gmn<gm){ ok=1; break; }
            a*=0.5;
        }
        if(!ok){ if(hist>0){ hist=0; continue; } break; }
        double sy=0;
        for(int i=0;i<n;i++){ S[head*n+i]=a*d[i]; Y[head*n+i]=gn[i]-g[i]; sy+=S[head*n+i]*Y[head*n+i]; }
        if(sy>1e-300){ rho[head]=1.0/sy; head=(head+1)%MEM; if(hist<MEM) hist++; }
        memcpy(y,yn,sizeof(double)*n); memcpy(g,gn,sizeof(double)*n); E=En; gm=gmn;
        if((it&63)==63){ renorm(N,y); hist=0; E=egrad(N,s,y,xn,g,&gm); }
    }
    renorm(N,y); E=egrad(N,s,y,xn,g,&gm);
    if(gm<gtol && ret<0) ret=it;
    *Eout=E; *gout=gm;
    free(g); free(xn); free(S);
    return ret;
}

/* ---------- distinct-minimum table */
typedef struct { double E,I2; int64_t hits,first; double *x; } Min;
static Min *tab=NULL; static int ntab=0, captab=0;
static double TOL_E=1e-8, TOL_I=2e-6;
static int cmpE(const void *a,const void *b){ double d=((const Min*)a)->E-((const Min*)b)->E; return d<0?-1:d>0; }
/* table kept unsorted; lookup through an open hash on floor(E/TOL_E/4) is overkill:
 * we keep a sorted index refreshed lazily. Simple approach: linear scan over a
 * bucket array keyed by rounded energy. */
#define HB (1<<20)
static int *bhead, *bnext; static int capnext=0;
static inline uint64_t hkey(int64_t k){ uint64_t z=(uint64_t)k*0x9E3779B97F4A7C15ULL; return (z>>40)&(HB-1); }
static int find_or_add(int N,double E,double I2,const double *x,int64_t start){
    double q=E/(4*TOL_E); int64_t k=(int64_t)floor(q);
    for(int64_t kk=k-1; kk<=k+1; kk++){
        for(int id=bhead[hkey(kk)]; id>=0; id=bnext[id]){
            if(fabs(tab[id].E-E)<TOL_E && fabs(tab[id].I2-I2)<TOL_I){
                tab[id].hits++; if(start<tab[id].first) tab[id].first=start; return id;
            }
        }
    }
    if(ntab==captab){ captab=captab?2*captab:1024; tab=realloc(tab,sizeof(Min)*captab); bnext=realloc(bnext,sizeof(int)*captab); }
    tab[ntab].E=E; tab[ntab].I2=I2; tab[ntab].hits=1; tab[ntab].first=start;
    tab[ntab].x=malloc(sizeof(double)*3*N); memcpy(tab[ntab].x,x,sizeof(double)*3*N);
    uint64_t h=hkey(k); bnext[ntab]=bhead[h]; bhead[h]=ntab;
    return ntab++;
}

static int mode_enum(int argc,char **argv){
    int N=atoi(argv[2]), s=atoi(argv[3]); int64_t nst=atoll(argv[4]); uint64_t seed=strtoull(argv[5],0,10);
    const char *out=argv[6];
    double gtol=(argc>7)?atof(argv[7]):1e-10;
    int64_t off=(argc>8)?atoll(argv[8]):0;          /* first start index (for incremental runs) */
    bhead=malloc(sizeof(int)*HB); for(int i=0;i<HB;i++) bhead[i]=-1;
    if(argc>9){                                      /* prior table to extend */
        FILE *pf=fopen(argv[9],"rb"); int32_t n0; if(!pf||fread(&n0,4,1,pf)!=1||n0!=N){ fprintf(stderr,"bad prior\n"); return 1; }
        double E,I2; int64_t h,fs; double *x=malloc(sizeof(double)*3*N);
        while(fread(&E,8,1,pf)==1 && fread(&I2,8,1,pf)==1 && fread(&h,8,1,pf)==1 && fread(&fs,8,1,pf)==1 && fread(x,8,3*N,pf)==(size_t)(3*N)){
            int id=find_or_add(N,E,I2,x,fs); tab[id].hits=h; tab[id].first=fs;
        }
        fclose(pf); free(x);
    }
    int64_t nfail=0; double t0=omp_get_wtime();
    #pragma omp parallel
    {
        double *y=malloc(sizeof(double)*3*N);
        #pragma omp for schedule(dynamic,16)
        for(int64_t k=off;k<off+nst;k++){
            random_sphere(N,y,seed,(uint64_t)k);
            double E,gm; int it=lbfgs(N,s,y,gtol,200000,&E,&gm);
            if(it<0){
                #pragma omp atomic
                nfail++;
                continue;
            }
            double I2=inv2(N,y);
            #pragma omp critical
            find_or_add(N,E,I2,y,k);
        }
        free(y);
    }
    qsort(tab,ntab,sizeof(Min),cmpE);
    FILE *f=fopen(out,"wb"); int32_t n32=N; fwrite(&n32,4,1,f);
    for(int i=0;i<ntab;i++){ fwrite(&tab[i].E,8,1,f); fwrite(&tab[i].I2,8,1,f); fwrite(&tab[i].hits,8,1,f); fwrite(&tab[i].first,8,1,f); fwrite(tab[i].x,8,3*N,f); }
    fclose(f);
    int64_t f1=0,f2=0; for(int i=0;i<ntab;i++){ if(tab[i].hits==1) f1++; if(tab[i].hits==2) f2++; }
    printf("N=%d s=%d newstarts=%lld seed=%llu failed=%lld distinct=%d singletons=%lld doubletons=%lld Emin=%.12f wall=%.1fs\n",
           N,s,(long long)nst,(unsigned long long)seed,(long long)nfail,ntab,(long long)f1,(long long)f2,ntab?tab[0].E:0.0,omp_get_wtime()-t0);
    return 0;
}

/* ---------- gradient flow of E_0, Dormand-Prince 5(4), FSAL */
static void field(int N,const double *y,double *xn,double *v,double *gm){
    egrad(N,0,y,xn,v,gm);            /* v = P grad E / |y| ; stage points have |y|~1 */
    for(int i=0;i<3*N;i++) v[i]=-v[i];
}
/* returns number of accepted steps; t_end, final gmax returned. status 0 ok, 1 = step limit */
static int flow(int N,double *x,double rtol,double gswitch,long maxsteps,double *tend,double *gend,long *nrej,int *status){
    int n=3*N;
    static const double a21=1./5, a31=3./40,a32=9./40, a41=44./45,a42=-56./15,a43=32./9,
      a51=19372./6561,a52=-25360./2187,a53=64448./6561,a54=-212./729,
      a61=9017./3168,a62=-355./33,a63=46732./5247,a64=49./176,a65=-5103./18656,
      b1=35./384,b3=500./1113,b4=125./192,b5=-2187./6784,b6=11./84,
      e1=71./57600,e3=-71./16695,e4=71./1920,e5=-17253./339200,e6=22./525,e7=-1./40;
    double *k=malloc(sizeof(double)*n*9); double *k1=k,*k2=k+n,*k3=k+2*n,*k4=k+3*n,*k5=k+4*n,*k6=k+5*n,*k7=k+6*n,*yt=k+7*n,*xn=k+8*n;
    double gm, t=0, h=1e-3; long acc=0,rej=0; *status=0;
    renorm(N,x); field(N,x,xn,k1,&gm);
    while(gm>=gswitch){
        if(acc+rej>=maxsteps){ *status=1; break; }
        double g2;
        for(int i=0;i<n;i++) yt[i]=x[i]+h*a21*k1[i];                               field(N,yt,xn,k2,&g2);
        for(int i=0;i<n;i++) yt[i]=x[i]+h*(a31*k1[i]+a32*k2[i]);                    field(N,yt,xn,k3,&g2);
        for(int i=0;i<n;i++) yt[i]=x[i]+h*(a41*k1[i]+a42*k2[i]+a43*k3[i]);          field(N,yt,xn,k4,&g2);
        for(int i=0;i<n;i++) yt[i]=x[i]+h*(a51*k1[i]+a52*k2[i]+a53*k3[i]+a54*k4[i]); field(N,yt,xn,k5,&g2);
        for(int i=0;i<n;i++) yt[i]=x[i]+h*(a61*k1[i]+a62*k2[i]+a63*k3[i]+a64*k4[i]+a65*k5[i]); field(N,yt,xn,k6,&g2);
        for(int i=0;i<n;i++) yt[i]=x[i]+h*(b1*k1[i]+b3*k3[i]+b4*k4[i]+b5*k5[i]+b6*k6[i]);
        renorm(N,yt);
        field(N,yt,xn,k7,&g2);
        double err=0;
        for(int i=0;i<n;i++){ double e=h*fabs(e1*k1[i]+e3*k3[i]+e4*k4[i]+e5*k5[i]+e6*k6[i]+e7*k7[i]); if(e>err) err=e; }
        double fac=(err>0)?0.9*pow(rtol/err,0.2):5.0; if(fac>5) fac=5; if(fac<0.2) fac=0.2;
        if(err<=rtol){ t+=h; memcpy(x,yt,sizeof(double)*n); memcpy(k1,k7,sizeof(double)*n); gm=g2; acc++; }
        else rej++;
        h*=fac;
    }
    *tend=t; *gend=gm; *nrej=rej; free(k); return (int)acc;
}

static int mode_flow(int argc,char **argv){
    const char *in=argv[2]; double rtol=atof(argv[3]), gsw=atof(argv[4]); const char *out=argv[5];
    FILE *f=fopen(in,"rb"); if(!f){ perror(in); return 1; }
    int32_t N; if(fread(&N,4,1,f)!=1) return 1;
    fseek(f,0,SEEK_END); long sz=ftell(f); long rec=32+24L*N; int M=(int)((sz-4)/rec);
    int first=(argc>6)?atoi(argv[6]):0, last=(argc>7)?atoi(argv[7]):M; if(last>M) last=M;
    int cnt=last-first;
    double *X=malloc(sizeof(double)*3*N*(size_t)cnt), *E1=malloc(sizeof(double)*cnt); int64_t *hits=malloc(8*(size_t)cnt);
    for(int m=0;m<cnt;m++){
        fseek(f,4+rec*(long)(first+m),SEEK_SET); double I2; int64_t fs;
        if(fread(&E1[m],8,1,f)!=1||fread(&I2,8,1,f)!=1||fread(&hits[m],8,1,f)!=1||fread(&fs,8,1,f)!=1||fread(X+(size_t)m*3*N,8,3*N,f)!=(size_t)(3*N)) return 1;
    }
    fclose(f);
    double *res=malloc(sizeof(double)*12*(size_t)cnt);
    #pragma omp parallel
    {
        double *x=malloc(sizeof(double)*3*N);
        #pragma omp for schedule(dynamic,4)
        for(int m=0;m<cnt;m++){
            double *r=res+12*(size_t)m;
            memcpy(x,X+(size_t)m*3*N,sizeof(double)*3*N);
            double te,ge,E,gm; long nrej; int st;
            int acc=flow(N,x,rtol,gsw,20000000L,&te,&ge,&nrej,&st);
            int it=lbfgs(N,0,x,1e-11,200000,&E,&gm);
            r[0]=E; r[1]=inv2(N,x); r[2]=te; r[3]=acc; r[4]=nrej; r[5]=st; r[6]=it; r[7]=gm;
            memcpy(x,X+(size_t)m*3*N,sizeof(double)*3*N);
            it=lbfgs(N,0,x,1e-11,200000,&E,&gm);
            r[8]=E; r[9]=inv2(N,x); r[10]=it; r[11]=gm;
        }
        free(x);
    }
    FILE *o=fopen(out,"w");
    fprintf(o,"# N=%d rtol=%g gswitch=%g ; idx E1 hits | flow: E0 I2 t_end acc rej status polish_it gmax | lbfgs: E0 I2 it gmax\n",N,rtol,gsw);
    for(int m=0;m<cnt;m++){
        double *r=res+12*(size_t)m;
        fprintf(o,"%d %.13f %lld %.13f %.11f %.6g %.0f %.0f %.0f %.0f %.3g %.13f %.11f %.0f %.3g\n",first+m,E1[m],(long long)hits[m],
                r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8],r[9],r[10],r[11]);
    }
    fclose(o);
    return 0;
}

/* ---------- hopping search: perturb a known minimum (relocate 1..4 points), descend E_1.
 * Parents are drawn uniformly over the known table, in batches, so the result does not depend on
 * thread timing.  Minima found only by hopping are stored with hits=0, first=-1. */
static int mode_hop(int argc,char **argv){
    int N=atoi(argv[2]); const char *in=argv[3]; int64_t batch=atoll(argv[4]); int rounds=atoi(argv[5]);
    double stopfrac=atof(argv[6]); uint64_t seed=strtoull(argv[7],0,10); const char *out=argv[8];
    int nlo=(argc>11)?atoi(argv[9]):1, nhi=(argc>11)?atoi(argv[10]):4, mode_new=(argc>11)?atoi(argv[11]):0;
    bhead=malloc(sizeof(int)*HB); for(int i=0;i<HB;i++) bhead[i]=-1;
    FILE *pf=fopen(in,"rb"); int32_t n0; if(!pf||fread(&n0,4,1,pf)!=1||n0!=N){ fprintf(stderr,"bad prior\n"); return 1; }
    { double E,I2; int64_t h,fs; double *x=malloc(sizeof(double)*3*N);
      while(fread(&E,8,1,pf)==1 && fread(&I2,8,1,pf)==1 && fread(&h,8,1,pf)==1 && fread(&fs,8,1,pf)==1 && fread(x,8,3*N,pf)==(size_t)(3*N)){
          int id=find_or_add(N,E,I2,x,fs); tab[id].hits=h; tab[id].first=fs; }
      fclose(pf); free(x); }
    double *Y=malloc(sizeof(double)*3*N*batch), *Er=malloc(8*batch), *Ir=malloc(8*batch); char *ok=malloc(batch);
    for(int r=0;r<rounds;r++){
        int before=ntab; double t0=omp_get_wtime();
        #pragma omp parallel for schedule(dynamic,16)
        for(int64_t k=0;k<batch;k++){
            uint64_t st=seed*0xD1342543DE82EF95ULL+((uint64_t)r*batch+k)*0x2545F4914F6CDD1DULL+777; splitmix(&st);
            int par=(int)(urand(&st)*before);
            if(mode_new && urand(&st)<0.5) par=before-1-(int)(urand(&st)*(before>8?before/8:1));  /* favour recent finds */
            double *y=Y+3*N*k; memcpy(y,tab[par].x,sizeof(double)*3*N);
            int nm=nlo+(int)(urand(&st)*(nhi-nlo+1));
            for(int m=0;m<nm;m++){ int i=(int)(urand(&st)*N); double z=2*urand(&st)-1, ph=2*M_PI*urand(&st), q=sqrt(1-z*z);
                y[3*i]=q*cos(ph); y[3*i+1]=q*sin(ph); y[3*i+2]=z; }
            double E,gm; int it=lbfgs(N,1,y,1e-10,200000,&E,&gm);
            ok[k]=(it>=0); if(ok[k]){ Er[k]=E; Ir[k]=inv2(N,y); }
        }
        for(int64_t k=0;k<batch;k++) if(ok[k]){
            int n1=ntab; int id=find_or_add(N,Er[k],Ir[k],Y+3*N*k,-1);
            if(ntab>n1) tab[id].hits=0; else tab[id].hits--;   /* hop rediscoveries do not count as random-start hits */
        }
        printf("N=%d round=%d hops=%lld total=%d new=%d wall=%.1fs\n",N,r,(long long)batch,ntab,ntab-before,omp_get_wtime()-t0); fflush(stdout);
        if(ntab-before <= stopfrac*ntab) break;
    }
    qsort(tab,ntab,sizeof(Min),cmpE);
    FILE *f=fopen(out,"wb"); int32_t n32=N; fwrite(&n32,4,1,f);
    for(int i=0;i<ntab;i++){ fwrite(&tab[i].E,8,1,f); fwrite(&tab[i].I2,8,1,f); fwrite(&tab[i].hits,8,1,f); fwrite(&tab[i].first,8,1,f); fwrite(tab[i].x,8,3*N,f); }
    fclose(f); return 0;
}

int main(int argc,char **argv){
    if(argc>=7 && !strcmp(argv[1],"enum")) return mode_enum(argc,argv);
    if(argc>=9 && !strcmp(argv[1],"hop")) return mode_hop(argc,argv);
    if(argc>=6 && !strcmp(argv[1],"flow")) return mode_flow(argc,argv);
    fprintf(stderr,"       sphmin hop N in.bin batch maxrounds stopfrac seed out.bin\n");
    fprintf(stderr,"usage: sphmin enum N s nstarts seed out.bin [gtol [offset [prior.bin]]]\n       sphmin flow in.bin rtol gswitch out.txt [first last]\n");
    return 2;
}
