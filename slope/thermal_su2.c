// Classical SU(2) and a scalar doublet in temporal gauge, in conformal units.
// Link U[x,i] brings the doublet at x+i to x. Quaternions carry (1,-i sigma).
// GCC vector extension. Loop order is fixed. No external libraries beyond libm.
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef double Q __attribute__((vector_size(32)));
static inline Q conjq(Q a) { return a*(Q){1,-1,-1,-1}; }
static inline Q im(Q a) { a[0]=0; return a; }
static inline double norm(Q a) { Q c=a*a; return (c[0]+c[1])+(c[2]+c[3]); }
static inline Q mul(Q a,Q r) {
    return a[0]*r+a[1]*(Q){-r[1],r[0],-r[3],r[2]}
                 +a[2]*(Q){-r[2],r[3],r[0],-r[1]}
                 +a[3]*(Q){-r[3],-r[2],r[1],r[0]};
}
static inline Q back(Q u,Q p){return im(mul(mul(conjq(u),p),u));}
static inline Q expq(Q a) {
    double t=sqrt(norm(a));
    Q r=a*(t<1e-12?1.:sin(t)/t);
    r[0]=cos(t);
    return r;
}
static Q *allocq(int n){return (Q*)aligned_alloc(32,n*sizeof(Q));}

// Optional damping test. Multiply all link velocities and the angular part
// of the scalar momentum by the same factor. This preserves Gauss's law.
// Credit the removed kinetic energy to the free daughter reservoir.
static double decay(Q *f,Q *v,Q *w,int vol,double ga,double fac){
    double kinetic=0;
    for(int x=0;x<vol;x++){
        double s=norm(f[x]);
        Q c=f[x]*v[x], a=v[x];
        if(s>0) a-=f[x]*((c[0]+c[1]+c[2]+c[3])/s);
        kinetic+=norm(a);
        v[x]+=(fac-1.)*a;
    }
    for(int j=0;j<3*vol;j++){
        kinetic+=norm(w[j])/ga;
        w[j]*=fac;
    }
    return .5*(1.-fac*fac)*kinetic/vol;
}

#ifdef SCREENING
#include "screening.h"
int su2_screened(double y,double states,double *diagnostics,
        int n,int steps,double dx,double dt,double g,double width,double threshold,double l0,double b,
        const double *bg,const double *f0,const double *v0,const double *w0,double *out){
    Gas gas={.a=.5*y*y,.c=states/(2.*acos(-1.)*acos(-1.))};
#else
int su2(int n,int steps,double dx,double dt,double g,double width,double threshold,double l0,double b,
        const double *bg,const double *f0,const double *v0,const double *w0,double *out){
#endif
    int vol=n*n*n;
    Q *f=allocq(vol), *v=allocq(vol), *a=allocq(vol), *u=allocq(3*vol),
      *w=allocq(3*vol), *dw=allocq(3*vol);
    int *p=malloc(3*vol*sizeof(int)), *m=malloc(3*vol*sizeof(int));
    int stop=0;
    if(!f||!v||!a||!u||!w||!dw||!p||!m){stop=-1;goto finish;}
    memcpy(f,f0,vol*sizeof(Q));memcpy(v,v0,vol*sizeof(Q));memcpy(w,w0,3*vol*sizeof(Q));
    double h2=1./(dx*dx), g4=g*g/4., ga=g4/h2;
    for(int i=0;i<vol;i++) for(int j=0,l=n*n;j<3;j++,l/=n){
        int r=(i/l)%n, t=3*i+j;
        u[t]=(Q){1.,0.,0.,0.};
        p[t]=i+(r==n-1?1-n:1)*l;
        m[t]=i-(r==0?1-n:1)*l;
    }
    double daughters=0.;
    for(int t=0;t<=steps;t++){
        const double *z=bg+6*t;
        double ke=0,gr=0,pe=0,el=0,mag=0,s2=0,work=0,maxs=0,err=0;
        memset(dw,0,3*vol*sizeof(Q));
        for(int x=0;x<vol;x++){
            double s=norm(f[x]);
            if(!isfinite(s)){stop=-2;goto finish;}
            double mu=s+z[1], ln=z[2]+.5*log(mu), lam=l0+b*ln*ln;
            a[x]=-f[x]*(z[0]+s*(lam+.5*b*ln*s/mu));
            pe+=.25*lam*s*s; s2+=s; maxs=fmax(maxs,s);
            work+=.5*(z[3]*s+b*ln*(z[5]+.5*z[4]/mu)*s*s);
        }
        for(int x=0;x<vol;x++) for(int i=0;i<3;i++){
            int I=3*x+i, y=p[I], K=3*y+i;
            // First- and second-neighbor gauge-covariant scalar stencil.
            Q path=u[I];
            for(int l=0;l<2;l++){
                int end=l?p[K]:y;
                double c=l?-1./12.:4./3.;
                if(l) path=mul(path,u[K]);
                Q d=mul(path,f[end])-f[x];
                Q tau=-g4*c*im(mul(d,conjq(f[x])));
                gr+=.5*h2*c*norm(d);
                a[x]+=h2*c*d; a[end]-=h2*c*mul(conjq(path),d);
                dw[I]+=tau;
                if(l) dw[K]+=back(u[I],tau);
            }
            // Each plaquette once. Vary its two paths with opposite signs.
            for(int j=i+1;j<3;j++){
                int J=3*x+j, B=3*y+j, C=3*p[J]+i;
                Q P=mul(mul(u[I],u[B]),conjq(mul(u[J],u[C])));
                Q tau=-h2*im(P);
                // Squared chord avoids cancellation for nearly free fields.
                mag+=.5*h2*h2/g4*norm(P-(Q){1.,0.,0.,0.});
                dw[I]+=tau;dw[B]+=back(u[I],tau);
                dw[J]-=tau;dw[C]-=back(u[J],tau);
            }
        }
#ifdef SCREENING
        // The two half kicks use the gas momenta before and after damping.
        double S=s2/vol, old_mass, mass;
        daughters=sphere(gas.P,gas.a*S,gas.a,gas.c,&old_mass);
        mass=old_mass;
        for(int i=0;i<vol;i++)a[i]-=old_mass*f[i];
#endif
        // The stored momenta are half a step behind except at t=0.
        if(t>0){
            for(int i=0;i<vol;i++)v[i]+=(.5*dt)*a[i];
            for(int i=0;i<3*vol;i++)w[i]+=(.5*dt)*dw[i];
        }
        double factor=exp(-.5*dt*width*sqrt(s2/vol));
#ifdef SCREENING
        if(width && t>0) daughters=deposit(&gas,S,decay(f,v,w,vol,ga,factor),&mass);
        diagnostics[4*t]=gas.P;
        diagnostics[4*t+1]=mass;
        diagnostics[4*t+2]=gas.injected;
        diagnostics[4*t+3]=gas.residual;
#else
        if(width && t>0) daughters+=decay(f,v,w,vol,ga,factor);
#endif
        for(int x=0;x<vol;x++){
            ke+=.5*norm(v[x]);
            Q G=ga*im(mul(v[x],conjq(f[x])));
            for(int i=0;i<3;i++){
                int I=3*x+i, B=3*m[I]+i;
                el+=.5/ga*norm(w[I]);
                G+=w[I]-back(u[B],w[B]);
            }
            err=fmax(err,norm(G));
        }
        double *o=out+10*t;
        o[0]=ke/vol;o[1]=gr/vol;o[2]=pe/vol;o[3]=s2/vol;o[4]=sqrt(maxs);
        o[5]=work/vol;o[6]=el/vol;o[7]=mag/vol;o[8]=sqrt(err);o[9]=daughters;
        // The first zero of the running quartic is at a scale well below
        // the large-field lift. Stop above the first zero, before blow-up.
        if(z[2]+.5*log(maxs+z[1]) >= -sqrt(-l0/b)+log(threshold)){stop=t+1;goto finish;}
        if(t<steps){
#ifdef SCREENING
            if(width) deposit(&gas,S,decay(f,v,w,vol,ga,factor),&mass);
            for(int i=0;i<vol;i++)a[i]-=(mass-old_mass)*f[i];
#else
            if(width) daughters+=decay(f,v,w,vol,ga,factor);
#endif
            for(int i=0;i<vol;i++){v[i]+=(.5*dt)*a[i];f[i]+=dt*v[i];}
            for(int i=0;i<3*vol;i++){
                w[i]+=(.5*dt)*dw[i];
                Q r=mul(expq(dt*w[i]),u[i]);
                u[i]=r/sqrt(norm(r));
            }
        }
    }
finish:
    free(f);free(v);free(a);free(u);free(w);free(dw);free(p);free(m);
    return stop;
}
