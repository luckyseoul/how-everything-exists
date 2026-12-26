// Local scalar evolution in conformal variables. One or four real components.
// The two halo cells in each direction give a periodic fourth-order Laplacian.
// Evaluate the force from the same running quartic used in the energy check.
#include <math.h>
#include <stdlib.h>
#include <string.h>

static void halo(double *a,int n){
    int m=n+4;
    for(int i=2;i<n+2;i++){
        double *row=a+(i*m+2)*m;
        for(int j=2;j<n+2;j++,row+=m){
            row[0]=row[n]; row[1]=row[n+1]; row[n+2]=row[2]; row[n+3]=row[3];
        }
        double *b=a+i*m*m;
        memcpy(b,b+n*m,2*m*sizeof(double));
        memcpy(b+(n+2)*m,b+2*m,2*m*sizeof(double));
    }
    memcpy(a,a+n*m*m,2*m*m*sizeof(double));
    memcpy(a+(n+2)*m*m,a+2*m*m,2*m*m*sizeof(double));
}
static inline double lap(const double *x,int m){
    return 16*(x[1]+x[-1]+x[m]+x[-m]+x[m*m]+x[-m*m])-90*x[0]-
        (x[2]+x[-2]+x[2*m]+x[-2*m]+x[2*m*m]+x[-2*m*m]);
}
// row = [conformal mass squared, (aH)^2, ln(H_end/(a q M_P)), dmass/deta,
//        d(aH)^2/deta, -aH]. Field in units of H_end. dt is constant.
int evolve(int n,int nc,int steps,double dx,double dt,const double *bg,
           double l0,double b,double *f,double *v,double *out){
    int m=n+4, vol=m*m*m;
    double weight=1./(12*dx*dx), avg=1./((double)n*n*n);
    for(int t=0;t<=steps;t++){
        for(int c=0;c<nc;c++) halo(f+c*vol,n);
        const double *w=bg+6*t;
        double ke=0,gr=0,pe=0,var=0,hi=0,work=0;
        for(int i=2;i<n+2;i++) for(int j=2;j<n+2;j++){
            for(int k=2;k<n+2;k++){
                int id=(i*m+j)*m+k;
                double s=0;
                for(int c=0;c<nc;c++){ double a=f[id+c*vol]; s+=a*a; }
                if(!(s<1.e6)) return t+1; // numerical stop. No extrapolation through runaway.
                double mu=s+w[1], L=b==0?0:w[2]+.5*log(mu);
                double lam=l0+b*L*L, coeff=w[0]+s*(lam+.5*b*L*s/mu);
                var+=s; hi=fmax(hi,s); pe+=.25*lam*s*s;
                work+=.5*w[3]*s+.5*b*L*(w[5]+.5*w[4]/mu)*s*s;
                for(int c=0;c<nc;c++){
                    int d=id+c*vol;
                    double a=f[d], ll=lap(f+d,m)*weight, acc=ll-coeff*a;
                    double vel=v[d]+(t==0 ? 0:.5*dt*acc);
                    gr-=.5*a*ll; ke+=.5*vel*vel;
                    v[d]=vel+(t==steps ? 0:.5*dt*acc);
                }
            }
        }
        double *y=out+6*t;
        y[0]=ke*avg; y[1]=gr*avg; y[2]=pe*avg; y[3]=var*avg;
        y[4]=sqrt(hi); y[5]=work*avg;
        if(t<steps) for(int u=0;u<nc*vol;u++) f[u]+=dt*v[u];
    }
    return 0;
}
