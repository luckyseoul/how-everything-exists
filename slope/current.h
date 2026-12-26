// Two angular moments of the soft weak response. X is induced charge
// divided by mD, Y is induced current times sqrt(3)/mD. Both carry the
// same normalization as the link velocity w. Single run per process.
typedef struct {
    Q *X,*Y;
    double m,work,variation;
} Plasma;
static Plasma plasma;

// Update mD holding the induced charge and current fixed. Track the
// change in collective energy from this prescription separately.
static void resize_current(int vol,double ga,double m){
    if(m==plasma.m)return;
    double scale=plasma.m/m, s=0.;
    for(int i=0;i<vol;i++){
        s+=norm(plasma.X[i]);
        plasma.X[i]*=scale;
    }
    for(int j=0;j<3*vol;j++){
        s+=norm(plasma.Y[j]);
        plasma.Y[j]*=scale;
    }
    double d=.5*(scale*scale-1.)*s/(ga*vol);
    plasma.work+=d;
    plasma.variation+=fabs(d);
    plasma.m=m;
}

static inline void push_current(int vol,const Q *u,const Q *w,const int *p,double inv,double h){
    for(int j=0;j<3*vol;j++){
        Q grad=(im(mul(mul(u[j],plasma.X[p[j]]),conjq(u[j])))-plasma.X[j/3])*inv;
        plasma.Y[j]+=h*(plasma.m*w[j]-grad);
    }
}

// Leapfrog at fixed links. The same current changes both the charge
// and the electric field. This preserves the local Gauss constraint.
static void respond(int vol,const Q *u,Q *w,const int *p,const int *m,double dx,double step){
    if(!plasma.m)return;
    double h=step/sqrt(3.),inv=1./dx;
    push_current(vol,u,w,p,inv,.5*h);
    for(int x=0;x<vol;x++){
        Q div={0,0,0,0};
        for(int i=0;i<3;i++){
            int j=3*x+i,k=3*m[j]+i;
            div+=plasma.Y[j]-back(u[k],plasma.Y[k]);
            w[j]-=(h*plasma.m)*plasma.Y[j];
        }
        plasma.X[x]-=(h*inv)*div;
    }
    push_current(vol,u,w,p,inv,.5*h);
}
