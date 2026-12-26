// Inserted into the SCREENING build of thermal_su2.c by kinetic.py.
// Fixed comoving momentum cells, occupation per helicity/charge/color state.
#define BINS 1024
typedef struct {
    double a,c,dp,boost, injected, trial, residual, peak;
    double f[BINS], weight[BINS], energy[BINS];
    int angles;
} Gas;

static double moments(Gas *gas,double S,double *mass,double *pressure){
    double R=0.,m=0.,P=0.;
    for(int i=0;i<BINS;i++){
        double p=(i+.5)*gas->dp;
        double E=gas->energy[i]=sqrt(p*p+gas->a*S);
        double n=gas->f[i]*gas->weight[i];
        R+=n*E; m+=n/E; P+=n*p*p/E;
    }
    *mass=gas->a*m;
    *pressure=P/3.;
    return R;
}

// dn/dA=1-fi-fj; A is the attempted pair density. This integrates
// each pair exactly for fixed A, including i=j (two in one cell).
static double pair(Gas *gas,int i,int j,double budget){
    double wi=gas->weight[i],wj=gas->weight[j];
    double E=gas->energy[i]+gas->energy[j], r=1./wi+1./wj;
    if(i==j)r*=2.;  // both increments feed both blocking factors
    double dn=(1.-gas->f[i]-gas->f[j])*(-expm1(-budget*r/E))/r;
    gas->f[i]+=dn/wi;
    gas->f[j]+=dn/wj;
    gas->peak=fmax(gas->peak,fmax(gas->f[i],gas->f[j]));
    if(gas->f[i]<-1e-12 || gas->f[j]<-1e-12 || gas->peak>1.+1e-12) return NAN;
    return E*dn;
}

// Dilate the rest width, average over isotropic emission angles, update
// both daughters together. Debit precisely the accepted energy.
static double scatter(Gas *gas,double S,double g,double width,double dt,
                      Q *f,Q *v,Q *w,int vol,double ga,double *mass,double *pressure,int reverse){
    double before=moments(gas,S,mass,pressure);
    double W=.5*g*sqrt(S), EW=hypot(W,gas->boost);
    double p2=.25*W*W-gas->a*S;
    if(p2<=0.)return before;
    // fac=1 is a read-only query in the instrumented decay routine.
    double K=decay(f,v,w,vol,ga,1.);
    double budget=K*(-expm1(-dt*width*sqrt(S)*W/EW));
    double accepted=0.;
    gas->trial+=budget;
    for(int l=0;l<gas->angles;l++){
        double c=((reverse?gas->angles-1-l:l)+.5)/gas->angles;
        double split=c*gas->boost*sqrt(p2)/W;
        double A=.5*EW+split, B=.5*EW-split;
        int i=(int)(sqrt(fmax(0.,A*A-gas->a*S))/gas->dp);
        int j=(int)(sqrt(fmax(0.,B*B-gas->a*S))/gas->dp);
        if(i>=BINS || j>=BINS)return NAN;
        accepted+=pair(gas,i,j,budget/gas->angles);
    }
    if(!isfinite(accepted))return NAN;
    double removed=0.;
    if(K>0. && accepted!=0.){
        double fac=sqrt(1.-accepted/K);
        if(fac!=1.)removed=decay(f,v,w,vol,ga,fac);
    }
    gas->injected+=removed;
    double after=moments(gas,S,mass,pressure);
    gas->residual=fmax(gas->residual,fabs(after-before-removed)/fmax(1.,after));
    return after;
}

// Exercise the identical production update with prescribed initial data.
double pair_test(double *f,int same,double budget){
    Gas gas={.weight={2.,3.},.energy={5.,7.},.f={f[0],f[1]}};
    double r=pair(&gas,0,same?0:1,budget);
    f[0]=gas.f[0]; f[1]=gas.f[1];
    return r;
}
