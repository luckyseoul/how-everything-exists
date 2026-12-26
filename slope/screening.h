// Homogeneous, filled Fermi sphere. Included only in the screening build.
// m^2 = a S, S = mean scalar norm squared, c = d/(2 pi^2).
typedef struct { double a,c,P,injected,residual; } Gas;

// Return R(P,S) and write 2 dR/dS at fixed P into mass.
static double sphere(double P,double m2,double a,double c,double *mass){
    double p2=P*P, e=sqrt(p2+m2);
    if(m2==0.) {
        *mass=.5*a*c*p2;
        return .25*c*p2*p2;
    }
    double m=sqrt(m2);
    if(p2 < .01*m2){
        // Series for sqrt(1+z) and its inverse avoid cancellation at small P.
        double I=0., J=0., ci=1., cj=1., z=p2/m2;
        for(int k=0;k<=7;k++){
            I+=ci/(3.+2*k);
            J+=cj/(3.+2*k);
            ci*=z*(.5-k)/(1.+k);
            cj*=z*(-.5-k)/(1.+k);
        }
        *mass=a*c*P*p2/m*J;
        return c*P*p2*m*I;
    }
    double t=m2*asinh(P/m);
    *mass=.5*a*c*(P*e-t);
    return .125*c*(P*e*(2.*p2+m2)-m2*t);
}

// Invert R at fixed S after adding the dissipated kinetic energy.
// The zero-mass result brackets the root from above.
static double deposit(Gas *gas,double S,double added,double *mass){
    double m2=gas->a*S;
    double target=sphere(gas->P,m2,gas->a,gas->c,mass)+added;
    double lo=gas->P, hi=sqrt(sqrt(4.*target/gas->c));
    for(int j=0;j<64;j++){
        double mid=.5*(lo+hi);
        if(mid==lo || mid==hi) break;
        if(sphere(mid,m2,gas->a,gas->c,mass)<target) lo=mid;
        else hi=mid;
    }
    gas->P=.5*(lo+hi);
    gas->injected+=added;
    double R=sphere(gas->P,m2,gas->a,gas->c,mass);
    gas->residual=fmax(gas->residual,fabs(R-target)/fmax(1.,target));
    return R;
}

// Exported for independent quadrature tests.
void sphere_test(double P,double S,double a,double c,double *values){
    values[0]=sphere(P,a*S,a,c,values+1);
}
