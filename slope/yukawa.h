// Homogeneous Dirac modes. Lengths and momenta use the same conformal
// units as thermal_su2.c. d=12 counts quarks and antiquarks, spin and color.
typedef struct {
    double a, dp, *r;
    int count;
} Tops;

// Rotate around h=(p,0,m)/omega with S=<|chi|^2> fixed. The other two
// axes are e=(h_z,0,-h_x) and h x e. Return the exact momentum impulse
// coefficient integrated over dt. A zero step measures the state.
double top_step(Tops gas, double S, double dt, int vacuum, double *d){
    double m=sqrt(gas.a*S), pi=acos(-1.), c=12.*gas.dp/(2.*pi*pi);
    double impulse=0., E=0., number=0., mass=0., pol=0., peak=0., err=0., light=0.;
    for(int i=0;i<gas.count;i++){
        double p=(i+.5)*gas.dp, p2=p*p, omega=sqrt(p2+m*m);
        double hx=p/omega, hz=m/omega, *r=gas.r+3*i;
        if(vacuum){r[0]=-hx; r[1]=0.; r[2]=-hz;}
        double z=hx*r[0]+hz*r[2], u=hz*r[0]-hx*r[2], v=r[1];
        // |r+h|^2/4 avoids cancellation in n=(1+z)/2 at high momentum.
        double n=.25*((1.+z)*(1.+z)+u*u+v*v);
        if(dt!=0.){
            double angle=2.*omega*dt, co=cos(angle), si=sin(angle);
            double I=(si*u-(1.-co)*v)/(2.*omega);
            impulse+=p2*(2.*n*hz*dt-hx*I);
            double w=co*u-si*v;
            r[0]=z*hx+w*hz;
            r[1]=si*u+co*v;
            r[2]=z*hz-w*hx;
        } else {
            E+=p2*omega*n;
            number+=p2*n;
            light+=p2*p*n;
            mass+=p2*n/omega;
            pol-=p2*hx*u;
            peak=fmax(peak,n);
            err=fmax(err,fabs(z*z+u*u+v*v-1.));
        }
    }
    double pref=S>0.? .5*c*m/S : 0.;
    if(dt==0.){
        d[0]=c*E; d[1]=c*number; d[2]=c*gas.a*mass; d[3]=pref*pol;
        d[4]=peak; d[5]=err; d[6]=c*light;
    }
    return pref*impulse;
}

double top_test(double a,double dp,double *r,int count,double S,double dt,int vacuum,double *d){
    return top_step((Tops){a,dp,r,count},S,dt,vacuum,d);
}
