// The whole field equation for a push that the neutrinos catch. See stopped.py. Densities are shares of today's total, time is ln(size).
#include <math.h>
typedef struct{double Or,one,Om,Ok,slope,gamma,T0,lnm;} U;
static void rates(const U*c,double N,const double*s,double*d,double*o){
  double A=exp(N),ph=s[0],p=s[1],e=c->lnm+c->slope*c->gamma*ph; if(e>60)e=60;
  double y=exp(e)*A/c->T0,u=pow(.3173*y,1.83),f=pow(1+u,1/1.83),t=f/(1+u)*u;             // weight/temperature, energy, part from weight
  double A3=A*A*A,A4=A3*A,V=exp(-c->slope*ph),nu=c->one*f/A4,wt=c->one*t/A4;
  double E2=(c->Or/A4+c->Om/A3+c->Ok/(A*A)+nu+V)/(1-p*p/6);
  double dE2=-4*c->Or/A4-3*c->Om/A3-2*c->Ok/(A*A)-4*nu+wt-p*p*E2;
  d[0]=p; d[1]=-(3+.5*dE2/E2)*p+3*c->slope*(V-c->gamma*wt)/E2;
  if(o){o[0]=E2;o[1]=V;o[2]=nu;o[3]=p*p*E2/6;}}
// Dormand-Prince steps with error control. Starts on the steady share at N0, writes n+1 even points from N1 to today.
int roll(const double*q,double N0,double N1,int n,double tol,double*out){
  static const double a21=1./5,a31=3./40,a32=9./40,a41=44./45,a42=-56./15,a43=32./9,a51=19372./6561,a52=-25360./2187,a53=64448./6561,a54=-212./729,
    a61=9017./3168,a62=-355./33,a63=46732./5247,a64=49./176,a65=-5103./18656,b1=35./384,b3=500./1113,b4=125./192,b5=-2187./6784,b6=11./84,
    e1=71./57600,e3=-71./16695,e4=71./1920,e5=-17253./339200,e6=22./525,e7=-1./40;
  U u={q[0],q[1],q[2],q[3],q[4],q[5],q[6],q[7]}; const U*c=&u;
  double sl=c->slope,A=exp(N0),V=4/(3*sl*sl)*(c->Or+c->one)/(A*A*A*A),s[2]={-log(V)/sl,4/sl},N=N0,h=1e-4,k[7][2],x[2],sc[2]={1/(sl*c->gamma),.1/sl};
  long tries=0; int i=0;
  while(i<=n){
    double end=N1-N1*i/n; int hit=N+h>=end; if(hit)h=end-N;
    if(h<=1e-15){rates(c,N,s,k[0],out+4*i);i++;h=1e-5;continue;}
    rates(c,N,s,k[0],0);
    for(int j=0;j<2;j++)x[j]=s[j]+h*a21*k[0][j]; rates(c,N+h/5,x,k[1],0);
    for(int j=0;j<2;j++)x[j]=s[j]+h*(a31*k[0][j]+a32*k[1][j]); rates(c,N+.3*h,x,k[2],0);
    for(int j=0;j<2;j++)x[j]=s[j]+h*(a41*k[0][j]+a42*k[1][j]+a43*k[2][j]); rates(c,N+.8*h,x,k[3],0);
    for(int j=0;j<2;j++)x[j]=s[j]+h*(a51*k[0][j]+a52*k[1][j]+a53*k[2][j]+a54*k[3][j]); rates(c,N+8*h/9,x,k[4],0);
    for(int j=0;j<2;j++)x[j]=s[j]+h*(a61*k[0][j]+a62*k[1][j]+a63*k[2][j]+a64*k[3][j]+a65*k[4][j]); rates(c,N+h,x,k[5],0);
    for(int j=0;j<2;j++)x[j]=s[j]+h*(b1*k[0][j]+b3*k[2][j]+b4*k[3][j]+b5*k[4][j]+b6*k[5][j]); rates(c,N+h,x,k[6],0);
    double er=0,was=h; for(int j=0;j<2;j++)er=fmax(er,fabs(h*(e1*k[0][j]+e3*k[2][j]+e4*k[3][j]+e5*k[4][j]+e6*k[5][j]+e7*k[6][j]))/(tol*sc[j]));
    double fac=.9*pow(er+1e-30,-.2); h=was*fmin(5,fmax(.2,fac)); if(h>.02)h=.02;
    if(er<=1){N+=was;s[0]=x[0];s[1]=x[1];if(hit){N=end;rates(c,N,s,k[0],out+4*i);i++;if(h<1e-6)h=1e-6;}}
    if(!(s[0]==s[0])||++tries>50000000)return 1;}
  return 0;}
