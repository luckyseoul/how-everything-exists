// background expansion: radiation, massive neutrinos, matter, curvature, and one of: Lambda, w0wa, exponential-potential field, thawing formula
#include <math.h>
#define NG 2.7255
// a negative mass is a bookkeeping trick from the neutrino surveys: it takes away the density that the same positive mass would add
static double fnu(double y){return y<0?2-fnu(-y):pow(1+pow(0.3173*y,1.83),1/1.83);}
static double dfnu(double y){if(y<0)return -dfnu(-y);double u=pow(0.3173*y,1.83);return pow(1+u,1/1.83-1)*u;} // y f'(y)
static double Mnu=0.06; // weight of the heaviest neutrino in eV, the other two massless
void set_mnu(double m){Mnu=m;}
typedef struct{double Og,Onr,Om,Ok,y1,h;int nmass;} C;
static void S(const C*c,double N,double*s,double*ds){
  double a=exp(N),a2=a*a,a4=a2*a2;
  // photons + 3 neutrinos (Neff=3.044): two massless, one of weight Mnu
  double onu=c->Onr/3; double y=c->y1*a;
  double nu=onu*(2+fnu(y))/a4, dnu=-4*nu+onu*dfnu(y)/a4;
  double g=c->Og/a4,m=c->Om/(a2*a),k=c->Ok/a2;
  *s=g+nu+m+k; *ds=-4*g+dnu-3*m-2*k;}
static double Uf=0; // the floor: a part of the push that never runs down
static void deriv(const C*c,double N,double ph,double p,double lam,double U0,double*dp,double*E2){
  double s,ds; S(c,N,&s,&ds); double V=U0*exp(-lam*ph),U=V+Uf;
  double e2=(s+U)/(1-p*p/6); double de2=ds-e2*p*p; *E2=e2;
  *dp=-(3+0.5*de2/e2)*p+3*lam*V/e2;}
static double field(const C*c,double N0,int n,double lam,double U0,double*E2,double*rho,double*w){
  double dN=-N0/n,ph=0,p=0,N=N0; double k1,k2,k3,k4,e;
  for(int i=0;i<=n;i++){
    deriv(c,N,ph,p,lam,U0,&k1,&e); if(E2){double s,ds;S(c,N,&s,&ds);double U=U0*exp(-lam*ph)+Uf;E2[i]=e;rho[i]=e-s;w[i]=(e*p*p/6-U)/(e*p*p/6+U);}
    if(i==n)break;
    double e2; deriv(c,N+dN/2,ph+dN/2*p,p+dN/2*k1,lam,U0,&k2,&e2);
    deriv(c,N+dN/2,ph+dN/2*(p+dN/2*k1),p+dN/2*k2,lam,U0,&k3,&e2);
    deriv(c,N+dN,ph+dN*(p+dN/2*k2),p+dN*k3,lam,U0,&k4,&e2);
    double nph=ph+dN*(p+dN/6*(k1+k2+k3)); p+=dN/6*(k1+2*k2+2*k3+k4); ph=nph; N+=dN;}
  return e;}
// model 0 Lambda;1 w0wa;2 field(lambda=p1, floor=p2, a share of today's push);3 thawing w=-1+(1+w0)a^3
int bg(double h,double wb,double wbc,double Ok,int model,double p1,double p2,double N0,int n,double*E2,double*rho,double*w,double*DC){
  C c; double h2=h*h; c.Og=2.4728e-5*pow(NG/2.7255,4)/h2; c.Onr=c.Og*0.2271*3.044; c.h=h; c.Ok=Ok; c.Om=wbc/h2;
  c.y1=Mnu/(1.95*0.0+ (pow(4./11.,1./3.)*NG*8.617333e-5)*pow(3.044/3.0,0.25));
  double s,ds; S(&c,0,&s,&ds); double Ode=1-s; if(Ode<=0)return 1; double dN=-N0/n;
  if(model==2){
    Uf=p2*Ode; double top=Ode-Uf,lo=top*(p2<0?1:0.5),hi=top*6,U0=top; if(top<=0)return 4; // shoot for E(1)=1. The push only runs down, so it started at top or higher; below that, a floor under zero can turn E^2 negative
    double f0=field(&c,N0,n/8,p1,lo,0,0,0)-1,f1=field(&c,N0,n/8,p1,hi,0,0,0)-1; if(p2!=0)for(int k=0;k<14&&f1<0;k++){hi*=2;f1=field(&c,N0,n/8,p1,hi,0,0,0)-1;} if(f0>1e-9||f1<0)return 2;
    for(int k=0;k<60;k++){U0=lo-f0*(hi-lo)/(f1-f0); if(k%3==2)U0=.5*(lo+hi); double f=field(&c,N0,n/8,p1,U0,0,0,0)-1; if(fabs(f)<1e-10)break; if(f<0){lo=U0;f0=f;}else{hi=U0;f1=f;}}
    field(&c,N0,n,p1,U0,E2,rho,w); for(int i=0;i<=n;i++)if(!(E2[i]>0))return 3;
  } else for(int i=0;i<=n;i++){
    double N=N0+i*dN,a=exp(N); S(&c,N,&s,&ds); double r=Ode,ww=-1;
    if(model==1){r=Ode*exp(-3*(1+p1+p2)*N-3*p2*(1-a)); ww=p1+p2*(1-a);}
    if(model==3){r=Ode*exp((1+p1)*(1-a*a*a)); ww=-1+(1+p1)*a*a*a;}
    rho[i]=r;w[i]=ww;E2[i]=s+r; if(E2[i]<=0)return 3;}
  DC[n]=0; // comoving distance in c/H0, Simpson on pairs with midpoint from neighbours
  double prev=1/sqrt(E2[n]);
  for(int i=n-1;i>=0;i--){double f=exp(-(N0+i*dN))/sqrt(E2[i]); DC[i]=DC[i+1]+0.5*dN*(f+prev); prev=f;}
  // Euler-Maclaurin correction for trapezoid
  double g1=(exp(-(N0+(n-1)*dN))/sqrt(E2[n-1])-1/sqrt(E2[n]))/(-dN);
  for(int i=0;i<n;i++){double fi=exp(-(N0+i*dN))/sqrt(E2[i]),fj=exp(-(N0+(i+1)*dN))/sqrt(E2[i+1]); double gi=(fj-fi)/dN; DC[i]-=dN*dN/12*(g1-gi);}
  return 0;}
