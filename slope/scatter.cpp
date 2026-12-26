// Isotropic contact collisions plus schematic medium-assisted splitting.
// The state is particle NUMBER per shell including all internal states.
// Last three numbers represent the occupied rest modes. See scatter.md.
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
enum { L,T,R,H,W,V, NG };
constexpr int d[] = {36,12,42,4,6,18};
constexpr int sign[] = {-1,-1,-1,1,1,1};
constexpr double g=.55, pi=3.14159265358979323846;
constexpr double amplitude=g*g*g*g, alpha=g*g/(4*pi);
struct Reaction { int a,b,c,e; };
// Labels are sectors, not charge eigenstates. Conjugate pairs are pooled.
constexpr Reaction net[]={
    {L,W,L,W},{L,V,L,V},{T,V,T,V},{R,V,R,V},{H,W,H,W},
    {L,W,L,V},{T,H,T,V},{L,L,W,W},{L,L,V,V},{T,T,V,V},
    {R,R,V,V},{H,H,W,W}
};

struct Pair { double f,b; }; // occupied pair and vacancy or Bose factors

// For fixed total shell index s, q_i = sum_k min(i,s-i,k,s-k) p_k.
// Sum the tails first, then take a cumulative sum. O(n) per total.
void fold(const Pair *p,Pair *q,int lo,int hi){
    int mid=(lo+hi)/2;
    Pair tail{};
    for(int i=mid;i>=lo;i--){
        int j=lo+hi-i;
        tail.f+=p[i].f; tail.b+=p[i].b;
        if(i!=j){tail.f+=p[j].f; tail.b+=p[j].b;}
        q[i]=tail;
    }
    Pair sum{(lo-1)*tail.f,(lo-1)*tail.b};
    for(int i=lo;i<=mid;i++){
        sum.f+=q[i].f; sum.b+=q[i].b;
        q[lo+hi-i]=q[i]=sum;
    }
}
}

// jac=0 gives the rate vector. jac=1 independently enumerates every
// reaction to assemble the exact Jacobian. jac=2 checks the fast sum.
extern "C" void rates(int n,double dp,int rest,const double *scales,
                      const double *y,double *out,int jac){
    int m=NG*n+3;
    std::fill(out,out+(jac==1?m*m:m),0.);
    std::vector<double> f(m),b(m),w(m),spl(m);
    auto at=[=](int a,int i){return a*n+i-1;};
    double density=0;
    for(int a=0;a<NG;a++)for(int i=1;i<=n;i++){
        int h=at(a,i);
        w[h]=d[a]*dp*dp*dp*i*i/(2*pi*pi);
        f[h]=y[h]/w[h]; b[h]=1.+sign[a]*f[h];
        density+=y[h];
    }
    auto flux=[&](int i,int j,int k,int l,double c,bool mode){
        // (i,j) <-> (k,l). The coherent mode i has no spontaneous
        // contribution to the inverse reaction, and uses a unit weight.
        double in=f[i]*f[j], enter=b[i]*b[j], exit=b[k]*b[l], rev=f[k]*f[l];
        if(jac!=1){
            double z=c*(in*exit-enter*rev);
            out[i]-=z;out[j]-=z;out[k]+=z;out[l]+=z;
        }else{
            auto col=[&](int u,double z){
                z*=c/w[u];
                out[i*m+u]-=z;out[j*m+u]-=z;out[k*m+u]+=z;out[l*m+u]+=z;
            };
            col(i,f[j]*exit-(mode?1:sign[i/n])*b[j]*rev);
            col(j,f[i]*exit-sign[j/n]*b[i]*rev);
            col(k,sign[k/n]*in*b[l]-enter*f[l]);
            col(l,sign[l/n]*in*b[k]-enter*f[k]);
        }
    };
    std::vector<Pair> p(n+1),r(n+1),q(n+1),t(n+1);
    for(auto [a,h,c,e]:net){
        double count=std::min({d[a],d[h],d[c],d[e]})*1.;
        if(a==h)count*=.5;
        if(c==e)count*=.5;
        if(a==c && h==e)count*=.5;
        double coeff=scales[0]*count*amplitude*std::pow(dp,4)/(128*std::pow(pi,5));
        if(coeff==0)continue;
        for(int s=2;s<=2*n;s++){
            int lo=std::max(1,s-n),hi=std::min(n,s-1);
            if(jac){
                for(int i=lo;i<=hi;i++)for(int k=lo;k<=hi;k++){
                    double z=coeff*std::min({i,s-i,k,s-k});
                    flux(at(a,i),at(h,s-i),at(c,k),at(e,s-k),z,false);
                }
                continue;
            }
            for(int i=lo;i<=hi;i++){
                int u=at(a,i),v=at(h,s-i),x=at(c,i),z=at(e,s-i);
                p[i]={f[u]*f[v],b[u]*b[v]};
                r[i]={f[x]*f[z],b[x]*b[z]};
            }
            fold(p.data(),q.data(),lo,hi);
            fold(r.data(),t.data(),lo,hi);
            for(int i=lo;i<=hi;i++){
                double A=coeff*(p[i].b*t[i].f-p[i].f*t[i].b);
                double B=coeff*(r[i].b*q[i].f-r[i].f*q[i].b);
                out[at(a,i)]+=A;out[at(h,s-i)]+=A;
                out[at(c,i)]+=B;out[at(e,s-i)]+=B;
            }
        }
    }

    // Effective 1 <-> 2 splitting, normalized per parent. Both orders
    // for identical daughters are included in the chosen total width.
    if(scales[1]>0 && density>0){
        for(int a=0;a<NG;a++){
            int g2=(a==H || a==W)?W:V;
            for(int h=2;h<=n;h++){
                int i=at(a,h);
                double width=scales[1]*alpha*alpha*std::sqrt(density/(118*h*dp));
                double c=width*w[i]/(h-1);
                for(int u=1;u<h;u++){
                    int k=at(a,u),l=at(g2,h-u);
                    double z=c*(f[i]*b[k]*b[l]-b[i]*f[k]*f[l]);
                    spl[i]-=z; spl[k]+=z; spl[l]+=z;
                    if(jac==1){
                        auto col=[&](int v,double dz){
                            dz*=c/w[v];
                            out[i*m+v]-=dz;out[k*m+v]+=dz;out[l*m+v]+=dz;
                        };
                        col(i,b[k]*b[l]-sign[a]*f[k]*f[l]);
                        col(k,sign[a]*f[i]*b[l]-b[i]*f[l]);
                        col(l,f[i]*b[k]-b[i]*f[k]);
                    }
                }
            }
        }
        for(int i=0;i<NG*n;i++){
            if(jac!=1)out[i]+=spl[i];
            else for(int j=0;j<NG*n;j++)out[i*m+j]+=spl[i]/(2*density);
        }
    }

    // A rest quantum of energy M hits a massless fermion of energy p.
    // Uniform CM scattering gives a flat outgoing fermion energy on
    // [M/2,M/2+p]. Integrate on the same energy grid in both directions.
    for(int a=0;a<3;a++){
        double strength=scales[2+a];
        if(!strength)continue;
        int i=NG*n+a, target=(a==0?T:L), rad=(a==0?V:W);
        w[i]=1.; f[i]=b[i]=y[i];
        double mass=dp*rest;
        for(int u=1;u<=n;u++){
            int j=at(target,u);
            double c=strength*amplitude*w[j]/(32*pi*mass*u*dp*u);
            for(int k=(rest+1)/2;k<=u+rest/2;k++){
                int l=rest+u-k;
                if(k>n||l>n)continue;
                double edge=(2*k==rest||2*l==rest)?.5:1.;
                flux(i,j,at(target,k),at(rad,l),c*edge,true);
            }
        }
    }

    // Restricted tree channel h(at rest)+gluon -> bottom+antibottom.
    // Integrate 1/(1-cos^2 theta) exactly across each output cell.
    if(scales[5]>0){
        const double gs=scales[7],yb=scales[8],temp=scales[9],mass=rest*dp;
        int i=NG*n;
        w[i]=1.; f[i]=b[i]=y[i];
        for(int u=1;u<=n;u++){
            double p=u*dp, mp=mass*p, s=mass*mass+2*mp;
            double cut=std::min(.5,1.-scales[5]*gs*gs*temp*temp/mp);
            double keep=std::clamp((p+.5*dp-4*temp)/dp,0.,1.);
            if(cut<=0||keep==0)continue;
            int j=at(V,u);
            double a=.5*gs*gs*yb*yb*(std::pow(mass,4)+s*s)/(mp*mp);
            double pref=keep*(16./d[V])*w[j]*a/(64*pi*mp);
            for(int k=std::max(1,u+rest-n);k<=std::min(n,u+rest-1);k++){
                double center=double(2*k-rest-u)/u;
                double lo=std::max(-cut,center-1./u);
                double hi=std::min(cut,center+1./u);
                if(hi>lo)flux(i,j,at(R,k),at(R,u+rest-k),
                              pref*(std::atanh(hi)-std::atanh(lo)),true);
            }
        }
    }
    // W-like quanta at rest, narrow line at M/2. Pauli and inverse
    // factors reduce to 1-2f for equal-energy, charge-symmetric daughters.
    if(scales[6]>0){
        int i=NG*n+1, j=at(L,rest/2);
        double width=scales[6]*9*g*g*(rest*dp)/(48*pi);
        double A=width*(1-2*f[j]);
        if(jac!=1){
            out[i]-=A*y[i];out[j]+=2*A*y[i];
        }else{
            double D=-2*width*y[i]/w[j];
            out[i*m+i]-=A;out[j*m+i]+=2*A;
            out[i*m+j]-=D;out[j*m+j]+=2*D;
        }
    }

    // Conditional loss of collective energy into light-particle momenta.
    // Upward hops preserve number and respect Pauli blocking. Their
    // energy gain is exactly the energy removed from the collective mode.
    if(scales[10]>0){
        int i=NG*n+2;
        double total=0;
        for(int j=0;j<n-1;j++)total+=y[j]*b[j+1];
        if(total<=0)return;
        double a=scales[10]*rest/total;
        if(jac!=1){
            out[i]-=scales[10]*y[i];
            for(int j=0;j<n-1;j++){
                double z=a*y[i]*y[j]*b[j+1];
                out[j]-=z; out[j+1]+=z;
            }
        }else{
            out[i*m+i]-=scales[10];
            for(int j=0;j<n-1;j++){
                double r=y[j]*b[j+1];
                out[j*m+i]-=a*r;out[(j+1)*m+i]+=a*r;
                for(int k=0;k<n;k++){
                    double dk=(k<n-1?b[k+1]:0)-(k?y[k-1]/w[k]:0);
                    double local=(j==k?b[j+1]:0)-(j+1==k?y[j]/w[k]:0);
                    double deriv=a*y[i]*(local-r*dk/total);
                    out[j*m+k]-=deriv; out[(j+1)*m+k]+=deriv;
                }
            }
        }
    }
}
