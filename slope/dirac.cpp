// Continuous time, naive spatial derivative, temporal gauge. Even periodic
// box with antiperiodic fermions. Spin diagonalized, see fermions.md.
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
using Z = std::complex<double>;
constexpr int B = 4;  // two noise vectors, both energy signs
struct Psi { Z l[B], d[B], r[B]; }; // weak doublet and a right-handed top
struct Q {
    double a,b,c,d;
    Z A() const {return {a,-d};}
    Z C() const {return {c,-b};}
};
struct Bond {int x,y,sign;};
struct Grid {
    int V;
    double h,yuk;
    std::vector<Bond> edges[6];
    Grid(int n,double dx,double y): V(n*n*n),h(.5/dx),yuk(y/std::sqrt(2.)) {
        for(int x=0;x<V;x++){
            int eta=1;
            for(int j=0,l=n*n;j<3;j++,l/=n){
                int r=x/l%n; bool wrap=r==n-1;
                edges[2*j+r%2].push_back({x,x+(wrap?1-n:1)*l, wrap?-eta:eta});
                if(r%2)eta=-eta;
            }
        }
    }

    // H without splitting. Columns of U are (A,C) and (-conj(C),conj(A)).
    // Only the first Higgs column has a Yukawa coupling.
    void H(const Q *f,const Q *u,const Psi *p,Psi *z) const {
        for(int i=0;i<V;i++){
            Z a=yuk*f[i].A(), c=yuk*f[i].C();
            for(int k=0;k<B;k++){
                z[i].l[k]=a*p[i].r[k]; z[i].d[k]=c*p[i].r[k];
                z[i].r[k]=conj(a)*p[i].l[k]+conj(c)*p[i].d[k];
            }
        }
        for(int j=0;j<6;j++)for(auto e:edges[j]){
            auto &x=p[e.x], &w=p[e.y]; auto &X=z[e.x], &W=z[e.y];
            auto q=u[3*e.x+j/2]; Z a=q.A(), c=q.C(), s(0,e.sign*h);
            for(int k=0;k<B;k++){
                X.l[k]+=s*(a*w.l[k]-conj(c)*w.d[k]);
                X.d[k]+=s*(c*w.l[k]+conj(a)*w.d[k]);
                W.l[k]-=s*(conj(a)*x.l[k]+conj(c)*x.d[k]);
                W.d[k]-=s*(-c*x.l[k]+a*x.d[k]);
                X.r[k]-=s*w.r[k]; W.r[k]+=s*x.r[k];
            }
        }
    }
};
extern "C" Grid *make_grid(int n,double dx,double y){return new Grid(n,dx,y);}
extern "C" void drop_grid(Grid *g){delete g;}
extern "C" void apply(Grid *g,const Q *f,const Q *u,const Psi *p,Psi *z){g->H(f,u,p,z);}

// Each bond updates both ends at once. Edges within one group commute.
extern "C" void evolve_grid(Grid *g,const Q *f,const Q *u,Psi *p,double dt){
    double co=cos(.5*g->h*dt), si=sin(.5*g->h*dt);
    for(int pass=0;pass<13;pass++){
        if(pass==6){
            if(g->yuk==0.)continue;
            for(int i=0;i<g->V;i++){
                Z a=f[i].A(), c=f[i].C();
                double m=sqrt(norm(a)+norm(c));
                if(m==0.)continue;
                a/=m; c/=m;
                double b=cos(m*g->yuk*dt); Z s(0,-sin(m*g->yuk*dt));
                auto &x=p[i];
                for(int k=0;k<B;k++){
                    Z l=conj(a)*x.l[k]+conj(c)*x.d[k], d=(b-1.)*l+s*x.r[k];
                    x.l[k]+=a*d; x.d[k]+=c*d; x.r[k]=b*x.r[k]+s*l;
                }
            }
            continue;
        }
        int j=pass<6?pass:12-pass;
        for(auto e:g->edges[j]){
            auto &x=p[e.x], &w=p[e.y];
            auto q=u[3*e.x+j/2]; Z a=q.A(), c=q.C(); double s=e.sign*si;
            for(int k=0;k<B;k++){
                Z l=x.l[k], d=x.d[k], r=x.r[k];
                x.l[k]=co*l+s*(a*w.l[k]-conj(c)*w.d[k]);
                x.d[k]=co*d+s*(c*w.l[k]+conj(a)*w.d[k]);
                w.l[k]=co*w.l[k]-s*(conj(a)*l+conj(c)*d);
                w.d[k]=co*w.d[k]-s*(-c*l+a*d);
                x.r[k]=co*r-s*w.r[k]; w.r[k]=co*w.r[k]+s*r;
            }
        }
    }
}

// Evaluate an odd Chebyshev series for sign(H) by Clenshaw recursion.
extern "C" void sign_grid(Grid *g,const Q *f,const Q *u,const Psi *p,Psi *z,
                          double bound,int degree,const double *coef){
    std::vector<Psi> a(g->V), b(g->V);
    for(int k=degree;k>=0;k--){
        g->H(f,u,a.data(),z);
        double r=(k?2.:1.)/bound;
        for(int i=0;i<g->V;i++)for(int j=0;j<B;j++){
            auto update=[&](Z &target,Z src,Z h){target=coef[k]*src+r*h-target;};
            update(b[i].l[j],p[i].l[j],z[i].l[j]);
            update(b[i].d[j],p[i].d[j],z[i].d[j]);
            update(b[i].r[j],p[i].r[j],z[i].r[j]);
        }
        a.swap(b);
    }
    std::copy(a.begin(),a.end(),z);
}
