// Charged-current contribution to the hard-loop current projection.
// Occupations are constant in each bin. Differentiate at their edges.
static double occ(const Gas *gas,double p){
    int i=p/gas->dp;
    return i>=0 && i<BINS ? gas->f[i]:0.;
}

static double projected(const Gas *gas,double g,double W2,double cut,int ns,const double *nodes){
    int n=BINS;
    while(n && gas->f[n-1]<1.e-18)--n;
    if(!n)return 0.;
    double cdf[BINS],weight=0.,total=0.;
    for(int i=0;i<n;i++){
        double jump=gas->f[i]-(i+1<n?gas->f[i+1]:0.);
        double p=(i+1)*gas->dp;
        weight+=p*p*fabs(jump);
        total+=p*p*jump;
        cdf[i]=weight;
    }
    double sum=0.,end=2.*n*gas->dp;
    for(int t=0;t<ns;t++,nodes+=5){
        int a=0,b=n-1;
        while(b>a){
            int i=(a+b)/2;
            if(cdf[i]>weight*nodes[0])b=i;else a=i+1;
        }
        double p=(a+1)*gas->dp,k=end*nodes[1],v=2.*nodes[2],z=.25+.5*nodes[3];
        double s=2.*p*k*v;
        if(s*fmin(z,1.-z)<cut || s==0.)continue;
        double l=p-(p-k)*z+sqrt(2.*p*k*(2.-v)*z*(1.-z))*nodes[4],r=p+k-l;
        if(l<=0 || r<=0)continue;
        double fk=occ(gas,k),fl=occ(gas,l),fr=occ(gas,r);
        double stat=fk*(1.-fl)*(1.-fr)+(1.-fk)*fl*fr;
        double delta=v*(1.-k*z/l+k*(1.-z)/r);
        double w=W2+s*z;
        double sign=(a+1<n && gas->f[a]<gas->f[a+1])?-1.:1.;
        sum+=sign*k*k*v*s*stat*delta/(w*w);
    }
    double pi=acos(-1.);
    return (weight/total)*sum/ns*end*.5*g*g*g*g/(32.*pi*pi*pi);
}

// Deposit the lost coherent energy, conserving the number of particles.
static double heat_current(Gas *gas,double S,double *mass,double *pressure,double E,double *res){
    double N=0.,N1=0.,z[BINS]={0.},sum=0.;
    double before=moments(gas,S,mass,pressure);
    for(int j=0;j<BINS;j++){
        double count=gas->f[j]*gas->weight[j];
        N+=count;
        if(j+1<BINS){
            z[j]=count*(1.-gas->f[j+1]);
            sum+=z[j]*(gas->energy[j+1]-gas->energy[j]);
        }
    }
    if(E==0.)return before;
    if(!(sum>0.) || E<0.)return NAN;
    for(int j=0;j<BINS;j++){
        gas->f[j]+=E*((j?z[j-1]:0.)-z[j])/(sum*gas->weight[j]);
        if(gas->f[j]<-1.e-13 || gas->f[j]>1.+1.e-13)return NAN;
        N1+=gas->f[j]*gas->weight[j];
        gas->peak=fmax(gas->peak,gas->f[j]);
    }
    double after=moments(gas,S,mass,pressure);
    *res=fmax(fabs(after-before-E)/fmax(after,1.),fabs(N1-N)/fmax(N,1.));
    return after;
}
