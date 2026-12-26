"""Angular current relaxation at the actual simulated spectra, see dissipation.md."""
import ctypes as ct
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.special import expit
from scipy.stats import qmc
from current_limits import ledger

HERE=Path(__file__).resolve().parent
G=.55


def build():
    src='''#include <math.h>
typedef double Q __attribute__((vector_size(32)));
extern double decay(Q*,Q*,Q*,int,double,double);
#include "kinetic.h"
#include "dissipate.h"
double edge(double h, const double *f, double g, double w2, double cut,
            int ns, const double *u){
    Gas gas={.dp=h};
    for(int i=0;i<BINS;i++)gas.f[i]=f[i];
    return projected(&gas,g,w2,cut,ns,u);
}
'''
    with tempfile.TemporaryDirectory() as tmp:
        so=tmp+'/edge.so'
        subprocess.run(['gcc','-O3','-shared','-fPIC','-I',str(HERE),'-x','c','-','-lm',
                        '-o',so,'-Wno-psabi'],input=src,text=True,check=True)
        fun=ct.CDLL(so).edge
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fun.argtypes=[ct.c_double,arr,ct.c_double,ct.c_double,ct.c_double,ct.c_int,arr]
    fun.restype=ct.c_double
    return fun


def quadrature(f,h,w2,cut,nodes,profile):
    # Independent: importance sample k with k^2 dk and restrict the
    # incoming angle to the allowed domain for each (p,k,z).
    p=(np.arange(len(f))+.5)*h
    if profile=='edge':
        p+=h/2
        mass=p*p*(f-np.r_[f[1:],0.])
    elif profile=='occupancy':
        mass=p*p*f*(1-f)
    else:
        raise ValueError(profile)
    cdf=np.cumsum(abs(mass))
    j=np.searchsorted(cdf,nodes[:,0]*cdf[-1])
    sign=np.sign(mass[j])*cdf[-1]/mass.sum()
    p=p[j]
    kmax=2.*h*(np.nonzero(f)[0][-1]+1)
    k=kmax*np.cbrt(nodes[:,1])
    z=.25+.5*nodes[:,3]
    lo=np.minimum(2.,cut/(2*p*k*np.minimum(z,1.-z)))
    v=lo+(2.-lo)*nodes[:,2]
    s=2*p*k*v
    a=p*(1-z)+k*z+np.sqrt(2*p*k*(2-v)*z*(1-z))*nodes[:,4]
    r=p+k-a
    def occ(x):
        return np.r_[f,0.][np.clip((x/h).astype(int),0,len(f))]
    fk,fa,fr=occ(k),occ(a),occ(r)
    stat=fk*(1-fa-fr)+fa*fr
    # v1 dot (v1-v2+v3-v4), with energies separated from directions
    dot=v-s*z/(2*p*a)+s*(1-z)/(2*p*r)
    ds=G**4*s/(16*np.pi*(w2+s*z)**2)
    return kmax**3/(6*np.pi**2)*np.mean(sign*stat*v*dot*ds*.5*(1.-.5*lo))


def main():
    edge=build()
    data={}
    angular=json.loads((HERE/'angular.json').read_text())['runs']['1.50 mean']
    cases={}
    for n in [16,24,48]:
        row=ledger(n,3.4)
        f=np.array(row['light']['f'])
        assert f.shape==(1024,) and row['light']['dp']==.05
        w2=.25*G**2*row['S']
        cases[str(n)]=(f,.05,w2,4*row['debye2'])
        if n==48:
            cases['late_mean']=(f,.05,.25*G**2*row['mean']['rms_field']**2,4*row['debye2'])
            cases['heavy']=(f,.05,100.89468492565673,9*row['debye2'])
            cases['wider']=(f,.05,w2,row['debye2'])
    for dp in [.05,.1]:
        cases['thermal_'+str(dp)]=(expit(-dp*(np.arange(1024)+.5)/1.5),
                                 dp,angular['W2'],angular['minimum_transfer2'])
    groups={k:[] for k in cases}
    for batch in range(8):
        u=qmc.Sobol(5,seed=710+batch,bits=30).random_base2(18)+2.**-31
        u[:,4]=np.cos(2*np.pi*u[:,4])
        for name,(f,h,w2,cut) in cases.items():
            row=[edge(h,f,G,w2,cut,len(u),u)]
            if not name.startswith('thermal'):
                row.extend(quadrature(f,h,w2,cut,u,z) for z in ('edge','occupancy'))
            groups[name].append(row)
    for name,values in groups.items():
        avg=np.mean(values,axis=0)
        se=np.std(values,axis=0,ddof=1)/np.sqrt(len(values))
        f,h,w2,cut=cases[name]
        out=dict(W2=w2,minimum_transfer2=cut,pair=avg[0],eight=8*avg[0],se=se.tolist())
        if len(avg)>1:
            out.update(independent=avg[1],occupancy=avg[2])
            error=abs(avg[1]/avg[0]-1)
        else:
            error=abs(avg[0]/angular['direct']-1)
        out['relative_error']=error
        print(name,out,flush=True)
        if error>.01 or max(se/avg)>.005:
            raise ArithmeticError(name)
        data[name]=out
    (HERE/'weak_rate.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
