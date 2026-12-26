"""Couple homogeneous top modes to the SU(2) lattice. See yukawa.md."""
import ctypes as ct
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
from scipy.special import expit

import lattice
import slope
import thermal

HERE = Path(__file__).resolve().parent


def build():
    """Add a force on both half kicks without changing the gauge solver."""
    source = (HERE/'thermal_su2.c').read_text()
    changes = {
        'int su2(int n,': '''#include "yukawa.h"
int su2_tops(double a2,double dp,double *r,int count,double *diagnostics,int n,''',
        '// The stored momenta are half a step behind except at t=0.': '''
        Tops gas={a2,dp,r,count};
        double S=s2/vol, *d=diagnostics+7*t;
        if(t>0){
            double kick=top_step(gas,S,.5*dt,0,d);
            for(int i=0;i<vol;i++)v[i]-=kick*f[i];
        }
        top_step(gas,S,0.,t==0,d);
        daughters=d[0];''',
        'if(t<steps){': '''if(t<steps){
            double kick=top_step(gas,S,.5*dt,0,d);
            for(int i=0;i<vol;i++)v[i]-=kick*f[i];'''}
    for old,new in changes.items():
        if source.count(old)!=1:
            raise ValueError('Check thermal_su2.c hook '+old)
        source=source.replace(old,new)
    with TemporaryDirectory() as tmp:
        so=Path(tmp)/'tops.so'
        subprocess.run(['gcc','-std=c11','-O3','-march=native','-fno-math-errno',
                        '-fPIC','-shared','-I',str(HERE),'-x','c','-','-lm','-o',str(so)],
                       input=source,text=True,check=True)
        lib=ct.CDLL(str(so))
    F,I,A=ct.c_double,ct.c_int,lattice.arr
    lib.su2_tops.argtypes=[F,F,A,I,A]+thermal.su2.argtypes
    lib.su2_tops.restype=I
    lib.top_test.argtypes=[F,F,A,I,F,F,I,A]
    lib.top_test.restype=F
    return lib


LIB=build()


def run(xi,n=48,dt=.02,pmax=24.,dp=.02,y=.5,seed=73,end=2.8):
    if min(dp,dt,end)<=0 or y<0 or pmax<dp or not np.isclose(round(pmax/dp)*dp,pmax):
        raise ValueError('Require positive steps, nonnegative y and whole momentum bins')
    row = thermal.use_history(xi)
    _,bg,eta,inv=lattice.background()
    l0,b,q0=lattice.coupling(125.2,171.3)
    g,L=.55,2*n/3
    steps=int(np.ceil(eta(end)/dt))
    t=np.linspace(0,eta(end),steps+1)
    x=inv(t)
    q,A=bg(x).T
    qx,Ax=bg(x,1).T
    factor=6*xi-1
    scale=np.log(row['H_end_GeV']/(slope.GEV*q0))-x
    table=np.stack([factor*A,q*q,scale,factor*q*Ax,2*q*q*qx,-q],axis=1)
    f,v,w,vac=thermal.initial(n,L,3.6,seed,g,xi)
    log=np.zeros((steps+1,10))
    diag=np.zeros((steps+1,7))
    count=round(pmax/dp)
    r=np.empty((count,3))
    stop=LIB.su2_tops(.5*y*y,dp,r,count,diag,n,steps,L/n,t[1],g,0.,4.,l0,b,table,f,v,w,log)
    if stop<0:
        raise ArithmeticError('Allocation or field failure')
    if stop:
        log,diag,t,x,q,table=[z[:stop] for z in (log,diag,t,x,q,table)]
    if not (np.isfinite(log).all() and np.isfinite(diag).all()):
        raise ArithmeticError('Nonfinite trajectory')
    ke,gr,pe,var,hi,power,el,mag,gauss,R=log.T
    _,number,mass,pol,peak,err,light=diag.T
    energy=ke+gr+pe+el+mag+R-vac-el[0]
    hamiltonian=energy+.5*table[:,0]*var
    defect=hamiltonian-hamiltonian[0]-cumulative_trapezoid(power,t,initial=0.)
    zero=q0*slope.GEV*np.exp(-np.sqrt(-l0/b))
    mu=np.sqrt(hi*hi+q*q)*np.exp(-x)*row['H_end_GeV']
    j=np.argmax(mu)
    def point(i):
        return dict(x=x[i],peak_over_zero=mu[i]/zero,R=R[i],number=number[i],
                    occupation_mass2=mass[i],coherence_mass2=pol[i],curvature_mass2=table[i,0],
                    rms_chi=np.sqrt(var[i]),peak_occupation=peak[i])
    out=dict(xi=xi,n=n,L=L,end=end,dt=dt,pmax=pmax,dp=dp,y=y,seed=seed,gauss=gauss.max(),
             spin_error=err.max(),energy_error=np.max(abs(defect))/np.max(abs(energy)),
             peak_occupation=peak.max(),peak_R=R.max(),peak_mass2=mass.max(),
             peak_abs_coherence=np.max(abs(pol)),highest_field=point(j),final=point(-1))
    if stop:
        out['stop']=x[-1]
    elif end==2.8:
        late=x>2.5
        E=energy[late].mean()
        out.update(E=E,R=R[late].mean(),R_over_E=R[late].mean()/E,light=light[late].mean(),
                   required=(1+row['dark']/E)/(1+slope.LIMIT/slope.LEFTOVER),
                   gauge=(el+mag)[late].mean(),mean_mass2=mass[late].mean(),
                   mean_pol=pol[late].mean(),R_min=R[late].min(),R_max=R[late].max())
    if mu.max()>=zero:
        out['crossing']=point(np.argmax(mu>=zero))
    if (out['gauss']>1.e-9 or out['spin_error']>1.e-9 or
        out['peak_occupation']>1.+1.e-10 or out['energy_error']>.02):
        raise ArithmeticError('Charge, spin or energy error',out)
    print(out,flush=True)
    return out


def task(params):
    if 'target' in params:
        import rare
        with rare.conditioned(params['target']) as info:
            out=run(**{k:v for k,v in params.items() if k!='target'})
        return dict(out,**info)
    return run(**params)


def jobs():
    configs={'full':{},'small':dict(n=24),'short':dict(n=24,pmax=12.),
             'long':dict(n=24,pmax=48.),'half':dict(n=24,dt=.01),
             'dense':dict(n=24,dp=.01),'free':dict(n=24,y=0.)}
    return {str(xi)+' '+name:dict(xi=xi,**params) for name,params in configs.items()
            for xi in (4.,4.5)} | {'5.0 full':dict(xi=5.),'5.0 half':dict(xi=5.,dt=.01),
                                   '4.5 tail':dict(xi=4.5,dt=.01,target=8.,end=2.1),
                                   '4.0 tail':dict(xi=4.,dt=.01,target=14.,end=2.1)}


def scan():
    configs=jobs()
    with ProcessPoolExecutor(max_workers=2) as pool:
        return dict(zip(configs,pool.map(task,configs.values())))


def mode_checks():
    """One momentum. A sudden mass jump admits an elementary solution."""
    a,dp,S,dt=.125,1.,8.,.7
    p,m=dp/2,np.sqrt(a*S)
    w=np.hypot(p,m)
    hx,hz,theta=p/w,m/w,2*w*dt
    c=12*dp*p*p/(2*np.pi**2)
    n=(1-hx)/2
    r,d=np.empty(3),np.empty(7)

    def step(s,t=0.,vacuum=False):
        return LIB.top_test(a,dp,r,1,s,t,vacuum,d)

    step(S,vacuum=True)
    for _ in range(100):
        step(S,dt)
    step(S)
    errors={'static':float(abs(d).max())}
    step(0.,vacuum=True)
    initial=r.copy()
    kick=step(S,dt)
    step(S)
    expected=c*m/(2*S)*hz*((1-hx)*dt+hx*np.sin(theta)/(2*w))
    errors['quench']=max(abs(d[4]-n),abs(d[0]-c*w*n),abs(d[2]-c*a*n/w),
                          abs(d[3]-c*m/(2*S)*hx*hz*np.cos(theta)),abs(kick-expected))
    force=d[2]+d[3]
    h=.0001
    step(S+h)
    plus=d[0]
    step(S-h)
    errors['force']=abs(force-(plus-d[0])/h)
    reverse=step(S,-dt)
    errors['reverse']=max(abs(r-initial).max(),abs(reverse+kick))
    if max(errors.values())>1.e-10:
        raise ArithmeticError('Mode identity failed',errors)
    return errors


def equilibrium(run):
    """Compare the last occupations to a charge-symmetric gas of the same energy."""
    z=run['final']
    dp,cut=run['dp'],run['pmax']
    k=(np.arange(round(cut/dp))+.5)*dp
    w=np.sqrt(k*k+.5*(run['y']*z['rms_chi'])**2)
    weight=12*dp*k*k/(2*np.pi**2)

    def energy(T):
        return np.sum(weight*w*expit(-w/T))

    T=brentq(lambda t: energy(t)-z['R'],1.e-9,100*cut)
    n=expit(-w/T)
    expected=np.sum(weight*n)
    return dict(comparison_T=T,number=expected,number_ratio=z['number']/expected,
                peak_occupation=n.max(),energy_error=abs(energy(T)/z['R']-1))


def report(runs):
    for label,r in runs.items():
        if r['y'] and 'E' in r:
            r['same_energy_equilibrium']=equilibrium(r)
        if not r['y'] and (r['peak_R']>1.e-13 or r['peak_abs_coherence']>1.e-13):
            raise ArithmeticError('Decoupled fermions gained energy',label)
    for xi in ('4.0','4.5'):
        a,b,c=(runs[xi+' '+k] for k in ('small','half','dense'))
        if (b['energy_error']>.5*a['energy_error'] or
            abs(b['R_over_E']-a['R_over_E'])>.002 or abs(c['R_over_E']-a['R_over_E'])>.002):
            raise ArithmeticError('Work balance or pair share did not converge at '+xi)
    if abs(runs['5.0 full']['stop']-runs['5.0 half']['stop'])>.01:
        raise ArithmeticError('Stop time changed under refinement')

    result=dict(inputs=dict(mt_GeV=171.3,mh_GeV=125.2,cut=3.6,g=.55,channels=0.,
                            stop_ratio=4.,degeneracy=12,x_end=2.8,x_mean_start=2.5),
                checks=mode_checks(),runs=runs)
    path=HERE/'yukawa.json'
    path.with_suffix('.tmp').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
    path.with_suffix('.tmp').replace(path)


if __name__=='__main__':
    report(scan())
