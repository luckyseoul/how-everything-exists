"""Energy-conserving homogeneous fermion stress test on the original candidate."""
import ctypes as ct
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad

import lattice
import slope
import thermal

HERE = Path(__file__).resolve().parent
C, H, SO = [HERE/name for name in ('thermal_su2.c', 'screening.h', 'screening_kernel.so')]
if not SO.exists() or SO.stat().st_mtime < max(C.stat().st_mtime,H.stat().st_mtime):
    subprocess.run(['gcc','-DSCREENING','-std=c11','-O3','-march=native','-fno-math-errno',
                    '-fPIC','-shared',str(C),'-lm','-o',str(SO)],check=True)
lib = ct.CDLL(str(SO))
lib.su2_screened.argtypes = [ct.c_double]*2+[lattice.arr]+thermal.su2.argtypes
lib.su2_screened.restype = ct.c_int
lib.sphere_test.argtypes = [ct.c_double]*4+[lattice.arr]
lib.sphere_test.restype = None


def run(y,states,dt):
    row,bg,eta,inv=lattice.background()
    params=thermal.case['field']['params']
    n,L,cut,seed,end=[params[k] for k in ('n','L','cut','seed','end')]
    l0,b,q0=lattice.coupling(params['mh'],params['mt'])
    g=.55
    width=9*g**3/(96*np.pi)
    steps=int(np.ceil(eta(end)/dt))
    t=np.linspace(0,eta(end),steps+1)
    x=inv(t)
    q,A=bg(x).T
    qx,Ax=bg(x,1).T
    factor=6*params['xi']-1
    scale=np.log(row['H_end_GeV']/(slope.GEV*q0))-x
    table=np.stack([factor*A,q*q,scale,factor*q*Ax,2*q*q*qx,-q],axis=1)
    f,v,w,vac=thermal.initial(n,L,cut,seed,g)
    log=np.zeros((steps+1,10))
    diag=np.zeros((steps+1,4))
    stop=lib.su2_screened(y,states,diag,n,steps,L/n,t[1],g,width,4.,l0,b,table,f,v,w,log)
    if stop<0:
        raise ArithmeticError('Allocation or field failure')
    if stop:
        log,diag,t,x,q,table=[z[:stop] for z in (log,diag,t,x,q,table)]
    if not (np.isfinite(log).all() and np.isfinite(diag).all()):
        raise ArithmeticError('Nonfinite gas trajectory')
    ke,gr,pe,var,hi,power,el,mag,gauss,gas=log.T
    P,mass,injected,residual=diag.T
    energy=ke+gr+pe+el+mag+gas-vac-el[0]
    hamiltonian=energy+.5*table[:,0]*var
    work=cumulative_trapezoid(power,t,initial=0.)
    defect=hamiltonian-hamiltonian[0]-work
    zero=q0*slope.GEV*np.exp(-np.sqrt(-l0/b))
    mu=np.sqrt(hi*hi+q*q)*np.exp(-x)*row['H_end_GeV']
    ceiling=.5*y*y*np.sqrt(states*gas/(2*np.pi**2))
    if np.min(np.diff(P)) < -1.e-13 or np.max(mass-ceiling)>1.e-11:
        raise ArithmeticError('Gas occupancy check failed')
    def record(j):
        return dict(x=x[j],peak_over_zero=mu[j]/zero,gas=gas[j],injected=injected[j],
                    reversible=gas[j]-injected[j],P=P[j],mass2=mass[j],
                    curvature_mass2=table[j,0],massless_ceiling=ceiling[j],rms_chi=np.sqrt(var[j]))
    out=dict(y=y,states=states,dt=dt,gauss=gauss.max(),deposit_error=residual.max(),
             energy_error=np.max(abs(defect))/np.max(abs(energy)),final=record(-1))
    if stop:
        out['stop']=x[-1]
    if np.max(mu)>=zero:
        out['crossing']=record(np.argmax(mu>=zero))
    if out['gauss']>1.e-9 or out['deposit_error']>1.e-12 or out['energy_error']>.02:
        raise ArithmeticError('Gauss, gas or total energy error')
    print(out,flush=True)
    return out


def gas_check():
    """Compare both closed forms with independent quadrature around the series switch."""
    a,c=.5*.5**2,12/(2*np.pi**2)
    error=0.
    for S in (0.,8.):
        for P in (1e-6,.01,.0999,.1,.1001,1.,10.,100.):
            out=np.empty(2)
            lib.sphere_test(P,S,a,c,out)
            for j in (0,1):
                integral,_=quad(lambda z:z*z*(z*z*P*P+a*S)**(.5-j),
                                0.,1.,epsabs=0.,epsrel=1e-12)
                ref=c*P**3*a**j*integral
                error=max(error,abs(out[j]/ref-1))
    if error>1e-11:
        raise ArithmeticError('Gas integral or derivative error')
    return error


def scan():
    runs={}
    for name,y,d in [('top',.5,12),('light',.03,90),('free',0.,90)]:
        runs[name]=run(y,d,.01)
        if y:
            runs[name+' half']=run(y,d,.005)
    return runs


def report(runs):
    control=json.loads((HERE/'thermal.json').read_text())['runs']['deep nine channels']
    free=runs['free']
    if (abs(control['stop']-free['stop'])>1.e-10 or
        abs(control['zero_crossing']-free['crossing']['x'])>1.e-10 or
        abs(control['final_daughters']-free['final']['gas'])>1.e-7 or
        abs(free['final']['reversible'])>1.e-9):
        raise ArithmeticError('Zero Yukawa control failed')
    for name in ('top','light'):
        a,b=runs[name],runs[name+' half']
        if (abs(a['stop']-b['stop'])>.002 or
            abs(a['crossing']['x']-b['crossing']['x'])>.002 or
            b['energy_error']>.6*a['energy_error']):
            raise ArithmeticError('Refinement failed for '+name)
    data=dict(input=dict(original_params=thermal.case['field']['params'],g2=.55,channels=9,
                         threshold=4.,H_end_GeV=thermal.row['H_end_GeV']),
              quadrature_error=gas_check(),runs=runs)
    (HERE/'screening.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    report(scan())
