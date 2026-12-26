"""Classical SU(2) backreaction and conditional thermalization tests. See thermal.md."""
import ctypes as ct
import json
import subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import cumulative_trapezoid
import lattice
import slope

HERE = Path(__file__).resolve().parent
SO = HERE/'thermal_su2.so'
C = HERE/'thermal_su2.c'
if not SO.exists() or SO.stat().st_mtime < C.stat().st_mtime:
    subprocess.run(['gcc','-std=c11','-O3','-march=native','-fno-math-errno','-fPIC','-shared',
                    str(C),'-lm','-o',str(SO)], check=True)
su2 = ct.CDLL(str(SO)).su2
su2.argtypes = [ct.c_int]*2+[ct.c_double]*7+[lattice.arr]*5
su2.restype = ct.c_int
case = json.loads((HERE/'repeat.json').read_text())['5.0']
lattice.OVERRIDE = row = case['run']


def use_history(xi):
    """Select saved expansion history without loading the distance-fit data."""
    global row
    if xi == 5:
        row = case['run']
    else:
        rows = json.loads((HERE/'weak.json').read_text())['settled']
        row = rows[str(float(xi))]['run']
    lattice.OVERRIDE = row
    lattice.background.cache_clear()
    lattice.modes.cache_clear()
    return row


def initial(n,L,cut,seed,g,xi=5.):
    f,v,vac,err = lattice.sample(xi,n,L,cut,seed,4)
    f,v = [np.ascontiguousarray(z[:,2:-2,2:-2,2:-2].transpose(1,2,3,0)) for z in (f,v)]
    def rho():
        return v[...,1:]*f[...,:1]-v[...,:1]*f[...,1:]-np.cross(v[...,1:],f[...,1:])
    # Remove the uniform gauge rotation. The divergence has no constant mode.
    rot=rho().sum(axis=(0,1,2))/np.sum(f*f)
    v[...,:1]+=np.sum(rot*f[...,1:],axis=-1,keepdims=True)
    v[...,1:]-=rot*f[...,:1]+np.cross(rot,f[...,1:])
    k=4*np.sin(np.fft.fftfreq(n)*np.pi)**2
    lap=k[:,None,None]+k[None,:,None]+k[None,None,:]
    lap[0,0,0]=np.inf
    phi=np.fft.ifftn(np.fft.fftn(rho(),axes=(0,1,2))/lap[...,None],axes=(0,1,2)).real
    w=np.zeros((n,n,n,3,4))
    for j in range(3):
        w[...,j,1:]=(.5*g*L/n)**2*(np.roll(phi,-1,axis=j)-phi)
    return f,v,w,vac


def test(n=48,L=32.,cut=3.6,seed=73,g=.55,dt=.02,end=2.8,channels=0.,threshold=1.1,details=False,
         xi=5.,mt=171.3,mh=125.2):
    _,bg,eta,inv=lattice.background()
    l0,b,q0=lattice.coupling(mh,mt)
    curl=6*xi-1
    steps=int(np.ceil(eta(end)/dt))
    t=np.linspace(0,eta(end),steps+1)
    x=inv(t)
    q,A=bg(x).T
    qx,Ax=bg(x,1).T
    scale=np.log(row['H_end_GeV']/(slope.GEV*q0))-x
    table=np.stack([curl*A,q*q,scale,curl*q*Ax,2*q*q*qx,-q],axis=1)
    f,v,w,vac=initial(n,L,cut,seed,g,xi)
    log=np.zeros((steps+1,10))
    width=channels*g**3/(96*np.pi)
    stop=su2(n,steps,L/n,t[1],g,width,threshold,l0,b,table,f,v,w,log)
    out=dict(n=n,L=L,cut=cut,seed=seed,g=g,channels=channels,threshold=threshold,dt=dt,end=end,vac=vac)
    if stop<0:
        raise ArithmeticError('allocation failure or nonfinite field')
    if stop:
        out.update(stop=float(x[stop-1]))
        log,t,x,q,table=[z[:stop] for z in (log,t,x,q,table)]
    ke,gr,pe,var,hi,power,el,mag,gauss,daughters=log.T
    energy=ke+gr+pe+el+mag+daughters-vac-el[0]
    hamiltonian=energy+.5*table[:,0]*var
    work=cumulative_trapezoid(power,t,initial=0.)
    defect=hamiltonian-hamiltonian[0]-work
    if not np.isfinite(log).all():
        raise ArithmeticError('nonfinite run')
    mu=np.sqrt(hi*hi+q*q)*np.exp(-x)*row['H_end_GeV']
    # With a light enough top the self-interaction never changes sign, and there is nothing to cross.
    zero=q0*slope.GEV*np.exp(-np.sqrt(-l0/b)) if l0<0 else np.inf
    out.update(initial_E=el[0],peak_scale_GeV=mu.max(),eta_final=t[-1],
               gauss=gauss.max(),energy_error=np.max(np.abs(defect))/np.max(abs(energy)),
               final_daughters=daughters[-1],final_electric=el[-1],final_magnetic=mag[-1])
    if np.max(mu)>=zero:
        j=np.argmax(mu>=zero)
        out.update(zero_crossing=x[j],tau_9=9*g**3/(96*np.pi)*np.trapezoid(np.sqrt(var[:j+1]),t[:j+1]))
    if not stop:
        out.update(energy=energy[-1])
    if not stop and end>=2.8:
        late=x>end-.3
        out.update(heat=energy[late].mean(),gauge=(el+mag)[late].mean())
    if details:
        out['trace']=[dict(x=x[i],energy=energy[i],electric=el[i],magnetic=mag[i],
                       kinetic=ke[i],gradient=gr[i],quartic=pe[i],rms_chi=np.sqrt(var[i]),
                       max_scale_GeV=mu[i],daughter=daughters[i])
                      for i in np.unique(np.r_[np.searchsorted(x,np.arange(.2,x[-1],.2)),len(x)-1])]
    print({k:round(float(v),8) for k,v in out.items() if k!='trace'},flush=True)
    return out


def task(params):
    return test(**params)


def scan():
    jobs={
        'reference':dict(details=True),
        'nine channels':dict(channels=9.,details=True),
        'seed 11':dict(seed=11),
        'seed 19':dict(seed=19),
        'half step':dict(dt=.01),
        'finer':dict(n=64),
        'smaller cutoff':dict(cut=3.2),
        'larger cutoff':dict(cut=4.2),
        'smaller g':dict(g=.50),
        'larger g':dict(g=.60),
        'half rate':dict(channels=4.5),
        'all channels':dict(channels=12.),
        'nine half step':dict(channels=9.,dt=.01),
        'extended':dict(n=24,L=16.,threshold=4.,dt=.005),
        'extended half step':dict(n=24,L=16.,threshold=4.,dt=.0025),
        'weak control':dict(g=1e-5,dt=.04,details=True),
    }
    with ProcessPoolExecutor(max_workers=2) as pool:
        return dict(zip(jobs,pool.map(task,jobs.values())))


def deep_scan():
    jobs={
        'deep reference':dict(dt=.01,threshold=4.,details=True),
        'selected 1083':dict(dt=.02,threshold=2.,seed=1083),
        'selected 1083 half step':dict(dt=.01,threshold=2.,seed=1083),
        'selected 1083 weak':dict(dt=.02,threshold=2.,seed=1083,g=1.e-5),
        'deep nine channels':dict(dt=.01,threshold=4.,channels=9.,details=True),
    }
    return {key:test(**params) for key,params in jobs.items()}


def rates(nine):
    # Dimensionless conformal time eta in H_end^-1. Late test is strictly
    # conditional on the saved scalar energy surviving as decoupled radiation.
    g = nine['g']
    alpha = g*g/(4*np.pi)
    Stefan = np.pi**2*106.75/30
    E,D = row['heat'],row['dark']
    fmin = (1+D/E)/(1+slope.LIMIT/slope.LEFTOVER)
    tau = -np.log1p(-fmin)
    a0 = np.exp(case['field']['params']['end'])
    ae = np.exp(row['fall'])
    he = row['H_end_GeV']/slope.GEV
    A = (he*ae)**2*E/3
    B = he*he*(E+D)/3
    dt = (ae**2-a0**2)/(np.sqrt(A+B*ae**2)+np.sqrt(A+B*a0**2))
    tau_late = alpha**2*(E/Stefan)**.25*dt
    # In the nine-channel test R is monotone, so the final value gives
    # an upper envelope for the heuristic alpha^2 T collision rate.
    R = nine['final_daughters']
    tau_early = alpha**2*(R/Stefan)**.25*nine['eta_final']
    # Maximum mass correction in a homogeneous free fermion gas. The
    # occupation integral is largest for all available low momenta filled.
    light = .03**2/2*np.sqrt(90*R/(2*np.pi**2))
    top = .5**2/2*np.sqrt(12*R/(2*np.pi**2))
    bg = lattice.background()[1]
    curv = abs(29*bg(nine['stop'])[1])
    return dict(visible_fraction=fmin,required_depth=tau,eta_late=dt,
                late_depth_scale=tau_late,late_minimum_multiplier=tau/tau_late,
                early_depth_scale=tau_early,light_pauli_ceiling=light,
                top_pauli_ceiling=top,curvature_mass_abs=curv,
                one_loop_g=(1/.64779**2+19/(48*np.pi**2)*np.log(row['H_end_GeV']/171.3))**(-.5))


def report(runs):
    l0,b,q0=lattice.coupling(125.2,171.3)
    zero=q0*slope.GEV*np.exp(-np.sqrt(-l0/b))
    inp={k:row[k] for k in ['M2','g','H_end_GeV','dark','heat','fall']}
    inp['params']=case['field']['params']
    result=dict(input=inp,zero_GeV=zero,runs=runs,rates=rates(runs['nine channels']))
    for name,r in runs.items():
        if r['gauss']>1e-9 or r['energy_error']>.02:
            raise ArithmeticError('Constraint or energy error in '+name)
        if 'stop' in r and (r['peak_scale_GeV'] < zero*r['threshold'] or 'heat' in r):
            raise ArithmeticError('Stop test failed in '+name)
    weak = runs['weak control']
    if 'stop' in weak or abs(weak['heat']/case['field']['heat']-1)>.01:
        raise ArithmeticError('Failed to recover the nearly uncoupled trajectory')
    for name,other in [('reference','half step'),('reference','finer'),
                       ('nine channels','nine half step'),('extended','extended half step'),
                       ('selected 1083','selected 1083 half step')]:
        r,s=runs[name],runs[other]
        if abs(r['zero_crossing']-s['zero_crossing'])>.01 or abs(r['stop']-s['stop'])>.01:
            raise ArithmeticError('Crossing changes under refinement in '+name)
    for name,other in [('reference','half step'),('nine channels','nine half step'),
                       ('extended','extended half step')]:
        if runs[other]['energy_error'] > .5*runs[name]['energy_error']:
            raise ArithmeticError('Work balance did not converge in '+name)
    file=HERE/'thermal.json'
    file.with_suffix('.tmp').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
    file.with_suffix('.tmp').replace(file)


if __name__=='__main__':
    report({**scan(),**deep_scan()})
