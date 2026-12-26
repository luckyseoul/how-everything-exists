"""Classical spectator-field tests on the matched background. See lattice.md."""
import ctypes as ct
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import CubicSpline

import radiation
import slope

HERE = Path(__file__).resolve().parent
OVERRIDE = None
SO = HERE/'grid_kernel.so'
if not SO.exists() or SO.stat().st_mtime < (HERE/'lattice.c').stat().st_mtime:
    subprocess.run(['gcc','-std=c11','-O3','-march=native','-fno-math-errno','-fPIC','-shared',
                    str(HERE/'lattice.c'),'-lm','-o',str(SO)], check=True)
evolve = ct.CDLL(str(SO)).evolve
arr = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
evolve.argtypes = [ct.c_int]*3+[ct.c_double]*2+[arr]+[ct.c_double]*2+[arr]*3
evolve.restype = ct.c_int


def coupling(mh, mt):
    """Three-loop fit in Laverda & Rubio 2402.06000, (5.1) to (5.4), masses in GeV."""
    dh, dt = mh-126.13, mt-171.5
    return .003297*(dh-2*dt), .00002292-1.12524e-6*(dh-1.75912*dt), .3*np.exp(.5*dh-.03*dt)


@lru_cache(None)
def background():
    row = OVERRIDE or json.loads((HERE/'slope.json').read_text())['runs']['just enough heating']
    x, q, mass, _ = radiation.background(row)
    j = np.searchsorted(x, 0.)
    # x=ln(a/a_end), q=aH/(a_end H_end). eta starts at the end of inflation.
    eta = cumulative_trapezoid(1/q[j:], x[j:], initial=0.)
    return row, CubicSpline(x, np.stack([q, mass], axis=-1)), CubicSpline(x[j:],eta), CubicSpline(eta,x[j:])


@lru_cache(None)
def modes(xi, kmin, kmax):
    """Covariance of the linear Gaussian vacuum at x=0 on a dense frequency grid."""
    _, bg, _, _ = background()
    k = np.linspace(kmin,kmax,401)
    f = 6*xi-1
    x0 = -7.
    q, A = bg(x0)
    omega = np.sqrt(k*k+f*A)
    u = 1/np.sqrt(2*omega)
    v = u*(-1j*omega-.25*f*q*bg(x0,1)[1]/omega**2)

    def rhs(x,y):
        q, A = bg(x)
        u, v = y.reshape(2,-1)
        return np.r_[v/q,-(k*k+f*A)*u/q]

    sol = solve_ivp(rhs,(x0,0.),np.r_[u,v],method='DOP853',rtol=3e-9,atol=1e-11,t_eval=[0.])
    if not sol.success:
        raise RuntimeError(sol.message)
    u,v = sol.y[:,0].reshape(2,-1)
    err = np.max(abs(2*np.imag(u*v.conj())-1))
    if err > 1.e-5:
        raise ArithmeticError('Wronskian drift')
    # Remove the irrelevant overall phase before interpolation.
    return CubicSpline(k, np.stack([abs(u), (v*u.conj()).real/abs(u)],axis=1)), float(err)


def sample(xi,n,L,cut,seed,nc):
    # A fixed source cube preserves the same continuum draws on mesh refinement.
    rng = np.random.default_rng(seed)
    r = int(np.floor(cut*L/(2*np.pi)))
    if r*2 >= n or r<1:
        raise ValueError('Initial spectrum outside lattice')
    m = 2*r+1
    j = np.rint(np.fft.fftfreq(m)*m).astype(int)
    jx,jy,jz = np.meshgrid(j,j,j,indexing='ij')
    k2 = (2*np.pi/L)**2*(jx*jx+jy*jy+jz*jz)
    keep = (k2>0)&(k2<=cut*cut)
    coords = tuple(z[keep] for z in (jx,jy,jz))
    u2 = np.sin(j*np.pi/n)**2
    d = 4*u2*(1+u2/3)/(L/n)**2
    k = np.sqrt((d[:,None,None]+d[None,:,None]+d[None,None,:])[keep])
    fun, err = modes(xi, .95*2*np.pi/L, cut+.01)
    amp, corr = fun(k).T
    out = np.zeros((2,nc,n+4,n+4,n+4))
    vacuum = 0.
    for c in range(nc):
        a,b = (np.fft.fftn(rng.normal(size=(m,m,m)),norm='ortho')[keep] for _ in range(2))
        # Subtract a matched free realization in the final comoving energy.
        vacuum += np.sum(k*(abs(a)**2+abs(b)**2))/(4*L**3)
        for i,spec in enumerate([a*amp, a*corr+b/(2*amp)]):
            grid = np.zeros((n,n,n),complex)
            grid[coords] = spec
            out[i,c,2:-2,2:-2,2:-2] = np.fft.ifftn(grid, norm='forward').real/L**1.5
    return out[0], out[1], float(vacuum), err


def simulate(xi=8., mt=171.1, mh=125.2, n=48, L=32., cut=3.6, seed=73, nc=1,
             dt=.04, end=2.8, fixed=None):
    row,bg,eta,inv = background()
    params = dict(xi=xi,mt=mt,mh=mh,n=n,L=L,cut=cut,seed=seed,nc=nc,dt=dt,end=end,fixed=fixed)
    l0,b,q0 = coupling(mh,mt) if fixed is None else (fixed,0.,1.)
    steps = int(np.ceil(eta(end)/dt))
    t = np.linspace(0,eta(end),steps+1)
    x = inv(t)
    q,A = bg(x).T
    qx,Ax = bg(x,1).T
    scale = np.log(row['H_end_GeV']/(slope.GEV*q0))-x
    table = np.stack([(6*xi-1)*A,q*q,scale,(6*xi-1)*q*Ax,2*q*q*qx,-q],axis=1)
    f,v,vac,err = sample(xi,n,L,cut,seed,nc)
    log = np.zeros((steps+1,6))
    stop = evolve(n,nc,steps,L/n,t[1],table,l0,b,f,v,log)
    result = dict(params=params, vacuum=vac, wronskian=err, stopped=bool(stop),
                  unstable_band_max=float(np.sqrt(max(0.,-table[:,0].min()))))
    if stop:
        result.update(stop_at=float(x[stop-1]))
        return result
    ke,gr,pe,var,hi,power = log.T
    energy = ke+gr+pe-vac
    hamiltonian = energy+.5*table[:,0]*var
    work = cumulative_trapezoid(power,t,initial=0.)
    defect = hamiltonian-hamiltonian[0]-work
    heat = np.mean(energy[x>end-.3])
    correction = .5*(6*xi-1)*(q*np.gradient(var,t,edge_order=2)-q*q*var)
    result.update(nonminimal_late=float(np.mean(correction[x>end-.3])),
                  nonminimal_previous=float(np.mean(correction[(x>end-.6)&(x<=end-.3)])))
    peak = np.max(hi*np.exp(-x))*row['H_end_GeV']
    if not np.isfinite(energy).all():
        raise ArithmeticError('nonfinite energy')
    result.update(heat=float(heat),delta_neff=float(slope.LEFTOVER*row['dark']/heat) if heat>0 and xi!=1/6 else None,
                  endpoint=float(energy[-1]),peak_GeV=float(peak),
                  previous=float(np.mean(energy[(x>end-.6)&(x<=end-.3)])),
                  balance_error=float(np.max(abs(defect))/max(abs(heat),1.)),
                  late_mass_fraction=float(abs((hamiltonian[-1]-energy[-1])/max(abs(heat),1.))))
    return result


def task(job):
    r = simulate(**job)
    print(job, {k:round(r[k],5) for k in ['heat','delta_neff','previous','balance_error','stop_at']
                if r.get(k) is not None},flush=True)
    return r


def sweep():
    jobs = {
        'reference':{}, 'second seed':dict(seed=11), 'third seed':dict(seed=19),
        'fourth seed':dict(seed=37), 'fifth seed':dict(seed=97),
        'finer':dict(n=64), 'finest':dict(n=80), 'larger box':dict(n=96,L=64.),
        'half step':dict(dt=.02), 'lower cutoff':dict(cut=3.5), 'higher cutoff':dict(cut=4.2),
        'four fields':dict(nc=4), 'four fields finer':dict(nc=4,n=64), 'four fields second seed':dict(nc=4,seed=11), 'later':dict(end=3.1),
        'xi 2':dict(xi=2.), 'xi 6.5':dict(xi=6.5), 'fixed quartic':dict(fixed=.01),
        'mt 171.0':dict(mt=171.), 'mt 171.2':dict(mt=171.2), 'mt 171.3':dict(mt=171.3),
        'mt 172.5':dict(mt=172.5), 'mt 171.3 finer':dict(mt=171.3,n=64,dt=.02),
        'mt 171.3 higher Higgs':dict(mt=171.3,mh=125.5),
        'free conformal':dict(xi=1/6,fixed=0.),
    }
    with ProcessPoolExecutor(max_workers=5) as pool:
        return dict(zip(jobs,pool.map(task,jobs.values())))


def refit(cases):
    global OVERRIDE
    best = next(r for r in map(json.loads,(HERE.parent/'fits/results.jsonl').read_text().splitlines())
                if (r['sn'],r['model']) == ('DES-Dovekie','fading curved'))
    h, _, wbc, ok, lam = best['x']
    heat = cases['reference']['heat']
    dark = background()[0]['dark']
    for i in range(4):
        fitted = slope.solve(lam,ok,h,wbc,heat,dark)
        OVERRIDE = fitted
        background.cache_clear()
        modes.cache_clear()
        result = task(cases['reference']['params'])
        if result['stopped']:
            raise ArithmeticError('Refitted field reached stop')
        change = abs(result['heat']/heat-1)
        if change < .001:
            return dict(run=fitted, lattice=result, mismatch=change, iterations=i+1)
        heat, dark = result['heat'],fitted['dark']
    raise ArithmeticError('Heating did not settle')


if __name__ == '__main__':
    row = background()[0]
    cases = sweep()
    result = dict(background={k:row[k] for k in ['M2','g','bump','H_end_GeV','dark']}, cases=cases)
    result['matched'] = refit(cases)
    file = HERE/'lattice.json'
    file.with_suffix('.tmp').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
    file.with_suffix('.tmp').replace(file)
