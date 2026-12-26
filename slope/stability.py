"""Classical stability of the four-component trial on the fixed Union3 history.

Use OPENBLAS_NUM_THREADS=1 python3 slope/stability.py. See stability.md.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import lattice
from slope import GEV, LEFTOVER

HERE = Path(__file__).resolve().parent
BASE = json.loads((HERE/'repeat.json').read_text())['5.0']
ROW = BASE['run']
HEND = ROW['H_end_GeV']
lattice.OVERRIDE = ROW
lattice.background.cache_clear()
lattice.modes.cache_clear()


@lru_cache(None)
def history(dt, end):
    # Reproduce the time grid of lattice.simulate through x=end.
    _, bg, eta, inv = lattice.background()
    t = np.linspace(0.,eta(end),int(np.ceil(eta(end)/dt))+1)
    x = inv(t)
    q,A = bg(x).T
    qx,Ax = bg(x,1).T
    return t, x, q, A, qx, Ax


def simulate(**params):
    p = {**BASE['field']['params'],**params}
    scale = p.pop('scale',1.)
    until = p.pop('until',p['end'])
    n, L, nc, xi = (p[k] for k in ('n','L','nc','xi'))
    t,x,q,A,qx,Ax = history(p['dt'], p['end'])
    l0,b,q0 = lattice.coupling(p['mh'],p['mt'])
    z = np.log(scale*HEND/(GEV*q0))-x
    table = np.stack([(6*xi-1)*A,q*q,z,(6*xi-1)*q*Ax,2*q*q*qx,-q],axis=1)
    f,v,vac,err = lattice.sample(xi,n,L,p['cut'],p['seed'],nc)
    if 'lowpass' in p:
        # Remove the ultraviolet part after sampling to keep the same
        # random phases on all overlapping modes. Do not report heat.
        k = 2*np.pi*np.fft.fftfreq(n,d=L/n)
        mask = k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2 > p['lowpass']**2
        for arr in (f,v):
            for c in arr:
                site = c[2:-2,2:-2,2:-2]
                spec = np.fft.fftn(site)
                spec[mask] = 0.
                site[:] = np.fft.ifftn(spec).real
    size = min(len(x),np.searchsorted(x,until)+1)
    log = np.zeros((size,6))
    stopped = lattice.evolve(n,nc,size-1,L/n,t[1],table,l0,b,f,v,log)
    last = stopped-1 if stopped else size
    x = x[:last]
    if not len(x) or not np.isfinite(log[:last]).all():
        raise RuntimeError('Invalid field history')
    kin,grad,pot,var,hi,power = log[:last].T
    h = HEND*np.exp(-x)*hi
    h2 = (HEND*np.exp(-x)*q[:last])**2
    mu = scale*np.sqrt(h*h+h2)
    # First zero encountered on the low-mu side of the fitted minimum.
    zero = q0*GEV*np.exp(-np.sqrt(-l0/b))
    arg = np.argmax(h)
    result = dict(params=params,seed=p['seed'],stopped=bool(stopped),
                  last_x=float(x[-1]),peak_GeV=float(h[arg]),peak_x=float(x[arg]),
                  max_mu_over_zero=float(mu.max()/zero),wronskian=err)
    if stopped:
        if not np.isfinite(f).all() or hi[-1] < 100:
            raise RuntimeError('Stop without resolved growth')
        result['stop_x'] = float(history(p['dt'],p['end'])[1][last])
    elif size==len(t) and "lowpass" not in p:
        E = kin+grad+pot-vac
        mean = float(np.mean(E[x>p['end']-.3]))
        result.update(heat=mean,delta_neff=LEFTOVER*ROW['dark']/mean)
    if p.get("probe"):
        # The kernel leaves the full field intact on the stop slice.
        # Velocities may be on different half steps there, and are not used.
        current = float(history(p['dt'],p['end'])[1][stopped-1 if stopped else size-1])
        physical = HEND*np.exp(-current)*np.linalg.norm(f[:,2:-2,2:-2,2:-2],axis=0)
        if not stopped and not np.isclose(physical.max(),h[-1],rtol=1e-12):
            raise ArithmeticError('Diagnostic slice mismatch')
        if stopped and physical.max() < 999.*HEND*np.exp(-current):
            raise ArithmeticError('Did not actually reach amplitude stop')
        above = physical**2 + (HEND*q[stopped-1 if stopped else size-1]*np.exp(-current))**2 > zero**2
        thresholds = {}
        for level in (150,200,300,500):
            indices = np.flatnonzero(hi >= level)
            if len(indices):
                thresholds[str(level)] = float(x[indices[0]])
        result.update(probe_x=current,probe_peak_GeV=float(physical.max()),
                      cells_above_zero=int(above.sum()),volume_above_zero=float(above.sum()*(L/n)**3),
                      crossed=thresholds)
    return result


def task(job):
    name,p = job
    result = simulate(**p)
    print(name,result.get('stop_x'),result['peak_GeV']/1e13,result.get('heat'),flush=True)
    return name,result


def screen():
    # Each sample reaches the first full time step at or after x=2.1 unless
    # the original stop condition is triggered sooner. Use the original time
    # step, including the tiny adjustment to land at the nominal endpoint.
    choices = [('seed '+str(i),dict(seed=i)) for i in range(96)]
    choices += [('larger '+str(i),dict(seed=i,n=96,L=64.)) for i in (73,11,19)]
    for key, values in [('mt',[171.29,171.305,171.31,171.32]),
                        ('mh',[125.18,125.22]),('scale',[.5,1.1,1.25,2.])]:
        choices += [(f'{key} {v} {i}',{key:v,'seed':i}) for v in values for i in (73,11,19)]
    return [(k,dict(p,until=2.1)) for k,p in choices]


@lru_cache(None)
def crest(x):
    """Small-field barrier for the instantaneous physical potential on the reference history.

    y = h²/H_end², c = H²/H_end². The derivative V'(h)/h in units of H_end²
    is 6 xi A exp(-2x) + F(y). Find the unique maximum of F below the first
    quartic zero, then the descending root if it exists.
    """
    _,bg,_,_=lattice.background()
    q,A = bg(x)
    c = (q*np.exp(-x))**2
    p = BASE['field']['params']
    l0,b,q0 = lattice.coupling(p['mh'],p['mt'])
    z = np.log(HEND/(GEV*q0))
    lhs = 6*p['xi']*A*np.exp(-2*x)
    y0 = np.exp(2*(-np.sqrt(-l0/b)-z))-c

    def f(y):
        L = z+.5*np.log(y+c)
        r = y/(y+c)
        return lhs + y*(l0+b*(L*L+.5*L*r))

    def derivative(y):
        L = z+.5*np.log(y+c)
        r = y/(y+c)
        return l0+b*(L*L+2*L*r+(.25-.5*L)*r*r)

    if y0<=0 or np.sqrt(-l0/b)<=.75 or derivative(0.)<=0 or derivative(y0)>=0:
        raise ArithmeticError('No bracket for maximum')
    middle = brentq(derivative,0.,y0)
    maximum = f(middle)
    barrier = None
    if maximum>0 and f(y0)<0:
        barrier = float(np.sqrt(brentq(f,middle,y0))*HEND)
    return dict(max_force=float(maximum),crest_GeV=barrier,
                tangent_GeV=float(np.sqrt(middle)*HEND))


def landmarks():
    def endpoints(dx):
        xs = np.arange(0.,2.80001,dx)
        values = np.array([crest(float(x))['max_force'] for x in xs])
        indices = np.flatnonzero(np.diff(values<0))
        if len(indices)!=2:
            raise ArithmeticError('Missing barrier change')
        return [brentq(lambda x:crest(x)['max_force'],xs[j],xs[j+1]) for j in indices]

    a,b = endpoints(.01)
    if not np.allclose((a,b),endpoints(.005),rtol=0.,atol=1e-10):
        raise ArithmeticError('Time grid mismatch')
    l0,beta,q0 = lattice.coupling(125.2,171.3)
    return dict(lost=a,returned=b,
                tangent_GeV=crest(b)['tangent_GeV'],
                quartic_zero_GeV=float(q0*GEV*np.exp(-np.sqrt(-l0/beta))),
                late_crest_GeV=float(q0*GEV*np.exp(-.25-np.sqrt(.0625-l0/beta))))


def compare_peak(r):
    """Compare a sampled maximum with the barrier at that same time only."""
    if r['stopped']:
        return
    cap = crest(r['peak_x'])['crest_GeV']
    if cap is not None:
        r['peak_over_crest'] = r['peak_GeV']/cap


@lru_cache(None)
def transfer():
    """A cheap *linear* scoring rule to prioritize independent fresh seeds.

    Use the same Gaussian FFT draws, time-zero vacuum and lattice dispersion.
    Evolve the fluctuation equation without quartic terms up to x=1.4.
    Keep 0 < k <= 2.1. This is used solely for ranking candidate realizations.
    """
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline

    _,bg,_,_=lattice.background()
    inp = BASE['field']['params']
    n,L,xi,cut = [inp[key] for key in ('n','L','xi','cut')]
    m = 2*int(np.floor(cut*L/(2*np.pi)))+1
    k = np.linspace(.18,2.12,401)
    f = 6*xi-1
    def rhs(x,y):
        q,A = bg(x)
        u,v = y.reshape(2,2,-1)
        return np.array([v/q,-(k*k+f*A)*u/q]).ravel()

    amp,corr = lattice.modes(xi,.95*2*np.pi/L,cut+.01)[0](k).T
    y = np.array([[amp,np.zeros_like(k)],[corr,.5/amp]])
    sol = solve_ivp(rhs,(0.,1.4),y.ravel(),t_eval=[1.4],method='DOP853',rtol=2e-10,atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    j = np.rint(np.fft.fftfreq(m)*m).astype(int)
    J = np.meshgrid(j,j,j,indexing='ij')
    d = 4*np.sin(j*np.pi/n)**2*(1+np.sin(j*np.pi/n)**2/3)/(L/n)**2
    k2 = (2*np.pi/L)**2*sum(v*v for v in J)
    keep = (k2>0)&(k2<=2.1**2)
    freq = np.sqrt((d[:,None,None]+d[None,:,None]+d[None,None,:])[keep])
    weights = CubicSpline(k,sol.y[:,0].reshape(2,2,-1)[0],axis=1)(freq)
    return m, L, keep, tuple(a[keep] for a in J), weights, k2[keep]


def score(i):
    """Largest radial linear amplitude smoothed on one comoving length unit."""
    from scipy.fft import fftn, ifftn
    m,L,keep,coords,weights,k2 = transfer()
    rng = np.random.default_rng(i)
    r = np.zeros((24,24,24))
    grid = np.zeros_like(r,dtype=complex)
    for _ in range(4):
        a,b = (fftn(rng.normal(size=(m,m,m)),norm='ortho',workers=1)[keep] for _ in range(2))
        grid[coords] = (a*weights[0]+b*weights[1])*np.exp(-.5*k2)
        r += ifftn(grid,norm='forward',workers=1).real**2
    return float(np.sqrt(r.max())/L**1.5)


def rank(scores):
    return sorted(range(96,len(scores)),key=lambda seed:-scores[seed])[:8]


def long_runs(results,chosen):
    seeds = sorted(range(96),key=lambda j:-results[f'seed {j}']['peak_GeV'])[:3]
    jobs = [('ranked '+str(i), dict(seed=i)) for i in chosen]
    jobs += [('reference',dict(seed=73)),('half step',dict(seed=73,dt=.02)),
             ('reference finer',dict(seed=73,n=64)),
             ('top change finer',dict(mt=171.31,n=64,dt=.02)),
             ('Higgs change finer',dict(mh=125.18,n=64,dt=.02)),
             ('scale change finer',dict(scale=1.25,n=64,dt=.02))]
    jobs += [('high '+str(i),dict(seed=i)) for i in seeds]
    jobs += [('highest finer',dict(seed=seeds[0],n=64)),
             ('highest half step',dict(seed=seeds[0],dt=.02))]
    return jobs


def challenges(tail, chosen):
    failures = [i for i in chosen if tail['ranked '+str(i)]['stopped']]
    if not failures:
        return []
    first = failures[0]
    jobs = [('repeat '+str(i),dict(seed=i,n=64,dt=.02,probe=True,until=2.1)) for i in failures]
    for n,dt in [(48,.04),(64,.02),(80,.01)]:
        p = dict(seed=first,n=n,dt=dt,probe=True)
        jobs += [('slice '+str(n),dict(p,until=1.68))]
        if n!=64:
            jobs += [('repeat fine '+str(n),dict(p,until=2.1))]
    jobs += [('lowpass '+str(i),dict(seed=i,n=64,dt=.02,probe=True,until=2.1,lowpass=3.2))
             for i in failures]
    return jobs


def report(initial,scores,tail,probes):
    chosen = rank(scores)
    stages = [(initial,screen()),(tail,long_runs(initial,chosen)),(probes,challenges(tail,chosen))]
    for results,jobs in stages:
        if {k:v['params'] for k,v in results.items()} != dict(jobs):
            raise ValueError('Campaign parameters differ')
        for v in results.values():
            if v['wronskian']>1e-5 or (not v['stopped'] and v['last_x']+1.e-8<v['params'].get('until',2.8)):
                raise ArithmeticError('Bad initialization or incomplete integration')
    ref = tail['reference']
    if any(not np.isclose(ref[k], BASE['field'][k],rtol=1.e-8) for k in ('heat','peak_GeV','delta_neff')):
        raise ArithmeticError('Reference run mismatch')
    if abs(tail['reference finer']['heat']/ref['heat']-1)>.01 or abs(tail['half step']['heat']/ref['heat']-1)>.01:
        raise ArithmeticError('Reference heat changed by more than 1 percent')
    ordinary = [initial[f'seed {i}'] for i in range(96)]
    for v in ordinary:
        compare_peak(v)
    for v in tail.values():
        if not any(k in v['params'] for k in ('mt','mh','scale')):
            compare_peak(v)
    failed = [i for i in chosen if tail['ranked '+str(i)]['stopped']]
    summary = dict(screen_stops=sum(v['stopped'] for v in ordinary),
                   screen_peaks_after_return=sum('peak_over_crest' in v for v in ordinary),
                   screen_peaks_over_crest=sum(v.get('peak_over_crest',0)>1 for v in ordinary),
                   screen_above_zero=sum(v['max_mu_over_zero']>1 for v in ordinary),
                   score_range=[96,len(scores)-1],
                   ranked_seeds=chosen,scores=[scores[i] for i in chosen],ranked_stops=failed,
                   repeated_stops=[i for i in failed if probes['repeat '+str(i)]['stopped']],
                   lowpass_stops=[i for i in failed if probes['lowpass '+str(i)]['stopped']])
    return dict(params=BASE['field']['params'],background={k:ROW[k] for k in ('g','M2','bump','H_end_GeV','dark')},
                barrier=landmarks(),summary=summary,screen=initial,late=tail,probes=probes)


if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        initial = dict(pool.map(task,screen()))
        scores = list(pool.map(score,range(2048),chunksize=8))
        chosen = rank(scores)
        tail = dict(pool.map(task,long_runs(initial,chosen)))
        probes = dict(pool.map(task,challenges(tail,chosen)))
    result = report(initial,scores,tail,probes)
    path = HERE/'stability.json'
    path.with_suffix('.tmp').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
    path.with_suffix('.tmp').replace(path)
