"""One hard weak channel at the measured light-particle spectrum. See hard_rate.md."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit, logit, roots_legendre
from scipy.stats import qmc

import slope

HERE = Path(__file__).resolve().parent
ROW = json.loads((HERE/'weak.json').read_text())['settled']['4.5']['run']
G = .55
K = 1/(2*np.pi**2)
POWER, BATCHES = 17, 8


def clock(x0, rate):
    """Hold the conformal rate fixed on the saved kinetic + radiation history."""
    h = ROW['H_end_GeV']/slope.GEV
    heat = ROW['heat']
    a0, ae = np.exp([x0,ROW['fall']])
    A = h*h*ae*ae*heat/3
    B = h*h*(heat+ROW['dark'])/3

    def q(a):
        return np.sqrt(A+B*a*a)/(a*a)

    def elapsed(a):
        return (a*a-a0*a0)/(q(a)*a*a+q(a0)*a0*a0)

    duration = elapsed(ae)
    out = dict(per_H_start=rate/q(a0), per_H_equal=rate/q(ae),
               depth_to_equal=rate*duration)
    if out['depth_to_equal']>1:
        a = brentq(lambda z: rate*elapsed(z)-1, a0, ae)
        # Temperature if all of the reference heat were a hot SM plasma.
        T = (30*heat/(np.pi**2*slope.GHI))**.25*ROW['H_end_GeV']/a
        out.update(x_one=np.log(a), equivalent_GeV=T)
        if rate<q(a0):
            out['x_rate_H'] = np.log(brentq(lambda z: q(z)-rate,a0,ae))
    return out


def thermal_shape(n,e):
    """Equilibrium under number-conserving scattering of four equal populations."""
    def moment(alpha,j):
        return K*quad(lambda x: x**j*expit(alpha-x),0.,np.inf,epsabs=2.e-12)[0]
    def temp(alpha):
        return (n/moment(alpha,2))**(1/3)
    a = brentq(lambda u: moment(u,3)*temp(u)**4-e,-12.,30.)
    return a,temp(a)


class Gas:
    """Piecewise constant f, identical for the four light helicity states."""
    def __init__(self, state):
        source = state['light']
        f = self.f = np.array(source['f'])
        dp = self.dp = source['dp']
        if source['states']!=36 or source['weight']!='shell' or min(f)<0 or max(f)>1 or f[-1]!=0:
            raise ValueError('Check the light-particle quadrature')
        edges = self.edges = np.arange(len(f)+1)*dp
        mass = K*np.diff(edges**3)/3*f
        self.n = mass.sum()
        self.e = K*np.dot(np.diff(edges**4),f)/4
        if abs(36*self.n/source['number']-1)>1.e-9 or abs(36*self.e/source['E0']-1)>.001:
            raise ArithmeticError('Number or shell energy mismatch')
        self.inv_p = K*np.dot(np.diff(edges**2),f)/(2*self.n)
        self.debye2 = .5*G**2*36*self.n*self.inv_p
        self.cdf = np.r_[0.,np.cumsum(mass)]
        self.cdf /= self.cdf[-1]
        self.alpha,self.T = thermal_shape(self.n,self.e)
        # Split each interval at the crossing for an accurate energy distance.
        left,right = edges[:-1],edges[1:]
        switch = np.clip(self.T*(self.alpha-logit(f)),left,right)
        nodes,weights = roots_legendre(12)
        area = 0.
        for a,b in ((left,switch),(switch,right)):
            p = a[:,None]+.5*(nodes+1)*(b-a)[:,None]
            area += np.dot(b-a,(p**3*abs(f[:,None]-self.fd(p)))@weights)/2
        self.distance = K*area/(2*self.e)
        if self.fd(edges[-1])>1.e-15:
            raise ArithmeticError('Extend the tail of the comparison spectrum')

    def fd(self,p):
        return expit(self.alpha-p/self.T)

    def occupation(self,p):
        return self.f[np.minimum((p/self.dp).astype(int),len(self.f)-1)]

    def sample(self,u):
        j = np.searchsorted(self.cdf,u,side='right')-1
        a = (u-self.cdf[j])/(self.cdf[j+1]-self.cdf[j])
        return np.cbrt(self.edges[j]**3+a*np.diff(self.edges**3)[j])


def scatter(gas, points, variants):
    """nu_mu e_L -> mu_L nu_e. The incoming measure already includes f1*f2."""
    u,v,b,c,d = points.T
    p,k = gas.sample(u),gas.sample(v)
    flux = 2*b
    s = 2*p*k*flux
    z = .25+.5*c                         # -t/s in [1/4,3/4]
    a = .5*(p+k+(p-k)*(1-2*z))
    a += np.sqrt(2*p*k*(2-flux)*z*(1-z))*np.cos(2*np.pi*d)
    r = p+k-a
    if min(a.min(),r.min())<0:
        raise ArithmeticError('Unphysical outgoing energy')
    # With identical distributions, swapping initial and final states
    # gives the inverse contribution to the derivative of the common shape.
    block = (1-gas.occupation(a))*(1-gas.occupation(r))

    def signed(q):
        return q*np.sign(gas.occupation(q)-gas.fd(q))

    delta = signed(a)+signed(r)-signed(p)-signed(k)
    # Phase space is unchanged by reversal. Check detailed balance on the
    # comparison FD gas and the angle integral in the massless, unblocked limit.
    f1,f2,f3,f4 = map(gas.fd,(p,k,a,r))
    balance = f1*f2*(1-f3)*(1-f4)-f3*f4*(1-f1)*(1-f2)
    if np.max(abs(balance))>1.e-13:
        raise ArithmeticError('Detailed balance')
    numerator = gas.n*flux*.5*G**4*s/(16*np.pi)
    rows = []
    for w2,cut in variants.values():
        keep = s*np.minimum(z,1-z)>=cut*gas.debye2
        raw = numerator*keep/(w2+s*z)**2
        rate = raw*block
        change = -gas.n/(4*gas.e)*rate*delta
        rows.append([[x.mean(),x[:len(x)//4].mean()] for x in (raw,rate,change)])
    return np.array(rows)


def run(state):
    n = state['n']
    records = json.loads((HERE/('plasma.json' if n==48 else 'later_pairs.json')).read_text())
    ref, = [r for r in records if r['n']==n and r['xi']==4.5 and r['dt']==.02 and
            r['seed']==73 and r['response']==1. and r['end']==state['x']]
    gas = Gas(state)
    w2 = ref['W_mass2']
    final = ref['final']['W_mass2']
    if (abs(.25*G*G*state['S']-final)>1.e-8 or
            abs(gas.debye2/ref['final']['debye2']-1)>.001):
        raise ArithmeticError('Higgs amplitude or screening scale mismatch')
    # W masses are conformal. The cutoff applies to both spacelike invariants.
    variants = dict(mean=(w2,4),last=(final,4),unbroken=(0.,4),
                    high_field=(ref['highest']['W_mass2'],4),
                    high_tight=(ref['highest']['W_mass2'],9),
                    looser=(w2,1),tighter=(w2,9),check=(0.,0))
    samples = []
    for seed in range(BATCHES):
        # Use the open-interval midpoint of each 30-bit Sobol cell.
        u = qmc.Sobol(5,scramble=True,seed=4870+seed,bits=30).random_base2(POWER)+2.**-31
        samples.append(scatter(gas,u,variants))
    samples = np.array(samples)
    avg = samples.mean(axis=0)
    err = samples.std(axis=0,ddof=1)/np.sqrt(BATCHES)
    exact = gas.n*G**4/(32*np.pi)*gas.inv_p**2*(4-4/3)
    test = abs(avg[-1,0,0]/exact-1)
    if test>.01:
        raise ArithmeticError('Massless hard cross section',test)
    results = {}
    for i,(label,(mass,cut)) in enumerate(variants.items()):
        if label=='check':
            continue
        raw,rate,drift = avg[i,:,0]
        if not (0<rate<=raw):
            raise ArithmeticError('Final-state exclusion')
        results[label] = dict(W_mass2=mass,cut=cut,raw=raw,rate=rate,
                              rate_SE=err[i,1,0],smaller_sample_rate=avg[i,1,1],
                              blocking_ratio=rate/raw,minus_D_prime=drift,
                              drift_SE=err[i,2,0],**clock(state['x'],rate))
    return dict(n=n,L=state['L'],x=state['x'],debye2=gas.debye2,number=gas.n,
                energy=gas.e,T_kinetic=gas.T,mu_over_T=gas.alpha,D=gas.distance,
                analytic_error=test,runs=results)



def kernel(p, w, w2, transfer, order):
    """Rate matrix per total momentum index h=i+j=k+l. Azimuth integrated exactly."""
    n = len(p)
    dp = 2*p[0]
    out = np.zeros((2*n-1,n,n))
    points,weights = roots_legendre(order)
    u,v = (points+1)/2,weights/2
    for h in range(2*n-1):
        idx = np.arange(max(0,h+1-n),min(h+1,n))
        # Integrate only where both spacelike transfers clear the cut.
        i,j = idx[:,None,None],h-idx[:,None,None]
        P,Q = p[i],p[j]
        low = np.minimum(1.,transfer/(2*P*Q))
        b = low+(1-low)*u[:,None]
        s = 4*P*Q*b
        z0 = np.clip(transfer/s,.25,.5)
        z = z0+(1-2*z0)*u
        angular = (1-low)*(1-2*z0)*v[:,None]*v*2*b*G**4*s/(16*np.pi*(w2+s*z)**2)
        a = P-(P-Q)*z
        width = np.sqrt(4*P*Q*(1-b)*z*(1-z))
        width[width==0.] = 1.  # Empty angular interval. Weight vanishes.
        # Probability that a + width*cos(phi) lies in each final shell.
        edges = np.arange(idx[0],idx[-1]+2)*dp
        cdf = np.arccos(np.clip((a[...,None]-edges)/width[...,None],-1,1))/np.pi
        weight = np.sum(angular[...,None]*np.diff(cdf),axis=(1,2))*w[i[:,0]]*w[j[:,0]]
        # Same f for all four legs. Average each labeling and its inverse.
        weight = .5*(weight+weight[::-1])
        weight = .5*(weight+weight[:,::-1])
        out[h,idx[:,None],idx] = .5*(weight+weight.T)
    return out


def evolve(state,mass2,merge=4,limit=16.,order=10,cut=4):
    """Closed, isotropic four-lepton gas. Hold the mass and the hard cutoff fixed."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import root
    gas = Gas(state)
    dp = merge*gas.dp
    n = round(limit/dp)
    p = (np.arange(n)+.5)*dp
    if gas.f[n*merge:].any():
        raise ArithmeticError('Grid truncates the source')
    fine = K*np.diff(gas.edges[:n*merge+1]**3)/3
    w = fine.reshape(n,merge).sum(axis=1)
    f = (fine*gas.f[:n*merge]).reshape(n,merge).sum(axis=1)/w
    E = (p*w)@f
    def eq(z):
        return expit(z[0]-p/z[1])
    def mismatch(z):
        return [w@eq(z)-gas.n,(p*w)@eq(z)-E]
    fit = root(mismatch,[gas.alpha,gas.T],tol=1.e-12)
    if max(abs(np.array(mismatch(fit.x))))>1.e-11:
        raise ArithmeticError('Equilibrium fit failed')
    target = eq(fit.x)
    matrix = kernel(p,w,mass2,cut*gas.debye2,order)
    j = np.clip(np.arange(2*n-1)[:,None]-np.arange(n),0,n-1)

    def gains(f):
        # Out-of-range partner indices have zero matrix entries.
        return (matrix@((f*f[j])[...,None]))[...,0]*((1-f)*(1-f[j]))

    rate = gains(f).sum()/gas.n
    def rhs(t,f):
        return (gains(f)-gains(1-f)).sum(axis=0)/(w*rate)
    def D(f):
        return ((p*w)@abs(f-target))/(2*E)
    initial_drift = -.5*np.dot(p*w*np.sign(f-target),rhs(0,f))*rate/E
    times = np.array([0.,1.,3.,10.,24.])
    def coupled(t,y):
        f = y[:-1]
        gain = gains(f)
        loss = gains(1-f)
        return np.r_[(gain-loss).sum(axis=0)/(w*rate),loss.sum()/(gas.n*rate)]
    sol = solve_ivp(coupled,(0.,times[-1]),np.r_[f,0.],method='DOP853',rtol=2.e-8,
                    atol=1.e-12,dense_output=True)
    pop = sol.y[:-1]
    def entropy(f):
        return -w@(f*np.log(np.maximum(f,1.e-100))+(1-f)*np.log1p(-f))
    err = max(np.max(abs(w@pop/gas.n-1)),np.max(abs((p*w)@pop/E-1)))
    residual = max(abs(rhs(0,target)))
    if (not sol.success or err>1.e-9 or residual>1.e-9 or pop.min()<-1.e-9 or
            pop.max()>1+1.e-9 or np.min(np.diff(entropy(pop)))<-1.e-9):
        raise ArithmeticError('Population, detailed balance, entropy or conservation error',sol.message)
    def point(t):
        y = sol.sol(t)
        f = y[:-1]
        x = state['x'] if not t else clock(state['x'],rate/t)['x_one']
        h = ROW['H_end_GeV']*np.exp(-x)
        return dict(initial_depth=t,x=x,D=D(f),entropy=entropy(f),collisions=y[-1],
                    kinetic_scale_GeV=fit.x[1]*h,
                    equivalent_GeV=(30*ROW['heat']/(np.pi**2*slope.GHI))**.25*h,
                    debye2_if_replicated=.5*G**2*36*K*dp*(p@f))
    def first(fn):
        diff = np.array([fn(y) for y in sol.y.T])
        roots = np.flatnonzero(diff[1:]*diff[:-1]<=0)
        if not roots.size:
            return None
        j = roots[0]
        return point(brentq(lambda t:fn(sol.sol(t)),sol.t[j],sol.t[j+1]))
    return dict(dp=dp,n=n,order=order,cut=cut,W_mass2=mass2,rate=rate,
                one_collision=first(lambda y:y[-1]-1),
                within_one_percent=first(lambda y:D(y[:-1])-.01),
                minus_D_prime=initial_drift,energy_change=E/gas.e-1,
                conservation_error=err,balance_error=residual,
                trajectory=[point(t) for t in times])


if __name__=='__main__':
    records = json.loads((HERE/'handoff_gas.json').read_text())
    out = dict(xi=4.5,g=G,batches=BATCHES,points=2**POWER,x_equal=ROW['fall'],
               grids={k:run(records[k]) for k in ('48','24','16')})
    base = out['grids']['48']['runs']
    paths = out['evolution'] = {}
    for name in ('mean','last','unbroken','high_field','looser','tighter','high_tight',
                 'finer','angular','longer'):
        v = base.get(name,base['mean'])
        options = dict(finer=dict(merge=2),angular=dict(order=20),longer=dict(limit=24.))
        r = paths[name] = evolve(records['48'],v['W_mass2'],cut=v['cut'],**options.get(name,{}))
        if (abs(r['rate']/v['rate']-1)>.01 or
                abs(r['minus_D_prime']/v['minus_D_prime']-1)>.05):
            raise ArithmeticError('Check the two independent quadratures',name)
        print(name, r['rate'], [z['D'] for z in r['trajectory']],flush=True)
    (HERE/'hard_rate.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
