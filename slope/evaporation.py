"""Conditional damping of a neutral Higgs mode. See evaporation.md."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import expit, roots_legendre

from lattice import coupling
from slope import GEV, GHI, LEFTOVER, LIMIT

HERE = Path(__file__).resolve().parent
ROW = json.loads((HERE/'weak.json').read_text())['settled']['4.5']['run']
P, = [r for r in json.loads((HERE/'plasma.json').read_text())
      if (r['xi'],r['seed'],r['L'],r['n'],r['response'],r['end']) == (4.5,73,32.,48,1.,2.8)]
# Fixed couplings for separate comparisons (Antusch et al. 2510.01312, table 2).
QCD = {'1e7':(.7649,.00961), '1e9':(.6872,.00844), '1e12':(.6052,.00719)}
G = .55
PI = np.pi


def matrix(w, p, c):
    """h + g -> b + bbar. Couplings stripped, gluon spin and colour averaged."""
    s = w*w + 2*w*p
    return (w**4+s*s)/((w*p)**2*(1-c*c))


def trace_check():
    """Evaluate both tree diagrams with explicit physical gluon polarizations."""
    O = np.zeros((2,2))
    pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
    g0 = np.diag([1,1,-1,-1])
    gam = [np.block([[O,s],[-s,O]]) for s in pauli]
    error = 0.
    for w,p,c in ((.15,5.,-.4),(.6,7.,.1),(1.3,5.,.5)):
        e = .5*np.sqrt(w*w+2*w*p)
        a = p*w/(2*e)
        k = a*(g0-gam[2])
        out = e*(g0-c*gam[2]-np.sqrt(1-c*c)*gam[0])
        anti = 2*e*g0-out
        def trace(eps):
            amp = eps@(out-k)/(-w*p*(1-c))+(k-anti)@eps/(-w*p*(1+c))
            return np.trace(out@amp@anti@g0@amp.conj().T@g0).real
        got = .25*(trace(gam[0])+trace(gam[1]))
        error = max(error,abs(got/matrix(w,p,c)-1),abs(trace(k)))
    return error


@lru_cache(None)
def rule(order):
    return roots_legendre(order)


def hard(w, gs, yb, cut, order=64, pmax=40.):
    """Net damping per T on a restricted hard, central part of phase space."""
    q2 = cut*gs**2
    low = max(4., q2/w)
    mid = min(pmax,max(low,2*q2/w))
    if low >= pmax:
        return 0.
    z, wt = rule(order)
    rate = 0.
    for lo,hi in ((low,mid), (mid,pmax)):
        if hi == lo:
            continue
        p = (.5*(hi+lo)+.5*(hi-lo)*z)[:,None]
        cmax = np.minimum(.5,1-q2/(p*w))
        c = cmax*z
        b1 = .5*(w+p+p*c)
        b2 = .5*(w+p-p*c)
        # f_g(1-f_1)(1-f_2) - (1+f_g) f_1 f_2
        net = -np.expm1(-w)*expit(b1)*expit(b2)/np.expm1(p)
        direct = (expit(b1)*expit(b2) - np.exp(p)*expit(-b1)*expit(-b2))/np.expm1(p)
        if np.max(abs(direct/net-1.))>1.e-11:
            raise ArithmeticError('Inverse rate mismatch')
        dsdc = .5*(gs*yb)**2 * matrix(w,p,c)/(32*PI*2*w*p)
        rate += .5*(hi-lo)*wt@(16*p*p/(2*PI**2)*dsdc*net*cmax)@wt
    return rate


def weak_soft(w):
    """SU(2) part, symmetric phase, Eriksson and Laine (5.4)-(5.5)."""
    m2 = 11*G**2/6
    def phi(p):
        e = np.hypot(p,w)
        r = p/(e+w)
        # r=(e-w)/p. Use atanh(r)=asinh(p/w)/2 at large p.
        den = (p*p + m2*(1-.5*r*np.arcsinh(p/w)))**2 + (.5*PI*m2*r)**2
        return p*((e+w)/e)**2*m2/den
    area, error = quad(phi,0.,np.inf,epsabs=1.e-11,epsrel=1.e-11)
    if error>1.e-9:
        raise ArithmeticError('Weak integral')
    return 3*G**2/(32*PI)*area


def slow_qcd(h_over_T, gs):
    """Mukaida and Nakayama (1212.4985), (2.9)-(2.10), large-field branch."""
    alpha = gs**2/(4*PI)
    b = (.5/(16*PI**2))**2*(12*PI)**2/np.log(1/alpha)
    return dict(alpha_s=alpha, gamma_over_T=b*(alpha/h_over_T)**2)


def scales(s):
    T = (30*s['light']/(PI**2*GHI))**.25
    h = 2*np.sqrt(s['W_mass2'])/G
    return dict(aT=T, ah_rms=h, h_over_T=h/T, W_over_T=.5*G*h/T,
                top_over_T=P['yt']*h/(np.sqrt(2)*T),
                bottom_over_T=QCD['1e9'][1]*h/(np.sqrt(2)*T))


def frequency_example(x, h, T):
    """Curvature of lambda(h) h^4/4. The reference amplitude redshifts as 1/a."""
    unit = ROW['H_end_GeV']*np.exp(-x)
    l0,b,q0 = coupling(125.2,171.3)
    z = np.log(h*unit/(q0*GEV))
    lam = l0+b*z**2
    m2 = h*h*(3*lam+3.5*b*z+.5*b)
    return dict(x=x, T_GeV=T*unit, h_GeV=h*unit, quartic=lam,
                curvature_mass_over_T=np.sqrt(m2)/T)


def interval(credit, gstar=GHI, start=2.8):
    """Keep the original kinetic normalization and comparison time fixed."""
    E, D = P['total'], ROW['dark']
    xe = ROW['fall']
    a, ae = np.exp([start,xe])
    A = (ROW['H_end_GeV']/GEV)**2 * ROW['heat']*ae**2/3
    B = (ROW['H_end_GeV']/GEV)**2 * (E+D)/3
    eta = (ae**2-a**2)/(np.sqrt(A+B*ae**2)+np.sqrt(A+B*a**2))
    direct = quad(lambda x:np.exp(2*x)/np.sqrt(A+B*np.exp(2*x)),start,xe)[0]
    if abs(direct/eta-1)>1.e-10:
        raise ArithmeticError('Expansion integral')
    need = (1+D/E)/(1+LIMIT/LEFTOVER)
    if abs(need-P['needed'])>1.e-12:
        raise ArithmeticError('Changed radiation condition')
    T = (30*credit/(PI**2*gstar))**.25
    tau = np.log((E-credit)/(E*(1-need)))
    return dict(initial=credit/E, required=need, gstar=gstar, start=start, end=xe,
                aT=T, conformal_interval=eta, required_depth=tau,
                minimum_participating_share=1-np.exp(-tau), gamma_over_T=tau/(T*eta))


def feedback(cut, exponent, w0=.7, step=.12):
    """Conditional fast bath. Convert a stipulated residual pool via the hard rate."""
    E, light = P['total'], P['light']
    c = interval(light)
    # Same interpolation scale as the bath, logarithmic between the three
    # table entries. An evolving condensate need not admit either test law.
    scales = np.log([float(k) for k in QCD])
    couplings = list(zip(*QCD.values()))
    A = (ROW['H_end_GeV']/GEV)**2 * ROW['heat']*np.exp(2*ROW['fall'])/3
    B = (ROW['H_end_GeV']/GEV)**2 * (E+ROW['dark'])/3

    def rhs(x, z):
        amount = np.exp(-z[0])
        T = (30*(E-(E-light)*amount)/(PI**2*GHI))**.25
        w = w0*c['aT']*amount**exponent/T
        mu = np.log(T*ROW['H_end_GeV'])-x
        if not scales[0]<=mu<=scales[-1]:
            raise ValueError('Outside coupling table')
        gs, yb = [np.interp(mu,scales,values) for values in couplings]
        rate = hard(w,gs,yb,cut,order=48,pmax=64.)
        return [rate*T*np.exp(2*x)/np.sqrt(A+B*np.exp(2*x))]

    def event(x,z):
        return z[0]-c['required_depth']
    event.terminal=True
    # Integrate separately up to the target. No inference after crossing.
    sol=solve_ivp(rhs,(c['start'],c['end']),[0.],events=event,
                  method='DOP853',max_step=step,rtol=2.e-8,atol=1.e-11)
    if not sol.success:
        raise ArithmeticError(sol.message)
    z = sol.y[0,-1]
    fraction = 1-(1-light/E)*np.exp(-z)
    return dict(cut=cut, exponent=exponent, initial_omega_over_T=w0,
                reached=bool(sol.status==1),last_x=sol.t[-1],depth=z,
                fraction=fraction,last_omega_over_T=w0*(light/(fraction*E))**.25*np.exp(-exponent*z))


def ledger(T):
    """Even complete conversion of Higgs and both fermion populations has a ceiling."""
    saved = json.loads((HERE/'handoff_gas.json').read_text())['48']
    m = saved['mean']
    if any(abs(P[k]-m[k])>1.e-7 for k in ('total','light','top','collective')):
        raise ArithmeticError('Different initial energy ledger')
    E = P['total']
    weak = m['gauge']+m['collective']
    before_weak = (m['light']+m['top']+m['higgs'])/E
    if abs(before_weak+weak/E-1)>1.e-10:
        raise ArithmeticError('Energy mismatch')
    peak = saved['oscillation']['median_peak_spacing']
    return dict(higgs=m['higgs'],gauge=m['gauge'],collective=m['collective'],
                share_without_weak=before_weak,minimum_weak_share=(P['needed']-before_weak)*E/weak,
                radius_maxima=saved['oscillation']['peaks'],median_spacing=peak,
                radius_omega_over_T=2*PI/(peak*T),signed_example=PI/(peak*T))


def main():
    light = P['light']
    clocks = dict(light=interval(light), both=interval(light+P['top']),
                  QCD=interval(light,68.5), late=interval(light,start=11.))
    proxy = {name:scales(s) for name,s in
             [('peak',P['highest']),('late_mean',P),('last',P['final'])]}
    h,T = (proxy['late_mean'][k] for k in ('ah_rms','aT'))
    curvature = [frequency_example(x,h,T) for x in [2.8,6.,8.,10.,ROW['fall']]]
    rate = {}
    diff = 0.
    for mu,(gs,yb) in QCD.items():
        rows = []
        for w in (.2,.4,.7,1.4):
            for cut in (1.,3.,5.,8.):
                r = hard(w,gs,yb,cut,pmax=64.)
                check = hard(w,gs,yb,cut,order=96,pmax=80.)
                diff = max(diff,abs(check/r-1))
                rows.append(dict(omega_over_T=w,cut=cut,gamma_over_T=r,
                                 depth_if_persistent=r*clocks['light']['conformal_interval']*T,
                                 share_of_rate_needed=clocks['light']['gamma_over_T']/r))
        rate[mu] = dict(gs=gs,yb=yb,hard=rows,slow=slow_qcd(h/T,gs))
    trace = trace_check()
    if diff>1.e-8 or trace>1.e-11:
        raise ArithmeticError('Cross section or quadrature mismatch',diff,trace)
    runs = []
    for cut in (3.,5.,8.):
        for exponent in (0.,.25):
            run = feedback(cut,exponent)
            check = feedback(cut,exponent,step=.06)
            if run['reached'] != check['reached'] or max(
                    abs(run[k]-check[k]) for k in ('fraction','last_x'))>1.e-5:
                raise ArithmeticError('Time integration',run,check)
            runs.append(run)
    data = dict(ledger=ledger(T),fast_bath=runs,input=dict(seed=P['seed'], xi=P['xi'], mt=171.3,n=P['n'], L=P['L'],
                           total=P['total'],light=light,top=P['top'],collective=P['collective'],
                           spectral_distance=P['equal_energy_FD_distance']),
                scales=proxy, curvature_examples=curvature,
                harmonic_if_all_nonfermion=np.sqrt(P['total']-light-P['top'])/(h*T),
                intervals=clocks, weak_symmetric_at_w035=weak_soft(.35),
                qcd=rate, max_trace_error=trace,max_quadrature_relative_change=diff)
    (HERE/'evaporation.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
