#!/usr/bin/env python3
"""What if the neutrinos stop the push?

The idea belongs to Amendola, Baldi and Wetterich (arXiv:0706.3064, 0706.4427). The push rolls down a steep slope and always holds
a small, steady share of the energy. The neutrinos gain weight as it rolls. Once they are heavy enough they hold it still, and from
then on it pushes almost like a constant. The size of the push then comes from the weight of the neutrinos and one ratio, called
gamma here: how hard the push feels the neutrinos over how steep its slope is.

Two ways to work it out:
  held()    the limit of a very steep slope. With V the push and T the part of the neutrinos' energy that comes from their weight
            (energy minus three times pressure), the field stands still where V = gamma * T, and weight ~ V**(-gamma).
  caught()  the whole field equation (caught.c) for a slope of 30 or 10, from the steady share on. The push arrives with some
            speed and rattles against the neutrinos, which leaves extra energy that dies away as 1/size^2. The steady share is
            4/slope^2 while radiation leads and 3/slope^2 after. It shrinks both sound horizons by sqrt(1 - share).

The neutrinos weigh 0.06 electronvolts today, all of it in one of the three, as in the other fits.

Usage: python3 fits/stopped.py     about five minutes on two cores. Writes stopped.json.
"""
import ctypes
import json
import os
import subprocess
from multiprocessing import Pool

import numpy as np
from scipy.optimize import brentq, minimize

import like
from fit import SETS
from universe import CONSTANT, HERE, N0, Ng, bg, n

TODAY = .06                                           # electronvolts
T0 = (4/11)**(1/3)*2.7255*8.617333e-5*(3.044/3)**.25  # as in background.c
P = 1.83
dN = Ng[1]-Ng[0]
SPL = list(like.spl)
SO = os.path.join(HERE, 'caught.so')
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(os.path.join(HERE, 'caught.c')):
    subprocess.check_call(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', SO, os.path.join(HERE, 'caught.c'), '-lm'])
LIB = ctypes.CDLL(SO)
PTR = ctypes.POINTER(ctypes.c_double)


def weigh(y):
    """Energy of one kind of neutrino over the massless case, and the part of it that comes from weight. y = weight / temperature."""
    u = (.3173*y)**P
    return (1+u)**(1/P), (1+u)**(1/P-1)*u


def pieces(h, wb, wbc, Ok):
    """Today's shares: light and two massless neutrinos, one massless neutrino, matter, curve."""
    Og = 2.4728e-5/h**2
    one = Og*.2271*3.044/3
    return Og+2*one, one, wbc/h**2, Ok


def ratio(h, wb, wbc, Ok):
    Or, one, Om, Ok = pieces(h, wb, wbc, Ok)
    f, t = weigh(TODAY/T0)
    V0 = 1-Or-Om-Ok-one*f
    return V0, V0/(one*t)


def distance(E2):
    """Same rule as background.c: trapezoids with an end correction."""
    f = np.exp(-Ng)/np.sqrt(E2)
    D = np.concatenate([np.cumsum((.5*dN*(f[1:]+f[:-1]))[::-1])[::-1], [0]])
    g = np.diff(f)/dN
    D[:-1] -= dN*dN/12*(g[-1]-g)
    return D


def held(h, wb, wbc, Ok):
    """The standing phase at every size of the universe. Returns expansion squared, push plus neutrinos, ln(weight / today's), gamma."""
    Or, one, Om, Ok = pieces(h, wb, wbc, Ok)
    V0, g = ratio(h, wb, wbc, Ok)
    if V0 <= 0:
        return None
    x = -2.*np.minimum(-Ng, 3.)
    c = np.log(g*one/V0)-4*Ng                          # ln V0 - x/g = ln(g * T), solved for x
    for _ in range(60):
        u = (.3173*np.exp(x+Ng)*TODAY/T0)**P
        step = (c+np.log(u)+(1/P-1)*np.log1p(u)+x/g)/(P+(1/P-1)*P*u/(1+u)+1/g)
        x = x-np.clip(step, -3, 3)
        if np.abs(step).max() < 1e-12:
            break
    a = np.exp(Ng)
    dark = V0*np.exp(-x/g)+one*weigh(np.exp(x+Ng)*TODAY/T0)[0]/a**4
    return (Or/a+Om)/a**3+Ok/a**2+dark, dark, x, g


def caught(slope, h, wb, wbc, Ok, tol=1e-6):
    """The whole equation. The weight at the start is adjusted until the shares add up to one today."""
    Or, one, Om, Ok = pieces(h, wb, wbc, Ok)
    V0, g = ratio(h, wb, wbc, Ok)
    if V0 <= 0:
        return None
    out = np.empty((n+1, 4))

    def end(v):
        q = np.array([Or, one, Om, Ok, slope, g, T0, np.log(TODAY)+g*np.log(v)])
        if LIB.roll(q.ctypes.data_as(PTR), ctypes.c_double(-np.log(1e7)), ctypes.c_double(N0), n, ctypes.c_double(tol), out.ctypes.data_as(PTR)):
            raise ArithmeticError('lost the field')
        return out[-1, 0]-1
    lo, hi = V0-.02, V0+.01
    while end(lo) > 0:
        lo -= .02
    while end(hi) < 0:
        hi += .02
    end(brentq(end, lo, hi, xtol=1e-9))
    E2, V, nu, K = out.T
    return E2.copy(), V+nu+K, (V+K)/E2, g


def universe(slope):
    def f(h, wb, wbc, Ok, model, p1=0., p2=0.):
        out = caught(slope, h, wb, wbc, Ok) if slope else held(h, wb, wbc, Ok)
        if out is None or not out[0].min() > 0:
            return 1, None
        if slope:
            k = np.sqrt(1-out[2][0])                   # steady share before the oldest light left
            like.spl[1:] = [lambda b, m, s=s: k*s(b, m) for s in SPL[1:]]
        return 0, (out[0], out[1], out[1], distance(out[0]))
    return f


def fit(job):
    name, kind, curved = job
    sn = like.SN(name)
    like.spl[:] = SPL
    like.bg = bg if kind == 'constant' else universe({'held': 0, 'slope 30': 30., 'slope 10': 10.}[kind])
    x0 = np.array([.683, .0223, .141]+([.002] if curved else []))
    sc = np.array([.012, .00015, .0008]+([.0015] if curved else []))
    best = None
    for k in range(3):
        if k:
            x0 = best.x
        sx = np.vstack([x0]+[x0+sc*e*(1 if k < 2 else -.6) for e in np.eye(len(x0))])
        o = minimize(like.chi2, x0, args=(CONSTANT, curved, sn), method='Nelder-Mead',
                     options=dict(initial_simplex=sx, xatol=1e-6, fatol=1e-4, maxfev=1500, adaptive=True))
        if best is None or o.fun < best.fun:
            best = o
    like.bg = bg
    like.spl[:] = SPL
    return dict(sn=name, push=kind, may_curve=curved, chi2=float(best.fun), x=[float(v) for v in best.x])


if __name__ == '__main__':
    kinds = ['constant', 'held', 'slope 30', 'slope 10']
    with Pool() as p:
        rows = p.map(fit, [(s, k, c) for s in SETS for k in kinds for c in (False, True)], chunksize=1)
    for r in rows:
        print(f"{r['sn']:12s} {r['push']:9s} {'may curve' if r['may_curve'] else 'flat':9s} {r['chi2']:9.2f}  ", ' '.join(f'{v:.5f}' for v in r['x']))
    # One universe in detail: flat, all the numbers from the fit to the recalibrated Dark Energy Survey set
    x = next(r['x'] for r in rows if (r['sn'], r['push'], r['may_curve']) == ('DES-Dovekie', 'held', False))+[0.]
    E2, dark, lnw, g = held(*x)
    at = {str(z): float(np.exp(np.interp(-np.log1p(z), Ng, lnw))) for z in (.5, 1, 2)}
    w = -1-np.gradient(np.log(dark), dN)/3
    one = dict(x=x, gamma=float(g), w_today=float(w[-1]), weight_over_today=at)
    for s in (30., 10.):
        a, b = caught(s, *x), caught(s, *x, tol=1e-7)
        one[f'slope {s:.0f}'] = dict(share_when_the_oldest_light_left=float(a[2][0]), share_of_matter_era=3/s**2,
                                     dark_over_today={str(z): float(np.interp(-np.log1p(z), Ng, a[1])/dark[-1]) for z in (.5, 1, 2, 3, 5)},
                                     pull_over_gravity=float(2*(s*g)**2), worst_change_with_smaller_steps=float(np.abs(a[0]/b[0]-1).max()))
    print(json.dumps(one, indent=1))
    json.dump(dict(fits=rows, one=one), open(os.path.join(HERE, 'stopped.json'), 'w'), indent=1)
