#!/usr/bin/env python3
"""Error bars for the open bubble with a push that only fades, using the recalibrated Dark Energy Survey supernovae.

Holds one number fixed, refits everything else, and reads the 1-sigma range off the curve. Writes profiles.json.
"""
import json
import os
from multiprocessing import Pool

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from like import SN, chi2
from universe import FADING, HERE

SET = 'DES-Dovekie'
sn = SN(SET)


def point(job):
    which, v = job
    if which == 'Omega_k':
        g, x0, sc = (lambda y: chi2([y[0], y[1], y[2], v, y[3]], FADING, True, sn)), [.676, .02228, .1416, .67], [.008, .0001, .0006, .2]
    else:
        g, x0, sc = (lambda y: chi2([y[0], y[1], y[2], y[3], v], FADING, True, sn)), [.676, .02228, .1416, .0028], [.008, .0001, .0006, .001]
    sx = np.vstack([x0]+[np.array(x0)+np.eye(4)[k]*sc[k] for k in range(4)])
    o = minimize(g, x0, method='Nelder-Mead', options=dict(initial_simplex=sx, xatol=1e-6, fatol=1e-3, maxfev=700))
    return which, float(v), float(o.fun)


if __name__ == '__main__':
    jobs = [('Omega_k', v) for v in np.arange(-.0012, .0073, .0012)]+[('lambda', v) for v in np.arange(0, 1.21, .15)]
    with Pool() as p:
        pts = p.map(point, jobs)
    out = dict(set=SET, points=pts)
    for w in ('Omega_k', 'lambda'):
        x = np.array([[a[1], a[2]] for a in pts if a[0] == w])
        c = CubicSpline(x[:, 0], x[:, 1])
        g = np.linspace(x[0, 0], x[-1, 0], 4001)
        low = c(g).min()
        m = g[np.argmin(c(g))]
        ok = g[c(g)-low < 1]
        out[w] = dict(best=float(m), minus=float(m-ok[0]), plus=float(ok[-1]-m), chi2_rise_at_zero=float(c(0)-low))
        print(w, {k: round(v, 4) for k, v in out[w].items()})
    json.dump(out, open(os.path.join(HERE, 'profiles.json'), 'w'), indent=1)
