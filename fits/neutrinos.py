#!/usr/bin/env python3
"""How heavy can the neutrinos be if the push only fades?

Holds their total weight fixed, refits everything else, and reads the best value and its error off the curve. Lab experiments
need at least 0.059 electronvolts. Distances alone set the limit here, so it is looser than the published ones, which also
weigh the growth of structure. As in those, the total may go negative, which only measures how hard the data pull.
Writes neutrinos.json.

Usage: python3 fits/neutrinos.py [sets]     about ten minutes on two cores for all five
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from like import SN, chi2
from universe import CONSTANT, FADING, HERE, W0WA, set_mnu

LAB = .059
MODELS = {
    'constant push, flat': (CONSTANT, False, [], []), 'constant push, may curve': (CONSTANT, True, [], []),
    'push that only fades, flat': (FADING, False, [.5], [.25]), 'push that only fades, may curve': (FADING, True, [.6], [.25]),
    'usual formula, flat': (W0WA, False, [-.84, -.6], [.06, .25])}
MASSES = np.arange(-.50, .601, .05)
SETS = sys.argv[1].split(',') if len(sys.argv) > 1 else ['DES-Dovekie', 'none', 'Pantheon+', 'Union3', 'DESY5']
sns = {}


def point(job):
    name, label, m = job
    sn = sns.setdefault(name, SN(name))
    model, curved, ex, st = MODELS[label]
    set_mnu(float(m))
    x0 = np.array([.68, .02225, .1418]+([.002] if curved else [])+ex)
    sc = np.array([.012, .00015, .0008]+([.0015] if curved else [])+st)
    best = None
    for k in range(3):
        if k:
            x0 = best.x
        sx = np.vstack([x0]+[x0+sc*e*(1 if k < 2 else -.6) for e in np.eye(len(x0))])
        o = minimize(chi2, x0, args=(model, curved, sn), method='Nelder-Mead',
                     options=dict(initial_simplex=sx, xatol=1e-6, fatol=1e-4, maxfev=2500, adaptive=True))
        if best is None or o.fun < best.fun:
            best = o
    return name, label, float(m), float(best.fun), [float(v) for v in best.x]


if __name__ == '__main__':
    jobs = [(s, k, m) for s in SETS for k in MODELS for m in MASSES]
    with Pool() as p:
        pts = p.map(point, jobs, chunksize=1)
    out = {}
    for s in SETS:
        print(s)
        for k in MODELS:
            x, y = np.array([[a[2], a[3]] for a in pts if a[0] == s and a[1] == k]).T
            c = CubicSpline(x, y)
            g = np.linspace(x[0], x[-1], 5001)
            v = c(g)
            i = int(np.argmin(v))
            ok = g[v-v[i] < 1]
            pos = g[g >= 0]
            L = np.exp(-(c(pos)-v[i])/2)
            cap = float(np.interp(.95, np.cumsum(L)/L.sum(), pos))
            pull = float(np.sqrt(max(c(LAB)-v[i], 0))*np.sign(LAB-g[i]))
            out.setdefault(s, {})[k] = dict(best=float(g[i]), minus=float(g[i]-ok[0]), plus=float(ok[-1]-g[i]), sigma_below_lab=pull, cap95=cap,
                                            cost_of_lab_weight=float(c(LAB)-c(pos).min()), points=[[float(a), float(b)] for a, b in zip(x, y)])
            r = out[s][k]
            print(f"  {k:34s} best {r['best']:+.3f} -{r['minus']:.3f} +{r['plus']:.3f}   {pull:+.2f} sigma short of the lab's 0.059   95% cap {cap:.3f}   0.059 costs {r['cost_of_lab_weight']:.2f} in chi-squared")
    json.dump(out, open(os.path.join(HERE, 'neutrinos.json'), 'w'), indent=1)
