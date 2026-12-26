#!/usr/bin/env python3
"""How much of today's push could be a floor that never fades, and could the floor be below zero?

Holds the floor's share of today's dark energy fixed, refits everything else (open bubble, every supernova set), and records how
much worse the fit gets than with no floor. A share below zero is a floor below zero. Then it takes the deepest floor and makes
the slope steeper and steeper, so future.py can say how soon everything could fall back together before the data object.
Writes floor.json. Takes about ten minutes on two cores.
"""
import json
import os
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

from fit import SETS
from like import SN, chi2
from universe import CONSTANT, FADING, HERE

SHARES = [-1000, -100, -10, -3, -1, -.5, 0, .25, .5, .75, .85, .9, .95, 1]
DEEP = SHARES[0]                                          # this deep, the slope is as good as a straight line, and deeper changes nothing
STEEP = np.linspace(.3, 1.8, 16)
BASE, STEP = [.676, .02228, .1416, .0028], [.008, .0001, .0006, .001]
OPT = dict(xatol=1e-7, fatol=1e-5, maxfev=2500, adaptive=True)
sn = {}


def point(job):
    """tilt: how steeply the push falls today compared with its size, which is the slope's own number times (1 - share). Free if None."""
    name, share, tilt = job
    s = sn.setdefault(name, SN(name))
    if share == 1:                                        # all floor: a constant push
        g, starts, step = (lambda y: chi2(y, CONSTANT, True, s)), [BASE], STEP
    elif tilt is None:
        g = lambda y: chi2([*y[:4], y[4]/(1-share), share], FADING, True, s) if y[4] >= 0 else 1e9
        starts, step = [BASE+[t] for t in (.4, .7, 1.1)], STEP+[.25]
    else:
        g, starts, step = (lambda y: chi2([*y, tilt/(1-share), share], FADING, True, s)), [BASE], STEP
    best = None
    for x0 in starts:
        sx = np.vstack([x0]+[np.array(x0)+np.eye(len(x0))[k]*d for k, d in enumerate(step)])
        o = minimize(g, x0, method='Nelder-Mead', options=dict(initial_simplex=sx, **OPT))
        o = minimize(g, o.x, method='Nelder-Mead', options=OPT)          # once more from where it stopped
        best = o if best is None or o.fun < best.fun else best
    t = None if share == 1 else float(tilt if tilt is not None else best.x[4])
    return dict(set=name, share=share, chi2=float(best.fun), tilt=t, x=[float(v) for v in best.x[:4]]+([] if t is None else [t/(1-share)]))


if __name__ == '__main__':
    with Pool() as p:
        pts = p.map(point, [(n, s, None) for n in SETS for s in SHARES], chunksize=1)
        steep = p.map(point, [(n, DEEP, float(t)) for n in SETS for t in STEEP], chunksize=1)
    for n in SETS:
        q = [r for r in pts if r['set'] == n]
        zero, low = next(r['chi2'] for r in q if r['share'] == 0), min(r['chi2'] for r in q)
        for r in q:
            r['worse_by'] = r['chi2']-zero
        for r in steep:
            if r['set'] == n:
                r['worse_than_best'] = r['chi2']-low
        print(f'{n:12s} floor as a share of today\'s push, and how much worse chi2 gets: ', '  '.join(f"{100*r['share']:g}%: {r['worse_by']:+.2f}" for r in q))
    with open(os.path.join(HERE, 'floor.json'), 'w') as f:           # one fit to a line
        f.write('{"points": [\n'+',\n'.join(map(json.dumps, pts))+'\n], "steep": [\n'+',\n'.join(map(json.dumps, steep))+'\n]}\n')
