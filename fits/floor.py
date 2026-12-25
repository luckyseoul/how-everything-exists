#!/usr/bin/env python3
"""How much of today's push could be a floor that never fades?

Holds the floor's share of today's dark energy fixed, refits everything else (open bubble, recalibrated Dark Energy Survey
supernovae), and records how much worse the fit gets than with no floor. A share below zero is a floor below zero.
Writes floor.json. Takes about two minutes on two cores.
"""
import json
import os
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

from like import SN, chi2
from universe import CONSTANT, FADING, HERE

SET = 'DES-Dovekie'
sn = SN(SET)
SHARES = [-10, -3, -1, -.5, 0, .25, .5, .75, .85, .9, .95, 1]
BASE, STEP = [.676, .02228, .1416, .0028], [.008, .0001, .0006, .001]


def point(share):
    best = None
    for lam in ([] if share == 1 else [.67/(1-share), .5, 1.5] if share < 0 else [.5, 1.5, 4.]):     # several starts for how steep the slope is
        x0 = np.array(BASE+[lam])
        sx = np.vstack([x0]+[x0+np.eye(5)[k]*s for k, s in enumerate(STEP+[.4*lam])])
        o = minimize(lambda y: chi2(list(y)+[share], FADING, True, sn), x0, method='Nelder-Mead',
                     options=dict(initial_simplex=sx, xatol=1e-6, fatol=1e-4, maxfev=2000, adaptive=True))
        best = o if best is None or o.fun < best.fun else best
    if share == 1:                                        # all floor: a constant push
        sx = np.vstack([BASE]+[np.array(BASE)+np.eye(4)[k]*STEP[k] for k in range(4)])
        best = minimize(chi2, BASE, args=(CONSTANT, True, sn), method='Nelder-Mead', options=dict(initial_simplex=sx, xatol=1e-6, fatol=1e-4, maxfev=2000))
    return dict(share=share, chi2=float(best.fun), x=[float(v) for v in best.x])


if __name__ == '__main__':
    with Pool() as p:
        pts = p.map(point, SHARES, chunksize=1)
    zero = next(q['chi2'] for q in pts if q['share'] == 0)
    for q in pts:
        q['worse_by'] = q['chi2']-zero
        print(f"floor {100*q['share']:5.0f}% of today's push: chi2 worse by {q['worse_by']:+.2f}", '' if q['share'] == 1 else f"(slope {q['x'][-1]:.2f})")
    json.dump(dict(set=SET, points=pts), open(os.path.join(HERE, 'floor.json'), 'w'), indent=1)
