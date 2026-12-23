#!/usr/bin/env python3
"""Fits six kinds of universe to each supernova set. Writes results.jsonl, and curves.csv for the chart.

Usage: python3 fits/fit.py [sets]     e.g. python3 fits/fit.py DES-Dovekie,none
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

from like import SN, chi2, unpack
from universe import CONSTANT, FADING, HERE, W0WA, Ng, history

SETS = ['none', 'Pantheon+', 'Union3', 'DES-Dovekie', 'DESY5']
# name: (dark energy model, may space curve, starting values for the dark energy dials)
MODELS = {
    'constant flat': (CONSTANT, False, []), 'constant curved': (CONSTANT, True, []),
    'fading flat': (FADING, False, [.7]), 'fading curved': (FADING, True, [.7]),
    'w0wa flat': (W0WA, False, [-.84, -.6]), 'w0wa curved': (W0WA, True, [-.85, -.4])}
STEP = {CONSTANT: [], FADING: [.25], W0WA: [.06, .25]}


def one(job):
    name, label = job
    sn = SN(name)
    model, curved, ex = MODELS[label]
    best = None
    for r in range(3):                                # two starts, then a polish from the best
        rng = np.random.default_rng(r)
        x0 = np.array([.68, .02225, .1418]+([.002] if curved else [])+ex)
        sc = np.array([.012, .00015, .0008]+([.0015] if curved else [])+STEP[model])
        if r == 1:
            x0 = x0+rng.normal(size=len(x0))*sc*.7
        if r == 2:
            x0 = best.x
        sx = np.vstack([x0]+[x0+sc*e for e in np.eye(len(x0))])
        o = minimize(chi2, x0, args=(model, curved, sn), method='Nelder-Mead',
                     options=dict(initial_simplex=sx, xatol=1e-7, fatol=1e-5, maxfev=2500, adaptive=True))
        if best is None or o.fun < best.fun:
            best = o
    c1, c2, c3, (E2, rho, w) = chi2(best.x, model, curved, sn, True)
    late = np.where(Ng > -np.log(4), rho, 0)          # the last 12 billion years or so
    return dict(sn=name, model=label, x=[float(v) for v in best.x], chi2=float(best.fun), parts=[float(c1), float(c2), float(c3)],
                rho={str(z): float(np.interp(-np.log1p(z), Ng, rho)/rho[-1]) for z in (.25, .4, .5, .7, 1, 1.5, 2, 3)},
                w0=float(w[-1]), peak=float(late.max()/rho[-1]), zpeak=float(np.exp(-Ng[np.argmax(late)])-1),
                N=0 if name == 'none' else len(sn.z))


if __name__ == '__main__':
    sets = sys.argv[1].split(',') if len(sys.argv) > 1 else SETS
    jobs = [(s, m) for s in sets for m in MODELS]
    with Pool() as p:
        out = p.map(one, jobs, chunksize=1)
    path = os.path.join(HERE, 'results.jsonl')
    old = [json.loads(ln) for ln in open(path)] if os.path.exists(path) else []
    done = {(r['sn'], r['model']): r for r in old+out}       # a partial run keeps the other sets
    with open(path, 'w') as f:
        for s in SETS:
            for m in MODELS:
                if (s, m) in done:
                    f.write(json.dumps(done[s, m])+'\n')
    for r in out:
        print(f"{r['sn']:12s} {r['model']:16s} {r['chi2']:9.2f}  ", ' '.join(f'{v:.5f}' for v in r['x']))
    pick = {r['model']: r for r in out if r['sn'] == 'DES-Dovekie'}
    if pick:
        ago = np.arange(0, 12.01, .5)
        cols = [history(*unpack(pick[m]['x'], MODELS[m][0], MODELS[m][1])[:4], MODELS[m][0], *unpack(pick[m]['x'], MODELS[m][0], MODELS[m][1])[4:], ago)
                for m in ('fading curved', 'w0wa flat')]
        with open(os.path.join(HERE, 'curves.csv'), 'w') as f:
            f.write('billions_of_years_ago,push_that_only_fades_open_bubble,usual_formula_flat\n')
            for row in zip(ago, *cols):
                f.write('%.1f,%.4f,%.4f\n' % row)
