#!/usr/bin/env python3
"""How much of a twist the light from nearer galaxies should carry, if our push is what twists the oldest light.

The oldest light may arrive with its direction of vibration turned by about 0.28 degrees. A slowly moving field that light can feel
would do that, by an amount set by how far the field has moved since the light left. We know how far our push has moved, so the
share for light from any distance follows, with no new number. It needs a new touch between the push and light, and that touch has
to tell left from right, which nothing in our slope does.

Uses the two finished histories in weak.json. Writes twist.json. Run: python3 slope/twist.py
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
PLANCK = 2.435323e18                                  # reduced Planck mass, GeV
TWIST, LIMIT = .277, 6.3e-13                          # degrees (ACT with Planck), and the X-ray limit on the touch, per GeV (arXiv:2109.03261)
AT = (.1, .5, 1, 2, 3, 10)


def history(row):
    F, R = row['fit'], row['run']
    h, lam, Ok = F['h'], R['lam'], F['Omega_k']
    Or = 4.184e-5/h**2*(1+.2271*(3.044+F['extra']))/(1+.2271*3.044)
    Om = (F['wbc']+.0006442)/h**2                     # one 0.06 eV neutrino, counted as matter

    def step(N, y, V0):
        ph, u = y                                     # u = how fast the field moves per e-fold, in reduced Planck units
        V, bare = V0*math.exp(lam*ph), (Om*math.exp(-3*N), Or*math.exp(-4*N), Ok*math.exp(-2*N))
        H2 = (sum(bare)+V)/(1-u*u/6)
        return [u, -(3-(3*bare[0]+4*bare[1]+2*bare[2]+u*u*H2)/(2*H2))*u-3*lam*V/H2]

    def go(v):
        s = solve_ivp(step, (-math.log(1101), 0), [0, 0], args=(math.exp(v),), rtol=1e-10, atol=1e-13, dense_output=True)
        ph, u = s.y[:, -1]
        V = math.exp(v+lam*ph)
        return s, (Om+Or+Ok+V)/(1-u*u/6), V, u
    v = brentq(lambda q: go(q)[1]-1, math.log(.3), math.log(1.6), xtol=1e-13)
    s, H2, V, u = go(v)

    def ago(z):
        def pace(a):
            ph, u = s.sol(math.log(a))
            return math.sqrt((Om/a**3+Or/a**4+Ok/a**2+math.exp(v+lam*ph))/(1-u*u/6))
        return quad(lambda a: 1/(a*pace(a)), 1/(1+z), 1)[0]*977.79222/(100*h)
    full = s.y[0, -1]
    touch = 2*math.radians(TWIST)/abs(full)/PLANCK
    K = u*u/6*H2
    return dict(moved=abs(full), moved_in_the_full_run=abs(R['field']['today']-R['field']['frozen']), w=(K-V)/(K+V), w_in_the_full_run=R['w'],
                touch_needed=touch, limit_over_need=LIMIT/touch,
                share={str(z): float((full-s.sol(-math.log1p(z))[0])/full) for z in AT}, billions_of_years_ago={str(z): float(ago(z)) for z in AT})


if __name__ == '__main__':
    rows = json.loads((HERE/'weak.json').read_text())['settled']
    out = {k: history(rows[k]) for k in ('4.5', '4.0')}
    # Adding up the measurements, in degrees: the oldest light, then 16,649 double radio galaxies, then the larger radio sample both ways
    sky, few, many, plain, one = (.277, .057), (.48, .35), (.09, .16), (-.15, .20), (.200, math.hypot(.036, .064))

    def add(*m):
        w = [s**-2 for _, s in m]
        return sum(a*b for (a, _), b in zip(m, w))/sum(w), sum(w)**-.5
    out['sigma'] = {k: float(add(*m)[0]/add(*m)[1]) for k, m in {
        'oldest light': [sky], 'with the radio galaxies': [sky, few], 'with the larger sample too': [sky, few, many], 'the same, unweighted': [sky, few, plain],
        'radio alone': [few, many], 'one calibration for both telescopes': [one]}.items()}
    out['weight_of_the_radio_galaxies'] = float(few[1]**-2/(few[1]**-2+sky[1]**-2))
    print(json.dumps(out, indent=1))
    (HERE/'twist.json').write_text(json.dumps(out, indent=1)+'\n')
