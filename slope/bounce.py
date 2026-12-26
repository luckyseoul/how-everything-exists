"""Check a candidate one-crossing Coleman–De Luccia solution from both poles.

Use python3 slope/bounce.py to check every saved run. The initial guesses
come from slope.py. Each pole is regular by construction. We match the two
solutions where the Euclidean radius stops growing. This checks one branch.
It does not establish uniqueness, count negative modes or compute a decay rate.
For examples of multiple branches see Rajantie & Stopyra, arXiv:1707.09175.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root


def refine(S, seed, start=1e-5, tol=1e-11, inspect=None):
    """Return corrected pole fields, action times M2 and numerical diagnostics.

    Time and radius are rescaled by sqrt(M2) for V = M2 U. Each half uses an
    increasing radius, so the field velocities must be opposite at the join.
    """
    top, sky = seed['top'], seed['sky']
    if not (S.U(top)[2] < 0 < S.U(sky)[2] and S.U(top)[0] > S.U(sky)[0] > 0):
        raise ValueError('Need a barrier and a positive false minimum')

    def equations(t, y):
        ph, v, r, dr, _, _ = y
        U, dU, _ = S.U(ph)
        return v, dU-3*dr*v/r, dr, -r*(v*v+U)/3, r**3*U, r

    def equator(t, y):
        return y[3]
    equator.terminal = True
    equator.direction = -1

    def half(pole, dense=False):
        U, dU, _ = S.U(pole)
        t = start
        # The last two variables include the polar caps in ∫r³U dt and ∫r dt.
        y = [pole+dU*t*t/8, dU*t/4, t-U*t**3/18, 1-U*t*t/6,
             U*t**4/4, t*t/2-U*t**4/72]
        sol = solve_ivp(equations, (t, 8/np.sqrt(S.U(top)[0]/3)), y, method='DOP853',
                        rtol=tol, atol=tol/100, events=equator, dense_output=dense)
        if sol.status != 1:
            raise RuntimeError('No equator found')
        return sol if dense else sol.y[:, -1]

    def mismatch(poles):
        a, b = map(half, poles)
        return a[0]-b[0], a[1]+b[1]

    answer = root(mismatch, [seed['out'], seed['far']], tol=1e-12)
    lo, hi = answer.x
    if not answer.success or not lo < top < hi < sky:
        raise RuntimeError('Could not match the two sides of the barrier')
    halves = [half(p, True) for p in answer.x]
    a, b = [s.y[:, -1] for s in halves]
    join = max(abs(a[0]-b[0]), abs(a[1]+b[1]), abs(a[2]-b[2]))
    x, y = [s.sol(np.linspace(start, s.t[-1], 1001)) for s in halves]
    y[[1, 3]] *= -1
    ph, v, r, dr, _, _ = np.hstack((x, y[:, -2::-1]))
    U = np.array([S.U(p)[0] for p in ph])
    constraint = np.max(abs(dr**2-1-r**2/3*(v**2/2-U)))
    crossings = np.count_nonzero(np.diff(ph > top))
    if crossings != 1 or v.min() <= 0 or r.min() <= 0:
        raise RuntimeError('Candidate is not a monotone single crossing')

    # On shell, (r² dr/dt)′ = 2r − r³U. End terms vanish at the poles,
    # so both expressions for the reduced action have to agree.
    volume, radius = a[4]+b[4], a[5]+b[5]
    background = 24*np.pi**2/S.U(sky)[0]
    action = background-2*np.pi**2*volume
    alternate = background+4*np.pi**2*(volume-3*radius)
    hm = background-24*np.pi**2/S.U(top)[0]
    if not (action > 0 and join < 1e-8 and constraint < 1e-8 and abs(action-alternate) < 1e-7):
        raise RuntimeError('Euclidean match, constraint or action check failed')
    if inspect is not None:
        inspect(S, halves)
    return dict(seed, out=float(lo), far=float(hi), rarity=float(action),
                hawking_moss=float(hm), crossings=int(crossings), join_error=float(join),
                constraint_error=float(constraint), action_error=float(abs(action-alternate)))


if __name__ == '__main__':
    from slope import Slope

    runs = json.loads(Path(__file__).with_name('slope.json').read_text())['runs']
    for name, run in runs.items():
        bump = run['bump']
        potential = Slope(run['alpha'], run['g'], bump['at'], bump['height'], bump['width'], bump['shape'])
        seed = run['bubble']
        refined = refine(potential, seed)
        repeat = refine(potential, seed, start=1e-4, tol=3e-12)
        if (abs(refined['out']-seed['out']) > 1e-8 or
                max(abs(refined[k]-repeat[k]) for k in ('out', 'far', 'rarity')) > 1e-8):
            raise RuntimeError('Unstable launch field or action in '+name)
        print(f"{name}: B = {refined['rarity']/run['M2']:.8g}, "
              f"B_HM = {refined['hawking_moss']/run['M2']:.8g}, "
              f"join = {refined['join_error']:.2g}, constraint = {refined['constraint_error']:.2g}")
