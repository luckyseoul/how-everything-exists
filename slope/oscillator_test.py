"""Independent adaptive time integration for the short-mode propagator.

Compare the occupation at fixed momenta on the *same* tabulated background
using conformal time and real phase-space variables. Also check a free mode.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

import radiation


def single(background, k, kind, depth):
    x, aH, tensor, scalar = background
    q = CubicSpline(x,aH)
    W = CubicSpline(x,scalar if kind=='scalar' else tensor)

    def edge(x):
        return q(x)-k/depth

    first, last = brentq(edge,x[0],0), brentq(edge,0,x[-1])

    def state(x):
        omega = np.sqrt(k*k-W(x))
        return omega, W(x,1)*q(x)/(4*omega**2)

    def rhs(t,y):
        x,u,v,a,b = y
        force = W(x)-k*k
        return q(x),a,b,force*u,force*v

    def stop(t,y):
        return y[0]-last
    stop.terminal = True
    w,g = state(first)
    amp = (2*w)**(-.5)
    sol = solve_ivp(rhs,(0,10*depth/k),[first,amp,0,g*amp,-w*amp],method='DOP853',
                    rtol=2e-11,atol=1e-13,events=stop)
    if sol.status != 1:
        raise ArithmeticError(sol.message)
    _,u,v,a,b = sol.y[:,-1]
    w,g = state(last)
    occupation = (w*w*(u*u+v*v)+(a-g*u)**2+(b-g*v)**2)/(2*w)-.5
    return occupation*k**4/(2*np.pi**2)


if __name__ == '__main__':
    row = json.loads(Path(__file__).with_name('slope.json').read_text())['runs']['just enough heating']
    bg = radiation.background(row)
    k = np.array([.0001,.003,.05,.25,.6,1.,2.,4.])
    for kind in ('scalar','tensor'):
        adaptive = np.array([single(bg,v,kind,100.) for v in k])
        fixed = radiation.evolve(bg,k,kind,100.,3072)
        error = np.max(abs(adaptive-fixed)/np.maximum(abs(fixed),1e-6))
        print(kind,'maximum scaled energy error',error)
        if not error < 1e-4:
            raise ArithmeticError('Adaptive and fixed-grid energies disagree')
    free = (*bg[:2],np.zeros_like(bg[2]),np.zeros_like(bg[3]))
    if not np.max(abs(radiation.evolve(free,k,'scalar',100.,3072))) < 1e-18:
        raise ArithmeticError('Spurious particles in a free mode')
