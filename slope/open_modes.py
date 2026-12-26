#!/usr/bin/env python3
"""Subcurvature modes in a unit open universe on the saved single-field backgrounds.

Run next to slope.py. See open_modes.md for the vacuum choice, checks and limitations.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

import slope as base

HERE = Path(__file__).resolve().parent
NAMES = ('just enough heating', 'a bump twice as wide', 'a bump ten times taller and five times wider',
         'a bump with long skirts')
SAMPLES = np.array([2, 3, 5, 10, 20, 30])


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def background(run, spacing):
    """Tabulate u = 1/(aH), d = dphi/dN, s = d ln|d|/dN for the first modes."""
    end = min(run.N0+26., run.Ne)
    grid = np.linspace(run.N0, end, int(np.ceil((end-run.N0)/spacing))+1)
    # Evolve ln(-d) so a tiny speed near the exit retains relative precision.
    def rolling(N, y):
        U, U1, _ = run.S.U(y[0])
        v = -np.exp(y[1])
        c = np.exp(-2*N)
        H2 = (run.M2*U+3*c)/(3.-.5*v*v)
        return [v, -(3.-.5*v*v-c/H2)-run.M2*U1/H2/v]
    ph0, d0 = run.y(run.N0)
    sol = solve_ivp(rolling, (run.N0, end), [ph0, np.log(-d0)], method='DOP853',
                    rtol=1.e-12, atol=1.e-14, max_step=.1, t_eval=grid)
    require(sol.success, sol.message)
    ph, d = sol.y[0], -np.exp(sol.y[1])
    require(np.max(abs(run.y(grid)[0]-ph)) < 2.e-7, 'background mismatch')
    U, U1, _ = np.array([run.S.U(v) for v in ph]).T
    c = np.exp(-2*grid)
    h2 = (run.M2*U+3*c)/(3-.5*d*d)
    u = np.sqrt(c/h2)
    s = -(3-.5*d*d-u*u)-run.M2*U1/h2/d
    return CubicSpline(grid, np.stack([u, d, s], axis=1), extrapolate=False)


def propagate(bg, p, start, end, tol, other=False):
    """Use N = ln(a) as the clock. Harmonics obey -Laplacian = p^2+1 for scalars."""
    p = np.asarray(p)
    K = p*p+4.
    u, d, s = bg(start)
    e = d*d/2.
    a = np.exp(start)
    A = 1.+s*K/(K-e)
    Z = a*d*np.sqrt(K/(K-e))
    # v=ZR and ah start as positive-frequency plane waves in conformal time.
    R = 1./(np.sqrt(2*p)*Z)
    Rn = -(A+1j*p*u)*R
    h = 1./(np.sqrt(2*p)*a)
    hn = -(1.+1j*p*u)*h
    if other:
        # White et al. (11)-(12). w=q'+(phi''/phi')q, prime here denotes conformal time.
        # Independent asymptotic normalization from Garriga et al. (4.18).
        q = 1./np.sqrt(2*p*K)
        w = (2.-1j*p)*q
        state = np.array([q, w])
    else:
        state = np.array([R, Rn, h, hn])

    def rhs(N, state):
        u, d, s = bg(N)
        e = d*d/2.
        eps = e+u*u
        if other:
            q, w = state.reshape(2, -1)
            L = 1.-eps+s
            return np.concatenate([u*w-L*q, L*w+(e/u-u*K)*q])
        # Handley (12), (27)-(28), or White et al. (10), (16)-(18).
        R, Rn, h, hn = state.reshape(4, -1)
        A = 1.+s*K/(K-e)
        return np.concatenate([Rn, -(1.-eps+2*A)*Rn-u*u*(p*p+3.+2*A)*R,
                               hn, -(3.-eps)*hn-u*u*(p*p+1.)*h])

    sol = solve_ivp(rhs, (start, end), state.ravel(), method='DOP853', rtol=tol,
                    atol=1.e-30, max_step=.1)
    require(sol.success, sol.message)
    final = sol.y[:, -1].reshape(state.shape)
    power = p**3/(2*np.pi**2)
    if other:
        u, d, _ = bg(end)
        q, w = final
        R = -(.5*d*d*q/u+w)/(np.exp(end)*d)
        return power*abs(R)**2
    R, _, h, _ = final
    return power*abs(R)**2, 8*power*abs(h)**2


def test_tensor():
    """Open de Sitter with H^2=1+a^(-2). The scalar is a spectator for this test."""
    def ds(N):
        return (1./np.sqrt(1.+np.exp(2*N)), -1.e-16, 0.)
    p = np.array([2., 7., 21.])
    end = 10.
    _, tensor = propagate(ds, p, -9., end, 1.e-10)
    exact = 2./np.pi**2*p**2/(1.+p**2)*(1.+(1.+p**2)*np.exp(-2*end))
    delta = max(abs(tensor/exact-1.))
    require(delta < 1.e-6, 'de Sitter tensor mismatch')
    return delta


def evaluate(row, fit, wbc):
    """Reconstruct the actual fitted trajectory, not an independent slow-roll model."""
    b = row['bump']
    require(abs(b['at']-row['bubble']['at']) < 1.e-10 and
            abs(row['field']['out']-row['bubble']['out']) < 1.e-10, 'inconsistent exit')
    model = base.Slope(row['alpha'], row['g'], b['at'], b['height'], b['width'], b['shape'])
    run = base.Run(model, row['M2'], row['bubble']['out'])
    H0 = fit['h']*base.H100
    fut = base.later(run, H0, wbc, row['heat'], row['dark'])
    a0 = np.exp(fut['today'])
    P, T = base.ripples(run, a0, base.PIVOT)
    err = dict(log_As=np.log(P/base.AS), log_H=np.log(fut['H']/H0),
               log_radius=np.log(a0*H0*np.sqrt(fit['curve'])),
               log_lambda=np.log(model.smooth(fut['field'])[1]/fit['lam']))
    require(max(map(abs, err.values())) < .0003, 'input mismatch '+str(err))
    require(abs(T/P-row['waves']) < 1.e-7, 'inconsistent pivot tensor power')
    p = SAMPLES*(a0*H0/3.2)
    reference = P*(p/(base.PIVOT*a0))**(row['tilt']-1.)
    start, end = run.N0, run.N0+21.
    bg = background(run, .002)
    require(np.max(p)*bg(end)[0] < .001, 'modes not frozen')
    scalar, tensor = propagate(bg, p, start, end, 1.e-10)
    parallel = propagate(bg, p, start, end, 1.e-10, other=True)
    repeat, tensor2 = propagate(background(run, .004), p, start+np.log(2.), end-1., 1.e-9)
    checks = dict(second_equation=max(abs(parallel/scalar-1.)), shifted_start=max(abs(repeat/scalar-1.)),
                  tensor_repeat=max(abs(tensor2/tensor-1.)))
    require(max(checks.values()) < 1.e-5, 'mode check failed '+str(checks))
    # Largest possible change due to the continuum reflection term of (4.18).
    bound = 2./np.expm1(np.pi*p.min())
    return dict(reflection_bound=bound, input=dict(bump=b, alpha=row['alpha'], g=row['g'], M2=row['M2'], out=row['bubble']['out'],
                           heat=row['heat'], dark=row['dark'], tilt=row['tilt']), residuals=err, checks=checks,
                p=p.tolist(), scalar_over_power_law=(scalar/reference).tolist(),
                tensor_over_pivot=(tensor/T).tolist(),
                scalar_over_flat=(scalar/reference/np.array([row['largest'][str(i)] for i in SAMPLES])).tolist())


if __name__ == '__main__':
    data = json.loads((HERE/'slope.json').read_text())
    best = next(r for r in map(json.loads, (HERE.parent/'fits'/'results.jsonl').read_text().splitlines())
                if (r['sn'], r['model']) == ('DES-Dovekie', 'fading curved'))
    wbc = best['x'][2]
    out = dict(fit=data['fit'], wbc=wbc, samples=SAMPLES.tolist(), tensor_test=test_tensor(), runs={})
    for name in NAMES:
        r = evaluate(data['runs'][name], data['fit'], wbc)
        print(name, np.round(r['scalar_over_power_law'], 5), r['checks'], flush=True)
        out['runs'][name] = r
    (HERE/'open_modes.json').write_text(json.dumps(out, indent=1, allow_nan=False)+'\n')
