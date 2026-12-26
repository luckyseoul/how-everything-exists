"""Check the O(4)-invariant radial sector of the saved Euclidean bounces.

Use python3 slope/radial.py. Units of eigenvalues are M2, with V = M2 U.
We use only the KLT Hamiltonian reduction, equations (27) to (34) in
Koehn, Lavrelashvili & Lehners, https://arxiv.org/abs/1504.04334.
The count concerns one reduced operator. It does not cover nonspherical
perturbations, resolve the gravitational path integral, provide the
prefactor, or exclude a different bounce with smaller action.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

from bounce import refine
from slope import Slope


def coefficients(S, y):
    """r, Q and the radial potential of eq. (29). The last two terms of
    the ODE state are action integrals and do not enter the operator."""
    ph, v, r, dr = y[:4]
    if np.ndim(ph):
        _, d, dd = np.array([S.U(p) for p in ph]).T
    else:
        _, d, dd = S.U(ph)
    q = 1-(r*v)**2/6
    if np.min(q) <= 0:
        raise ValueError('KLT kinetic factor is nonpositive')
    u = (dd+2*v*v)/q+(6*(dr*v)**2+(r*d)**2-5*r*dr*v*d)/(3*q*q)
    return r, q, u


def low_pair(r, q, u, dx):
    """Cell-centred flux discretization of -(r³ f'/Q)' + r³ u f = λ r³ f.
    r and q alternate centre, face, centre. Both outer fluxes vanish for
    regular modes. Divide on both sides by the square root of the mass matrix.
    """
    w = r[::2]**3
    edge = r[1::2]**3/q[1::2]/dx**2
    diag = u[::2]+(np.r_[0., edge]+np.r_[edge, 0.])/w
    sub = -edge/np.sqrt(w[1:]*w[:-1])
    return eigh_tridiagonal(diag, sub, eigvals_only=True, select='i', select_range=(0, 1))


def benchmark(n):
    """Unit four-sphere. Shift scalar harmonics by -2 to straddle zero."""
    grid = np.arange(1, 2*n)*np.pi/(2*n)
    pair = low_pair(np.sin(grid), np.ones_like(grid), np.full_like(grid, -2.), np.pi/n)
    if not np.allclose(pair, [-2., 2.], rtol=1.e-5, atol=1.e-6):
        raise RuntimeError('Four-sphere spectrum check failed')


def spectrum(S, halves, n):
    left, right = halves
    cut = left.t[-1]
    total = cut+right.t[-1]
    t = np.arange(1, 2*n)*total/(2*n)
    if t[0] < max(left.t[0], right.t[0]):
        raise ValueError('Grid extends into a missing cap')
    y = np.column_stack((left.sol(t[t <= cut]), right.sol(total-t[t > cut])))
    # In the second half, v and dr are both reversed. The operator only uses
    # their squares or product, which are unchanged.
    r, q, u = coefficients(S, y)
    return low_pair(r, q, u, total/n), float(q.min())


def nodes(S, halves, pole):
    """Independent zero-energy shooting check in flux form. Count zeros
    from the regular pole up to two start radii from the far pole.
    """
    left, right = halves
    cut = left.t[-1]
    total = cut+right.t[-1]

    def ode(t, f):
        point = left.sol(t) if t <= cut else right.sol(total-t)
        r, q, u = coefficients(S, point)
        return q*f[1]/r**3, r**3*u*f[0]

    def zero(t, f):
        return f[0]

    a = left.t[0]
    dd = S.U(pole)[2]
    result = solve_ivp(ode, (a, total-2*right.t[0]), [1+dd*a*a/8, dd*a**4/4],
                       method='DOP853', rtol=1e-9, atol=1e-14, events=zero, max_step=total/250)
    if not result.success:
        raise RuntimeError('Zero-energy shooting failed')
    return len(result.t_events[0])


def check(run):
    bump = run['bump']
    slope = Slope(run['alpha'], run['g'], bump['at'], bump['height'], bump['width'], bump['shape'])
    data = []

    def inspect(S, halves):
        data.extend(halves)

    b = refine(slope, run['bubble'], inspect=inspect)
    coarse, _ = spectrum(slope, data, 4096)
    mid, _ = spectrum(slope, data, 8192)
    fine, qmin = spectrum(slope, data, 16384)
    count = nodes(slope, data, b['out'])
    change = np.max(np.abs(mid-fine))
    if not (count == 1 and fine[0] < -10*change and fine[1] > 10*change
            and change < 1e-4 and change < np.max(np.abs(coarse-mid))/2):
        raise RuntimeError('Radial count or grid check failed')
    return dict(min_Q=qmin, lowest=fine.tolist(), max_change=float(change), nodes=count)


if __name__ == '__main__':
    benchmark(1024)
    runs = json.loads(Path(__file__).with_name('slope.json').read_text())['runs']
    results = {}
    for name, run in runs.items():
        result = check(run)
        print(name, json.dumps(result), flush=True)
        results[name] = dict(result, inputs=[run[k] for k in ('alpha','g','M2','bump')]+[run['bubble']['out']])
    Path(__file__).with_name('radial.json').write_text(json.dumps(results,indent=1,allow_nan=False)+'\n')
