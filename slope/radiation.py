"""Subcurvature dark radiation in units of H_end^4 (a_end/a)^4.

A second route to the tensor and scalar energies. The mode equations use a
smooth scalar-only background near the transition. This neglects interactions,
backreaction and any radiation component during production and reentry.
The result is an integral over a finite band, not a bound on the tails.

Run python3 slope/radiation.py after slope.py for a convergence check.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.interpolate import CubicSpline


def background(r):
    """Continue the smooth potential through the onset of kination without freezing epsilon."""
    if isinstance(r, dict):
        from slope import Run, Slope
        b = r['bump']
        S = Slope(r['alpha'], r['g'], b['at'], b['height'], b['width'], b['shape'])
        ref = Run(S, r['M2'], r['bubble']['out'])
    else:
        ref, S = r, r.S
    # x = ln(a/a_end), p = dphi/dx, u = ln(H/H_end). Curvature and fluids are negligible here.
    start = -26.
    phi, p = ref.y(ref.Ne+start)
    u = .5*np.log(ref.H2(ref.Ne+start))-np.log(ref.He)

    def rhs(x, y):
        phi, p, u = y
        U, dU, _ = S.U(phi)
        eps = p*p/2
        return p, -(3-eps)*(p+dU/U), -eps

    x = np.linspace(start, 11., 37001)
    sol = solve_ivp(rhs, (x[0], x[-1]), [phi, p, u], t_eval=x, method='DOP853', rtol=1e-12, atol=1e-14, max_step=.05)
    if not sol.success:
        raise ArithmeticError(sol.message)
    phi, p, u = sol.y
    j = np.searchsorted(x, 0.)
    if max(abs(p[j]+np.sqrt(2)), abs(u[j])) > 1e-5:
        raise ArithmeticError("Inconsistent end of inflation")
    aH = np.exp(x+u)
    eps = p*p/2
    U, dU, ddU = np.array([S.U(z) for z in phi]).T
    # For z = a p, (d²z/deta²)/z = (aH)^2 [2-eps + (p''+(3-eps)p')/p],
    # primes on p denote x derivatives. Eliminate both with the background equation.
    tensor = aH**2*(2-eps)
    scalar = tensor-aH**2*(3-eps)*(p*p+(2*p*dU+ddU)/U)
    return x, aH, tensor, scalar


def evolve(bg, k, kind, depth, n):
    """Propagate the canonical oscillator using a fourth-order commutator-free Magnus step."""
    x, aH, tensor, scalar = bg
    W = {'scalar': scalar, 'tensor': tensor}[kind]
    psi = CubicSpline(x, np.array([aH, W]), axis=1)
    j = np.searchsorted(x, 0.)
    target = k/depth
    if target.min() < max(aH[0], aH[-1]) or target.max() >= aH[j]:
        raise ValueError("Range does not bracket the adiabatic endpoints")
    x0 = np.interp(target, aH[:j+1], x[:j+1])
    x1 = np.interp(target, aH[j:][::-1], x[j:][::-1])

    def basis(xi):
        q, W = psi(xi)
        omega = np.sqrt(k**2-W)
        return np.sqrt(omega), q*psi(xi, 1)[1]/(4*omega**2)

    # Normalization of the positive frequency mode is 1/sqrt(omega). The conventional
    # factor 1/sqrt(2) cancels on projection. The second variable is the eta derivative.
    root, shift = basis(x0)
    v = (1/root).astype(complex)
    dv = (-1j*root**2+shift)*v
    dx = (x1-x0)/n
    d = np.sqrt(3.)/6
    lo, hi = .25-d, .25+d
    for i in range(n):
        q1, W1 = psi(x0+dx*(i+.5-d))
        q2, W2 = psi(x0+dx*(i+.5+d))
        for a, b in ((hi, lo), (lo, hi)):
            t, s = a*dx/q1, b*dx/q2
            A = t+s
            B = t*W1+s*W2-k**2*A
            # exp([[0,A],[B,0]]) exactly, valid also for imaginary frequencies.
            z = np.sqrt((A*B).astype(complex))
            C, D = np.cosh(z), np.sinh(z)/np.where(z==0, 1., z)
            D[z==0] = 1
            v, dv = C*v + A*D*dv, C*dv + B*D*v
    root, shift = basis(x1)
    beta = .5*(root*v-1j*(dv-shift*v)/root)
    return k**4*abs(beta)**2/(2*np.pi**2)


def check(bg, kmin=1e-6, kmax=40., depth=100., m=640, steps=3072):
    """Two tensor polarizations and one scalar. m log-k panels, steps in x per mode."""
    if not (0 < kmin < kmax < depth and m > 0 and m % 2 == 0 and steps > 0):
        raise ValueError("Invalid integration grid")
    k = np.geomspace(kmin, kmax, m+1)
    waves, push = [simpson(evolve(bg, k, kind, depth, steps), x=np.log(k)) for kind in ('tensor','scalar')]
    if not (np.isfinite([waves, push]).all() and min(waves, push) > 0):
        raise ArithmeticError("Invalid radiation energies")
    return float(2*waves), float(push)


def convergence(r):
    bg = background(r)
    grids = [(.005, 20., 80., 240, 1024), (.005, 20., 80., 480, 2048),
             (1e-4, 20., 80., 480, 2048), (1e-4, 40., 80., 480, 2048),
             (1e-6, 40., 100., 640, 3072), (1e-7, 40., 80., 960, 4096)]
    rows = []
    for kmin, kmax, depth, m, steps in grids:
        waves, push = check(bg, kmin, kmax, depth, m, steps)
        rows.append(dict(kmin=kmin, kmax=kmax, depth=depth, panels=m, steps=steps,
                         waves=waves, push=push, dark=waves+push))
    for a, b, tol in [(0, 1, 1e-5), (2, 3, 1e-5), (4, 5, 2e-4)]:
        if any(abs(rows[a][k]/rows[b][k]-1) > tol for k in ('waves', 'push')):
            raise ArithmeticError(f"Radiation did not converge between grids {a} and {b}")
    return rows


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', default='just enough heating')
    name = parser.parse_args().run
    runs = json.loads(Path(__file__).with_name('slope.json').read_text())['runs']
    print(json.dumps(convergence(runs[name]), indent=2, allow_nan=False))
