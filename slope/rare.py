"""Tail tests at fixed final backgrounds. See rare.md."""
from contextlib import contextmanager
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from unittest.mock import patch
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

import lattice
import thermal

SETTLED = json.loads((lattice.HERE/'weak.json').read_text())['settled']
L = 32.
CUT = 3.6
NREF = 48


def frequency(n, j):
    s = np.sin(j*np.pi/n)**2
    return np.sqrt((4/(L/n)**2)*np.sum(s*(1+s/3), axis=0))


@lru_cache(None)
def direction(xi):
    """Free linear field at x=1.4, smoothed at radius 1, at the origin.

    Normalize its two real, even Fourier weights to unit norm on the
    entire source cube. This makes the projection a unit Gaussian.
    """
    _, bg, _, _ = lattice.background()
    m = 2*int(np.floor(CUT*L/(2*np.pi))) + 1
    j = np.rint(np.fft.fftfreq(m)*m).astype(int)
    J = np.array(np.meshgrid(j, j, j, indexing='ij'))
    k2 = (2*np.pi/L)**2*np.sum(J*J, axis=0)
    keep = (k2>0) & (k2<=2.1**2)
    k = np.linspace(.19, 2.11, 401)
    modes, _ = lattice.modes(xi, .95*2*np.pi/L, CUT+.01)
    a, b = modes(k).T
    y = np.array([[a, np.zeros_like(a)], [b, .5/a]])

    def rhs(x, z):
        q, A = bg(x)
        u, v = z.reshape(y.shape)
        return np.array([v/q, -(k*k+(6*xi-1)*A)*u/q]).ravel()

    sol = solve_ivp(rhs, (0., 1.4), y.ravel(), t_eval=[1.4], method='DOP853',
                    rtol=2e-10, atol=1e-12)
    if not sol.success:
        raise ArithmeticError(sol.message)
    weights = CubicSpline(k, sol.y[:,0].reshape(y.shape)[0], axis=1)(frequency(NREF, J[:,keep]))
    weights *= np.exp(-.5*k2[keep])
    weights /= np.linalg.norm(weights)
    return J[:,keep], keep, weights, modes


@contextmanager
def conditioned(target):
    """For a single process, fix one projection before the gauge constraint."""
    original = lattice.sample
    info = {}

    def sample(xi, n, length, cut, seed, nc):
        if length != L or cut != CUT or nc != 4:
            raise ValueError('Unexpected source grid')
        f, v, vacuum, err = original(xi, n, length, cut, seed, nc)
        J, keep, weights, modes = direction(xi)
        rng = np.random.default_rng(seed)
        old = np.array([np.fft.fftn(rng.normal(size=keep.shape),norm='ortho')[keep]
                        for _ in range(2)])
        projection = np.sum(weights*old)
        shift = (target-projection.real)*weights
        new = old+shift
        if abs(np.sum(weights*new)-target)>1e-11 or abs(projection.imag)>1e-12:
            raise ArithmeticError('Bad projection')
        # Only the sampled first real component is changed, before thermal.initial
        # removes uniform charge and solves for the initial electric field.
        k = frequency(n, J)
        a, b = modes(k).T
        grid = np.zeros((n,n,n), complex)
        for out, change in ((f, a*shift[0]), (v, b*shift[0]+.5*shift[1]/a)):
            grid[tuple(J)] = change
            corr = np.fft.ifftn(grid,norm='forward')/L**1.5
            if np.max(abs(corr.imag))>1e-12:
                raise ArithmeticError('Complex correction')
            out[0,2:-2,2:-2,2:-2] += corr.real
        # Recover the whitened draws from the actual arrays as a check on
        # lattice.sample's RNG call order and FFT normalization.
        F, V = [L**1.5*np.fft.fftn(z[0,2:-2,2:-2,2:-2], norm='forward')[tuple(J)]
                for z in (f, v)]
        recovered = np.array([F/a, 2*a*(V-b*F/a)])
        if np.max(abs(recovered-new))>1e-10:
            raise ArithmeticError('Incorrect source draws')
        vacuum += np.sum(k*(abs(new)**2-abs(old)**2))/(4*L**3)
        info.update(original=float(projection.real), target=target)
        return f, v, vacuum, err

    lattice.sample = sample
    try:
        yield info
    finally:
        lattice.sample = original


def test(xi, target, seed=73, n=NREF, dt=.02, threshold=4., end=2.1):
    thermal.use_history(xi)
    with conditioned(target) as info:
        out = thermal.test(n=n, L=L, cut=CUT, seed=seed, xi=xi, dt=dt,
                           threshold=threshold, end=end, mt=171.3, mh=125.2)
    return dict(out, xi=xi, **info)


def screened(xi, target, y, states, dt=.01, end=2.1):
    """Reuse the fixed nine-channel gas solver at the chosen xi on its own row."""
    import screening
    thermal.use_history(xi)
    params = dict(n=NREF, L=L, cut=CUT, seed=73, xi=xi, end=end, mt=171.3, mh=125.2)
    # screening.run reads its settings from thermal.case and normally assumes
    # xi=5 inside thermal.initial as well. Set both, then restore on return.
    with (conditioned(target) as info,
          patch.object(thermal, 'case', {'field': {'params': params}}),
          patch.object(thermal, 'initial', partial(thermal.initial, xi=xi))):
        out = screening.run(y, states, dt)
    return dict(out, **params, **info, threshold=4., channels=9., g=.55)


def controls(xi, target):
    for y, states in ((0., 90), (.03, 90), (.5, 12)):
        yield screened(xi, target, y, states)
    yield test(xi, target-2.)
    if xi == 4.:
        # This smaller projection still crosses the first zero on the
        # reference grid. Check for a later excursion on a finer mesh.
        yield test(xi, target-2., n=64)


CASES = ((4.5, 8.), (4., 14.))
# Mesh, maximum time step, amplitude stop in units of the first quartic zero.
CHECKS = {'reference': (48, .01, 4.), 'finer': (64, .01, 4.),
          'early': (48, .02, 2.), 'half': (48, .005, 4.), 'double': (48, .02, 4.)}


def report(case, tests, comparisons):
    xi, target = case
    checks = {(r['n'], r['dt'], r['threshold']): r for r in tests}
    if set(checks) != set(CHECKS.values()) or len(tests) != len(CHECKS):
        raise ValueError('Unexpected solver grid')
    rows = {name: checks[key] for name, key in CHECKS.items()}
    gas = dict(zip(('no response', 'light', 'all top'), comparisons[:3], strict=True))
    smaller = {str(r['n']): r for r in comparisons[3:]}
    if set(smaller) != ({'48', '64'} if xi == 4. else {'48'}):
        raise ValueError('Missing control for smaller patch')
    if [(r['y'], r['states']) for r in gas.values()] != [(0.,90),(.03,90),(.5,12)]:
        raise ValueError('Unexpected gas settings')
    for expected, group in ((target, tests+comparisons[:3]), (target-2., comparisons[3:])):
        for r in group:
            if r['xi'] != xi or r['target'] != expected:
                raise ValueError('Wrong conditional sample')
            if r['gauss']>1.e-9 or r['energy_error']>.02:
                raise ArithmeticError('Excess charge or energy error')
    ref = rows['reference']
    if any(('stop' in r) != ('stop' in ref) or
           abs(r.get('stop',0.) - ref.get('stop',0.)) > .01
           for r in (rows['finer'], rows['half'])):
        raise ArithmeticError('Stop sensitive to mesh or time step')
    return dict(xi=xi, mt=171.3, mh=125.2, H_end_GeV=SETTLED[str(xi)]['run']['H_end_GeV'],
                conditioned=rows, smaller=smaller, gas=gas)


def campaign(case):
    xi, target = case
    tests = [test(xi, target, n=n, dt=dt, threshold=threshold)
             for n, dt, threshold in CHECKS.values()]
    return report(case, tests, list(controls(xi, target)))


def save(results):
    data = {str(r['xi']): r for r in results}
    (lattice.HERE/'rare.json').write_text(json.dumps(data, indent=1, allow_nan=False)+'\n')


if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        save(pool.map(campaign, CASES))
