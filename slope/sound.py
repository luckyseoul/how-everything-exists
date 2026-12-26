#!/usr/bin/env python3
"""Distance sensitivity to extra free radiation. See sound.md for the fixed-redshift limitations.

The oldest light's three numbers move with the radiation, by the amounts in sky_shift.json. With held=True they stay where the standard
radiation put them, which is the earlier version of this test."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares
from scipy.special import roots_legendre

FITS = Path(__file__).resolve().parents[1]/'fits'
sys.path.insert(0, str(FITS))
from like import SN, Ib, Ic, iDM, iDH, mu, spl, vb, zb
from universe import curv

C, G = 2997.92458, 2.4728e-5   # c/H100 in Mpc, physical photon density
Y = .06/((4/11)**(1/3)*2.7255*8.617333e-5*(3.044/3)**.25)
WM, WB = np.linalg.cholesky(Ic).T, np.linalg.cholesky(Ib).T
MOVE = np.array(json.loads(Path(__file__).with_name('sky_shift.json').read_text())['planck_like']['move'])
nodes, weights = roots_legendre(48)
X, W = (nodes+1)/2, weights/2


def radiation(a, extra):
    # Same one massive neutrino approximation as fits/background.c. The new radiation
    # stays massless and does not change the mass or temperature of the known neutrinos.
    f = (1+(.3173*Y*a)**1.83)**(1/1.83)
    return G*(1+.2271*(3.044*(2+f)/3+extra))


def rulers(b, m, k, extra):
    """Rescale the CAMB rulers by sound-integral ratios at fixed z* and z_drag."""
    zs, rs, rd = [float(q(b, m)[0, 0]) for q in spl]
    astar = 1/(1+zs)

    def horizon(end, dn):
        a = X*end
        f = radiation(a, dn)+m*a+k*a*a
        return C*end*(W @ (3*(1+.75*b/G*a)*f)**(-.5))

    base = horizon(astar, 0)
    # The grid tabulates r_drag, not z_drag. Recover the upper limit from r_drag/r_star.
    drag = brentq(lambda a: horizon(a, 0)/base-rd/rs, astar, astar*1.1, xtol=2e-15)
    return zs, 1/drag-1, rs*horizon(astar, extra)/base, rd*horizon(drag, extra)/horizon(drag, 0)


def model(t, extra):
    """Evolve the late exponential, using H100 as the rate unit. The output H(1) is h."""
    b, m, k, lam, init = t    # omega_b, omega_bc, Omega_k*h², slope, initial V/(3 H100² M_Pl²)
    zs, zd, rs, rd = rulers(b, m, k, extra)

    def E(a, phi, v):
        return np.sqrt((radiation(a, extra)+m*a+k*a*a)/a**4+init*np.exp(-lam*phi)+v*v/6)

    def rhs(n, y):
        a = np.exp(n)
        phi, v, _ = y
        h = E(a, phi, v)
        return v/h, -3*v+3*lam*init*np.exp(-lam*phi)/h, 1/(a*h)

    s = solve_ivp(rhs, (-np.log(1101.), 0.), (0., 0., 0.), method='DOP853',
                  rtol=1e-10, atol=1e-12, dense_output=True)
    if not s.success:
        raise ArithmeticError(s.message)
    phi, v, end = s.y[:, -1]
    h = E(1, phi, v)

    def distance(z):
        p, u, d = s.sol(-np.log1p(z))
        return C*curv(end-d, k), C/E(1/(1+z), p, u)

    dm = distance(zs)[0]
    row = dict(extra=extra, h=h, wb=b, wbc=m, Omega_k=k/h**2, slope=lam,
               zstar=zs, zdrag_inferred=zd, rstar_Mpc=rs, rdrag_Mpc=rd, DMstar_Mpc=dm, theta=rs/dm)
    return row, distance


def fixed(saved, extra):
    """Keep the five saved parameters by shooting on the initial potential."""
    h, b, m, ok, lam = saved['x']
    t = [b, m, ok*h*h, lam]
    v = brentq(lambda y: model(t+[y], extra)[0]['h']-h, .1, .9)
    return model(t+[v], extra)[0], np.array(t+[v])


def refit(name, saved, values, held=False):
    sn = SN(name)
    if name != 'none':
        ws = np.linalg.cholesky(sn.I).T
    scale = np.array([.00015, .0008, .0007, .2, .04])
    lo = np.array([.0215, .134, -.015, 0, .1])
    hi = np.array([.023, .15, .015, 1.5, 1.2])
    _, init = fixed(saved, 0.)
    rows = []

    for extra in values:
        def residual(t, report=False):
            r, distance = model(t, extra)
            prior = WM @ (np.array([r['theta'], r['wb'], r['wbc']])-mu-(0 if held else extra)*MOVE)
            dm, dh = distance(zb)
            bao = WB @ (np.where(iDM, dm, np.where(iDH, dh, (zb*dm*dm*dh)**(1/3)))/r['rdrag_Mpc']-vb)
            supernovae = np.empty(0)
            if name != 'none':
                d = sn.m-5*np.log10((1+sn.zh)*distance(sn.z)[0])
                supernovae = ws @ (d-sn.I1@d/sn.I11)
            if not report:
                return np.concatenate((prior, bao, supernovae))
            parts = [float(z@z) for z in (prior, bao, supernovae)]
            return dict(r, parts=parts, chi2=sum(parts), change=sum(parts)-saved['chi2'])

        def fit(start, lower):
            opt = least_squares(residual, start, bounds=(lower, hi), x_scale=scale,
                                ftol=1e-10, xtol=1e-11, gtol=1e-9, max_nfev=180)
            if not opt.success:
                raise ArithmeticError(opt.message)
            return opt

        free = fit(init, lo)
        result = residual(free.x, True)
        if extra == 0 and abs(result['change']) > 5e-4:
            raise ArithmeticError(f"{name} does not recover the baseline")
        row = dict(free=result)
        if free.x[2] < 0:
            bound = lo.copy()
            bound[2] = 0.
            pos = fit(np.maximum(bound, free.x), bound)
            row['open_or_flat'] = residual(pos.x, True)
        rows.append(row)
        init = free.x
    return rows


def verify(fits, out, names, values):
    """Triple the quadrature order and restart each fit at the opposite end of the scan."""
    global X, W
    x, w = roots_legendre(144)
    X, W = (x+1)/2, w/2
    for old in out['fixed_DES-Dovekie']:
        new, _ = fixed(fits['DES-Dovekie'], old['extra'])
        if max(abs(new[k]-old[k]) for k in ('rstar_Mpc', 'rdrag_Mpc')) > 1e-7:
            raise ArithmeticError("Sound integral did not converge")
    for name in names:
        for held in (False, True):
            rev = refit(name, fits[name], values[::-1], held)
            for a, b in zip(out[name+(' held' if held else '')], rev[::-1]):
                if a.keys() != b.keys() or any(abs(a[k]['chi2']-b[k]['chi2']) > 1e-4 for k in a):
                    raise ArithmeticError(f"{name} profiles disagree between scan orders")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sets', nargs='*', default=['none', 'Union3', 'DES-Dovekie'])
    parser.add_argument('--verify', action='store_true')
    fits = {r['sn']: r for r in map(json.loads, (FITS/'results.jsonl').read_text().splitlines())
            if r['model'] == 'fading curved'}
    args = parser.parse_args()
    values = [0., .05, .1, .2, .3]
    out = {'fixed_DES-Dovekie': [fixed(fits['DES-Dovekie'], x)[0] for x in values]}
    for name in args.sets:
        out[name] = refit(name, fits[name], values)
        out[name+' held'] = refit(name, fits[name], values, True)
    if args.verify:
        verify(fits, out, args.sets, values)
    print(json.dumps(out, allow_nan=False, indent=2))
