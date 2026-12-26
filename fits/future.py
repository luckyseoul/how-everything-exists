#!/usr/bin/env python3
"""Run the fits forward: how does this universe end if the push only fades?

Takes the best fits as they stand, picks up the field where it is today and follows it onward in time. Reports how the push
fades, when galaxies outside our own group drop out of reach, how many more times the oldest light will hit a loose electron,
and how soon a floor below zero would pull everything back together. Writes future.json. Takes a few seconds.
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq

from universe import HERE

NG, MNU, SIGMA_T, C = 2.7255, .06, 6.6524587e-25, 2.99792458e10     # sky temperature (K), eV, cm^2, cm/s
PHOTONS = 410.7                                                      # oldest light today, per cubic centimeter
GYR, MPC_LY = 977.792, 3.2615638                                     # (km/s/Mpc)^-1 in Gyr; millions of light-years in a Mpc
NEAR, CLUSTER = 3.6, 16.5                                            # Mpc: the nearest groups outside our own, and the Virgo cluster
SET = 'DES-Dovekie'


class Universe:
    """Same contents and the same field equation as background.c, with today at t = 0 and time in units of 1/H0."""

    def __init__(self, x, share=0., constant=False):
        self.h, wb, wbc, self.Ok = x[:4]
        self.lam = 0. if constant else x[4]
        h2 = self.h**2
        self.Og, self.Om = 2.4728e-5/h2, wbc/h2
        self.On = self.Og*.2271*3.044
        self.y1 = MNU/((4/11)**(1/3)*NG*8.617333e-5*(3.044/3)**.25)
        self.wb = wb
        Ode = 1-self.S(1.)[0]-self.Ok
        self.floor = Ode if constant else share*Ode
        self.Ode = Ode
        if constant:
            self.V0, self.ph, self.v = 0., 0., 0.
            return
        N = -np.log(1101.)

        def run(V0):
            s = solve_ivp(lambda n, y: self.dN(n, y, V0), (N, 0), [0., 0.], rtol=1e-9, atol=1e-12)
            return s.y[:, -1]

        def miss(V0):
            ph, p = run(V0)
            return self.E2(1., ph, p, V0)-1
        top = Ode-self.floor
        self.V0 = brentq(miss, (1-1e-9)*top, 12*top, xtol=1e-12)         # it only runs down, so it started at least this high
        ph, p = run(self.V0)
        self.ph, self.v = ph, p                                      # p = dphi/dlna = dphi/dt today, because H = 1

    def S(self, a):
        """Light, neutrinos and matter, and how that total changes with ln a. The curve is left out."""
        y = self.y1*a
        u = (.3173*y)**1.83
        f = (1+u)**(1/1.83)
        df = (1+u)**(1/1.83-1)*u
        nu = self.On/3*(2+f)/a**4
        g, m = self.Og/a**4, self.Om/a**3
        return g+nu+m, -4*(g+nu)+self.On/3*df/a**4-3*m

    def E2(self, a, ph, p, V0):
        return (self.S(a)[0]+self.Ok/a**2+V0*np.exp(-self.lam*ph)+self.floor)/(1-p*p/6)

    def dN(self, n, y, V0):
        a, (ph, p) = np.exp(n), y
        V = V0*np.exp(-self.lam*ph)
        e2 = self.E2(a, ph, p, V0)
        de2 = self.S(a)[1]-2*self.Ok/a**2-e2*p*p
        return [p, -(3+.5*de2/e2)*p+3*self.lam*V/e2]

    def push(self, ph, v):
        return v*v/6+self.V0*np.exp(-self.lam*ph)+self.floor

    def forward(self, gyr):
        """Follow a, its speed, the field and its speed for this many billion years, or until everything falls back together."""
        def f(t, y):
            a, ad, ph, v = y
            V = self.V0*np.exp(-self.lam*ph)
            s, ds = self.S(a)
            return [ad, a*(s+.5*ds-v*v/3+V+self.floor), v, -3*ad/a*v+3*self.lam*V]
        crunch = lambda t, y: y[0]-.1  # switch clocks before the final singularity
        crunch.terminal = True
        turn = lambda t, y: y[1]
        turn.direction = -1
        return solve_ivp(f, (0, gyr*100*self.h/GYR), [1., 1., self.ph, self.v], method='DOP853', rtol=1e-10, atol=1e-12,
                         dense_output=True, events=[crunch, turn], max_step=np.inf)

    def age(self):
        """Billions of years from the start to today."""
        if not self.lam:
            f = lambda n, y: [1/np.sqrt(self.S(np.exp(n))[0]+self.Ok*np.exp(-2*n)+self.floor)]
            return self.gyr(solve_ivp(f, (-20, 0), [0.], rtol=1e-9, atol=1e-13).y[0, -1])
        f = lambda n, y: self.dN(n, y[:2], self.V0)+[1/np.sqrt(self.E2(np.exp(n), y[0], y[1], self.V0))]
        return self.gyr(solve_ivp(f, (-20, 0), [0., 0., 0.], rtol=1e-9, atol=1e-13).y[2, -1])

    def gyr(self, t):
        return t*GYR/(100*self.h)


def fate(u):
    s = u.forward(3e4 if u.V0 and not u.floor > 0 else 1.5e3)       # a floor or a constant push grows space so fast that less time is plenty
    if not s.success:
        raise RuntimeError(s.message)
    if len(s.t_events[1]) and not len(s.t_events[0]):
        raise RuntimeError("Only a turnaround was reached. Extend the integration.")
    if len(s.t_events[1]):                                           # once it stops growing nothing can turn it back, so the run ends at the crunch
        # On the contracting branch, use ln(a) as a clock. Integrate to a=10^-6.
        # With P=a^3 dphi/dt the kinetic term no longer sends the integrator out of range.
        a, ad, ph, v = s.y_events[0][0]
        def contract(n, y):
            a = np.exp(n)
            ph, P, dt = y
            V = u.V0*np.exp(-u.lam*ph)
            H = -np.sqrt(u.S(a)[0]+u.Ok/a**2+u.floor+V+(P/a**3)**2/6)
            return [P/a**3/H, 3*u.lam*V*a**3/H, 1/H]
        z = solve_ivp(contract, (np.log(a), np.log(1e-6)), [ph, v*a**3, 0.],
                      method='DOP853', rtol=1e-10, atol=1e-13)
        if not z.success:
            raise RuntimeError(z.message)
        return dict(crunch=float(u.gyr(s.t[-1]+z.y[2, -1])), turns=float(u.gyr(s.t_events[1][0])))
    t = np.concatenate([[0], np.geomspace(1e-4, s.t[-1], 40001)])
    a, ad, ph, v = s.sol(t)
    G = u.gyr(t)
    rho = u.push(ph, v)
    out = dict(check=float(abs((ad/a)**2-(u.S(a)[0]+u.Ok/a**2+rho)).max()), speeding_up_at_the_end=bool(ad[-1] > ad[-2]))
    half = np.interp(-.5*rho[0], -rho, G) if rho[-1] < .5*rho[0] else None
    tenth = np.interp(-.1*rho[0], -rho, G) if rho[-1] < .1*rho[0] else None
    # how far light sent at time t can ever get, against how far a drifting galaxy has got
    dt = np.diff(t)
    f = 1/a
    piece = .5*dt*(f[1:]+f[:-1])
    p = t[-1]*ad[-1]/a[-1]                                           # a ~ t^p at the end of the run; an endless constant push has p growing
    tail = t[-1]/a[-1]/max(p-1, 1e-9)
    reach = np.concatenate([np.cumsum(piece[::-1])[::-1], [0]])+tail          # comoving, in units of c/H0
    unit = C/1e5/(100*u.h)                                           # c/H0 in Mpc
    gone = {k: float(np.interp(-d/unit, -reach, G)) for k, d in (('near', NEAR), ('cluster', CLUSTER))}
    # hits by the oldest light on one loose electron, from time t onward
    sec = 1/(100*u.h*1e5/3.0856775815e24)
    rate = PHOTONS*SIGMA_T*C/a**3
    hp = .5*dt*(rate[1:]+rate[:-1])*sec
    left = np.concatenate([np.cumsum(hp[::-1])[::-1], [0]])
    # For independent scattering on one free electron, P(no hits after t) = exp(-left(t)).
    def when(count):
        return float(np.interp(-np.log(count), -np.log(np.maximum(left, 1e-300)), G))
    quantiles = {str(p): when(-np.log(p)) for p in (.05, .5, .95)}
    ne = u.wb*1.87834e-29/1.67262e-24*(1-.245/2)                     # loose electrons per cubic centimeter if all the gas is spread out
    out.update(push_halves=None if half is None else float(half), push_tenth=None if tenth is None else float(tenth), gone=gone,
               years_between_hits_now=float(1/rate[0]/3.15576e7), hits_left=float(left[0]), one_hit_left=when(1.), last_hit_quantiles=quantiles,
               photon_hits_left=float(left[0]/PHOTONS*ne),
               size_at={str(x): float(np.interp(x, G, a)) for x in (10, 50, 100)})
    return out


if __name__ == '__main__':
    fits = {(r['sn'], r['model']): r for r in map(json.loads, open(os.path.join(HERE, 'results.jsonl')))}
    names = sorted({m for _, m in fits})
    fade, const = [m for m in names if 'curved' in m and ('fad' in m or 'field' in m)][0], 'constant curved'
    out = {}
    for sn in sorted({s for s, _ in fits}):
        u, v = Universe(fits[sn, fade]['x']), Universe(fits[sn, const]['x'], constant=True)
        out[sn] = dict(fades=dict(age=float(u.age()), **fate(u)), constant=dict(age=float(v.age()), **fate(v)))
        print(sn)
        for k, r in out[sn].items():
            print(f"  {k:9s}", {a: (round(b, 6) if isinstance(b, float) else b) for a, b in r.items() if a not in ('size_at',)})
    fl = json.load(open(os.path.join(HERE, 'floor.json')))
    out['floors'], out['soonest'] = [], {}
    for q in fl['points']:
        if q['share'] < 1:
            r = fate(Universe(q['x'], share=q['share']))
            out['floors'].append(dict(set=q['set'], share=q['share'], worse_by=q['worse_by'], **{k: r[k] for k in ('crunch', 'turns') if k in r}))
    for sn in sorted({q['set'] for q in fl['points']}):
        print(f'{sn:12s} floor, and when everything falls back together, in billions of years: ', '  '.join(f"{100*q['share']:g}%: {q['crunch']:.1f}" if 'crunch' in q else f"{100*q['share']:g}%: never" for q in out['floors'] if q['set'] == sn))
        # the steeper the slope, the sooner the end and the worse the fit: how soon before the fit is 1, 2 or 3 sigma off its best?
        q = [r for r in fl['steep'] if r['set'] == sn]
        t, bad = np.array([r['tilt'] for r in q]), np.array([r['worse_than_best'] for r in q])
        end = np.array([fate(Universe(r['x'], share=r['share']))['crunch'] for r in q])
        g = np.linspace(t[0], t[-1], 20001)
        d, T = CubicSpline(t, bad)(g), np.exp(PchipInterpolator(t, np.log(end))(g))
        out['soonest'][sn] = {str(k): float(T[d <= k*k].min()) for k in (1, 2, 3) if d[-1] > k*k}
        print(f"{'':12s} earliest on the scanned deep floor at delta chi2 = 1, 4, 9: ", ', '.join(f'{v:.1f}' for v in out['soonest'][sn].values()))
    json.dump(out, open(os.path.join(HERE, 'future.json'), 'w'), indent=1)
