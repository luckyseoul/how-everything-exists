#!/usr/bin/env python3
"""One slope for the push, run from the bubble to today.

The slope is the "Exp II" alpha-attractor of Kallosh and co-authors (arXiv:2608.19781, eq. 5.1), whose floor sits at zero, with a narrow bump
added on top, the way Linde did it for a simpler slope (hep-ph/9807493). We test whether one field can do the following:

  1. it sits behind the bump (the stuck sky) and tunnels through (Coleman and De Luccia),
  2. it drives the burst from inside the new bubble, starting while the curve of space still rules,
  3. it falls off the cliff, and the sudden change of pace shakes gravitational waves, quanta of the push itself and Higgs quanta out of empty space,
  4. it falls freely until the Higgs quanta take over as light and heat, then freezes,
  5. it thaws today.

Four numbers are not predicted, only matched: the strength of the ripples (height of the slope), today's push (its drop, g), how fast it fades (the
dial, alpha) and the curve of space (where the bump sits). Heating and the bump shape are additional choices. Writes slope.json. Needs gcc.

Units: reduced Planck mass = 1. Lengths in comoving space are measured in the curvature radius, so the curve adds 1/a^2 to H^2.
"""
import ctypes
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor
from bounce import refine
import radiation

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, 'modes.so')
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(os.path.join(HERE, 'modes.c')):
    subprocess.check_call(['gcc', '-O3', '-march=native', '-ffast-math', '-shared', '-fPIC', '-o', SO, os.path.join(HERE, 'modes.c'), '-lm'])
LIB, D, PD = ctypes.CDLL(SO), ctypes.c_double, ctypes.POINTER(ctypes.c_double)

GEV = 2.435323e18                                         # one Planck unit of energy, in GeV
MPC = 3.0856775815e22/1.973269804e-16*GEV                 # a megaparsec
H100 = 100/299792.458/MPC                                 # 100 km/s per megaparsec
SKY = 2.7255*8.617333262e-14/GEV                          # today's sky temperature
AS, PIVOT = 2.1e-9, .05/MPC                               # strength of the ripples, and the size (as k) where it is quoted
# The known particles: temperature in GeV, how many kinds count for energy and for entropy (Husdal, arXiv:1609.04979, rounded)
G = np.array([[1e-6, 3.363, 3.909], [3e-5, 3.366, 3.912], [1e-4, 3.49, 4.04], [2e-4, 4.8, 5.3], [5e-4, 8.6, 8.7], [1e-3, 10.2, 10.2], [3e-3, 10.7, 10.7],
              [1e-2, 10.76, 10.76], [3e-2, 12.6, 12.4], [.07, 15.9, 15.4], [.12, 19.8, 18.7], [.16, 27, 25], [.2, 38, 34], [.3, 53, 49], [.5, 62.5, 60], [1, 73, 71],
              [2, 81, 79.5], [5, 86, 85.6], [10, 86.3, 86.1], [30, 87.5, 87.2], [60, 91.5, 91], [100, 96.8, 96.4], [200, 103.5, 103.3], [500, 106.2, 106.1],
              [1e3, 106.6, 106.6], [1e4, 106.75, 106.75]])
LG = np.log(G[:, 0]/GEV)
_ge, _gs = PchipInterpolator(LG, G[:, 1]), PchipInterpolator(LG, G[:, 2])
ge = lambda lnT: _ge(np.clip(lnT, LG[0], LG[-1]))
gs = lambda lnT: _gs(np.clip(lnT, LG[0], LG[-1]))
# Entropy (not energy) degrees of freedom relate temperatures at fixed aT.
# Match later() exactly. Equivalently (43/7)(10.75/106.75)^(1/3) before neutrino decoupling.
GS0, GHI = 3.909, 106.75
LEFTOVER = 4/7*(11/4)**(4/3)*GS0**(4/3)*GHI**(-1/3)
LIMIT = .3


class Slope:
    """The potential V = M2 U(phi)."""

    def __init__(self, alpha, g, bump_at, height=.01, width=.02, shape='narrow'):
        self.g, self.at, self.A, self.b, self.shape, self.w = g, bump_at, height, width, shape, np.sqrt(6*alpha)

    def smooth(self, ph):
        """ln U without the bump, and its first two derivatives, written so that nothing underflows far down the tail."""
        q = 2/(1+np.exp(-2*ph/self.w))                                            # 1 + tanh(phi/w)
        u, du = self.g*q, self.g*q*(2-q)/self.w
        d2 = 2*self.g*(1-q)*q*(2-q)/self.w**2
        e = np.expm1(u)
        r = 1+1/e
        return -2*self.g+np.log(e), r*du, r*d2-r/e*du*du

    def bump(self, ph):
        y = (ph-self.at)/self.b
        if self.shape == 'narrow':                                                # a bell curve
            f = self.A*np.exp(-.5*min(y*y, 1400.))
            return 1+f, -f*y/self.b, f*(y*y-1)/self.b**2
        f = self.A/(1+y*y)                                                        # Linde's bump, which has long skirts
        return 1+f, -2*f*y/(1+y*y)/self.b, f*(6*y*y-2)/(1+y*y)**2/self.b**2

    def U(self, ph):
        l, d, d2 = self.smooth(ph)
        P, P1, P2 = self.bump(ph)
        B = np.exp(l)
        return B*P, B*(d*P+P1), B*((d2+d*d)*P+2*d*P1+P2)


def bubble(S):
    """Tunnel through the bump. Shoots on where the field comes out until the far side of the bubble is smooth too."""
    top = brentq(lambda p: S.U(p)[1], S.at-.5*S.b, S.at+.8*S.b)
    H2 = S.U(top)[0]/3
    sharp = -S.U(top)[2]/H2                                                       # restrict this search to steep barriers
    if sharp < 4:
        raise ArithmeticError("Barrier outside steep search")

    def shoot(p0, dense=False):
        U0, U1, _ = S.U(p0)
        t = 1e-3/np.sqrt(H2)
        f = lambda t, y: [y[1], -3*y[3]/y[2]*y[1]+S.U(y[0])[1], y[3], -y[2]/3*(y[1]**2+S.U(y[0])[0])]
        far = lambda t, y: y[2]-1e-3/np.sqrt(H2) if t > 1/np.sqrt(H2) else 1.
        over, under = lambda t, y: y[0]-S.at-12*S.b, lambda t, y: y[0]-p0+2*S.b
        far.terminal = over.terminal = under.terminal = True
        return solve_ivp(f, (t, 8/np.sqrt(H2)), [p0+U1*t*t/8, U1*t/4, t-U0*t**3/18, 1-U0*t*t/6], method='DOP853', rtol=1e-10, atol=1e-13,
                         events=[far, over, under], dense_output=dense)

    def sign(p0):
        s = shoot(p0)
        return 1 if len(s.t_events[1]) else -1 if len(s.t_events[2]) else 1 if s.y[1, -1] > 0 else -1
    grid = top-S.b*np.linspace(.02, 7, 71)
    sg = [sign(p) for p in grid]
    i = [i for i in range(70) if sg[i] != sg[i+1]][-1]                            # use the last bracket as a seed, then check the crossing
    a, c, sa = grid[i], grid[i+1], sg[i]
    while abs(a-c) > 1e-13*abs(a):
        m = .5*(a+c)
        a, c = (m, c) if sign(m) == sa else (a, m)
        if m in (a, c) and abs(a-c) < 4e-15*abs(a):
            break
    p0 = .5*(a+c)
    s = shoot(p0, True)
    sky = brentq(lambda p: S.U(p)[1], S.at+1.2*S.b, S.at+(9 if S.shape == 'narrow' else 60)*S.b)
    # The shot is unstable at its far end, so what it says about the far side is only a hint. Fall back on points just short of the stuck sky.
    guesses = [float(s.y[0, -1])]+[float(sky-f*(sky-top)) for f in (.05, .02, .1, .2, .01, .3)]
    for far in guesses:
        if not top < far < sky:
            continue
        try:
            return refine(S, dict(at=S.at, out=float(p0), far=far, top=float(top), sky=float(sky), sharpness=float(sharp)))
        except RuntimeError as error:
            problem = error
    raise problem


class Run:
    """The field inside the bubble."""

    def __init__(self, S, M2, out):
        self.S, self.M2 = S, M2
        t = 1e-3/np.sqrt(M2)                                                      # right after the start a = t, and the field has barely moved
        V1 = M2*S.U(out)[1]

        def f(N, y):
            U, U1, _ = S.U(y[0])
            c = np.exp(-2*N)
            H2 = (M2*U+3*c)/(3-.5*y[1]**2)
            return [y[1], -(3-.5*y[1]**2-c/H2)*y[1]-M2*U1/H2]
        fall = lambda N, y: y[1]**2/2-2.999                                       # deep into free fall
        fall.terminal = True
        end = lambda N, y: y[1]**2/2-1 if N > np.log(t)+9 else -1.                # the burst ends when space stops speeding up
        k = solve_ivp(f, (np.log(t), np.log(t)+160), [out-V1*t*t/8, -V1*t*t/4], method='LSODA', rtol=1e-10, atol=1e-13, events=[end, fall], dense_output=True)
        if not k.success or not all(len(t) for t in k.t_events):
            raise ArithmeticError('Did not reach the end of inflation and free fall')
        self.y, self.N0, self.Ne, self.Nf = k.sol, k.t[0], float(k.t_events[0][0]), float(k.t[-1])
        self.He = float(np.sqrt(self.H2(self.Ne)))

    def H2(self, N):
        ph, p = self.y(N)
        return (self.M2*self.S.U(ph)[0]+3*np.exp(-2*N))/(3-.5*p*p)

    def table(self, before=9., after=7.):
        """x = ln(a/a_end), ln(aH) in units of a_end H_end, -H'/H, and phi'. Past the solved stretch it is plain free fall."""
        x = np.arange(-before, after, 1e-3)
        n = int(np.searchsorted(x, self.Nf-self.Ne))
        ph, p = np.array([self.y(self.Ne+d) for d in x[:n]]).T
        lnh = .5*np.log([self.H2(self.Ne+d) for d in x[:n]])-np.log(self.He)
        e = .5*p*p
        tail = np.arange(1, len(x)-n+1)*1e-3
        return x, x+np.concatenate([lnh, lnh[-1]-e[-1]*tail]), np.concatenate([e, e[-1]+0*tail]), np.concatenate([p, p[-1]+0*tail])


def quanta(tab, kind, ks, until, xi=0., lam=.01, parts=4):
    """Energy shaken loose, in units of H_end^4 (a_end/a)^4."""
    x, lnaH, e, p = tab
    w2 = 2-e                                                                      # a''/a over (aH)^2: gravitational waves, each of two kinds
    if kind == 'push':                                                            # the push's own quanta feel z''/z, with z = a phi'
        c = CubicSpline(x[::20], np.log(-p[::20]))
        w2 = (1+c(x, 1))*(2+c(x, 1)-e)+c(x, 2)
    begin = max(x[0], float(np.interp(np.log(ks.min()/30), lnaH[:9000], x[:9000])))
    wk = np.gradient(np.log(ks))
    b2, norm, var, grad, kin = np.zeros(len(ks)), np.zeros(len(ks)), D(), D(), D()
    ptr = lambda v: np.ascontiguousarray(v, dtype=float).ctypes.data_as(PD)
    LIB.run(len(x), D(x[0]), D(x[1]-x[0]), ptr(lnaH), ptr(w2), ptr(e), len(ks), ptr(ks), ptr(wk), D(begin), D(until), int(kind == 'higgs'), D(xi), D(lam),
            D(parts+2. if parts > 1 else 3.), b2.ctypes.data_as(PD), norm.ctypes.data_as(PD), ctypes.byref(var), ctypes.byref(grad), ctypes.byref(kin))
    if kind == 'higgs':                                                           # moving + bent + self-coupling, over all of its parts
        return parts*(grad.value+kin.value)+lam/4*parts*(parts+2)*var.value**2, np.sqrt(var.value)
    return float(np.sum(ks**4*b2*wk)/(2*np.pi**2)), b2


def later(run, H0, wbc, heat, dark):
    """From the free fall to today. heat, dark: energy of the known particles and of everything unseen, in units of H_end^4 (a_end/a)^4.

    The state is phi and P = a^3 dphi/dt, because in free fall P stands still while phi' sits a hair from its limit.
    """
    S, M2, Ne = run.S, run.M2, run.Ne
    lnTc = .25*np.log(heat*30/np.pi**2/106.75)+np.log(run.He)+Ne                  # ln(a T) while all kinds of particle are around
    lnT = np.linspace(np.log(SKY)-1, lnTc-Ne+3, 6000)
    lna = lnTc+np.log(106.75)/3-lnT-np.log(gs(lnT))/3                             # entropy is kept
    T_of = lambda N: np.interp(N, lna[::-1], lnT[::-1])
    today = float(lnTc+np.log(106.75)/3-np.log(SKY)-np.log(GS0)/3)              # where the sky reaches today's temperature
    m0 = 3*wbc*H100**2*np.exp(3*today)
    nu = .06/(8.617333262e-5*2.7255*(4/11)**(1/3)*(3.044/3)**.25)

    def rest(N):
        T = T_of(N)
        r = np.pi**2/30*ge(T)*np.exp(4*T)
        if N > today-12:                                                          # the heaviest neutrino slows down and starts to count as matter
            onu = np.pi**2/15*SKY**4*np.exp(4*(today-N))*.2271*3.044/3
            r += onu*((1+(.3173*nu*np.exp(N-today))**1.83)**(1/1.83)-1)
        return r+dark*run.He**4*np.exp(4*(Ne-N))+m0*np.exp(-3*N)
    N1 = run.Nf-1e-3
    ph, p = run.y(N1)
    H = lambda N, ph, P: np.sqrt((.5*(P*np.exp(-3*N))**2+M2*S.U(ph)[0]+rest(N))/3+np.exp(-2*N))
    P1 = p*np.sqrt(run.H2(N1))*np.exp(3*N1)
    f = lambda N, y: [y[1]*P1*np.exp(-3*N)/H(N, y[0], y[1]*P1), -M2*S.U(y[0])[1]*np.exp(3*N)/H(N, y[0], y[1]*P1)/P1]
    k = solve_ivp(f, (N1, today), [ph, 1.], method='LSODA', rtol=1e-9, atol=[1e-10, 1e-14], dense_output=True, max_step=.5)
    if not k.success:
        raise ArithmeticError(k.message)
    ph, P = k.y[0, -1], k.y[1, -1]*P1
    K, V = .5*(P*np.exp(-3*today))**2, M2*S.U(ph)[0]
    N = np.linspace(N1, today, 40001)
    y = k.sol(N)
    kin = .5*(y[1]*P1*np.exp(-3*N))**2
    T = T_of(N)
    known = np.pi**2/30*ge(T)*np.exp(4*T)
    if not (known[0] < kin[0] and np.any(known > kin)):
        raise ArithmeticError('Visible versus kinetic crossing outside the computed era')
    i = int(np.argmax(known > kin))                                               # light takes over from the fall
    return dict(today=today, H=float(H(today, ph, P)), w=float((K-V)/(K+V)), field=float(ph), share=float((K+V)/3/H(today, ph, P)**2),
                heat_GeV=float(np.exp(T[i])*GEV), fall=float(N[i]-Ne), frozen=float(y[0, int(np.argmin(abs(T-np.log(1e-9/GEV))))]))


def ripples(run, a0, k):
    """Strength of the ripples and of the waves at k, by following one mode through the horizon. Lengths well inside the curve only."""
    S, p = run.S, k*a0
    lnaH = lambda N: N+.5*np.log(run.H2(N))
    deep = brentq(lambda N: lnaH(N)-np.log(p/min(120., p/1.2)), run.N0, run.Ne)
    late = brentq(lambda N: lnaH(N)-np.log(p*300), run.N0, run.Ne) if np.log(p*300) < lnaH(run.Ne) else run.Ne

    def bits(N):
        ph, d = run.y(N)
        U, U1, _ = S.U(ph)
        c, H2 = np.exp(-2*N), run.H2(N)
        eps = .5*d*d+c/H2
        return d, H2, eps, -(3-.5*d*d-c/H2)-run.M2*U1/H2/d                        # phi', H^2, -H'/H, phi''/phi'

    def f(N, y):
        d, H2, eps, s = bits(N)
        q2 = p*p*np.exp(-2*N)/H2
        return [y[1], -(3-eps+2*s)*y[1]-q2*y[0], y[3], -(3-eps)*y[3]-q2*y[2]]
    d, H2, eps, s = bits(deep)
    a, q = np.exp(deep), p*np.exp(-deep)/np.sqrt(H2)
    R, h = 1/(a*abs(d)*np.sqrt(2*p)), 1/(a*np.sqrt(2*p))
    r = solve_ivp(f, (deep, late), np.array([R, -(1+s+1j*q)*R, h, -(1+1j*q)*h], complex), method='DOP853', rtol=1e-8, atol=1e-30)
    if not r.success:
        raise ArithmeticError(r.message)
    c = p**3/(2*np.pi**2)
    return c*abs(r.y[0, -1])**2, 8*c*abs(r.y[2, -1])**2


def start(alpha, e_folds=69., g=121.):
    """Where the bump has to sit, roughly, to leave this many e-folds below it."""
    return np.sqrt(1.5*alpha)*np.log(4*g*e_folds/(3*alpha))+.065


def solve(lam, Ok, h, wbc, heat, dark, bump=(.01, .02, 'narrow'), multiple=None):
    """Match the ripples, today's push and the curve, and return everything that comes out. heat, dark: as in later()."""
    alpha, H0 = 2/(3*lam**2), h*H100
    M2, g, at, gap, last = 1.5e-10*alpha/1.476, 121., start(alpha), None, None
    lnaH = lambda N: N+.5*np.log(run.H2(N))
    for turn in range(50):
        S = Slope(alpha, g, at, *bump)
        if gap is None:
            B = bubble(S)
            gap = at-B['out']                                                     # how far below the bump the field comes out hardly depends on where the bump is
        run = Run(S, M2, at-gap)
        fut = later(run, H0, wbc, heat, dark)
        a0 = np.exp(fut['today'])
        P, T = ripples(run, a0, PIVOT)
        miss = np.log(P/AS), np.log(fut['H']/H0), fut['today']+np.log(H0*np.sqrt(Ok))
        if max(map(abs, miss)) < 1e-4:
            if B['at'] == at:
                # Recompute on this trajectory. Refit until the energy used and the
                # one integrated on the final background agree to 5 parts per million.
                waves, push = radiation.check(radiation.background(run))
                if abs((waves+push)/dark-1) < 5e-6:
                    break
                dark = waves+push
                if multiple is not None:
                    heat = multiple*LEFTOVER*dark/LIMIT
                continue
            B = bubble(S)                                                         # settle the bubble once everything else has settled
            gap = at-B['out']
            continue
        M2 *= np.exp(-miss[0])
        per = S.smooth(at-gap)[1]                                                 # the field crosses V'/V per e-fold
        if last and abs(last[0]-at) > 1e-6 and (last[1]-miss[2])*(last[0]-at) > 0:
            per = np.clip((last[0]-at)/(last[1]-miss[2]), .3*per, 3*per)
        last = at, miss[2]
        at -= np.clip(miss[2]*per, -.3, .3)
        if abs(miss[2]) < .5:                                                     # the size of today's push means nothing until the curve is about right
            g += np.clip(miss[1]/fut['share'], -2, 2)
    else:
        raise ArithmeticError(f'No fixed point, residuals {miss}')
    ks = PIVOT*np.array([.5, 1/1.5, 1.5, 2.])
    tilt = 1+np.polyfit(np.log(ks), np.log([ripples(run, a0, k)[0] for k in ks]), 1)[0]
    left = run.Ne-brentq(lambda N: lnaH(N)-np.log(PIVOT*a0), run.N0, run.Ne)      # stretches of e between the ripples we measure and the end of the burst
    big = {str(l): float(ripples(run, a0, l*H0/3.2)[0]/(P*(l*H0/3.2/PIVOT)**(tilt-1))) for l in (2, 3, 5, 10, 20, 30)}
    return dict(lam=lam, radiation=dict(waves=waves, push=push), log_residuals=list(map(float, miss)),
                alpha=float(alpha), g=float(g), M2=float(M2), bump=dict(at=float(at), height=bump[0], width=bump[1], shape=bump[2]), bubble=B,
                leak=float(B['rarity']/M2), curve=float(1/(a0*fut['H'])**2), h=float(fut['H']/H100), w=fut['w'], tilt=float(tilt), waves=float(T/P), e_folds_left=float(left),
                e_folds_all=float(lnaH(run.Ne)), heat=float(heat), dark=float(dark), leftover=float(LEFTOVER*dark/heat), heat_GeV=fut['heat_GeV'], fall=fut['fall'],
                H_end_GeV=float(run.He*GEV), H_fall_GeV=float(np.sqrt(run.H2(run.Ne+1))*GEV), burst_GeV=float((3*run.H2(run.Ne-left))**.25*GEV),
                field=dict(out=float(at-gap), end=float(run.y(run.Ne)[0]), frozen=fut['frozen'], today=fut['field']), tail_slope=float(S.smooth(fut['field'])[1]), largest=big)


def trajectory(r):
    b = r['bump']
    S = Slope(r['alpha'], r['g'], b['at'], b['height'], b['width'], b['shape'])
    return Run(S, r['M2'], r['bubble']['out'])


def heating(job):
    tab, xi, lh, parts = job
    return quanta(tab, 'higgs', np.geomspace(1e-2, 25, 110), 2.4, xi, lh, parts)


def model(job):
    name, args, multiple = job
    r = solve(*args, multiple=multiple)
    show(name, r)
    return name, r


def show(name, r):
    print(f"{name}\n   curve {r['curve']:.4f}, w today {r['w']:.4f}, tilt {r['tilt']:.4f}, waves {r['waves']:.4f}, leftover radiation {r['leftover']:.2f}, light takes over at {r['heat_GeV']:.1e} GeV, "
          f"{r['e_folds_left']:.1f} of {r['e_folds_all']:.1f} e-folds left at the pivot, bump at {r['bump']['at']:.2f}, flat-space comparison "+', '.join(f'{v:.3f}' for v in r['largest'].values()), flush=True)


if __name__ == '__main__':
    best = next(r for r in map(json.loads, open(os.path.join(HERE, '..', 'fits', 'results.jsonl'))) if (r['sn'], r['model']) == ('DES-Dovekie', 'fading curved'))
    fade = json.load(open(os.path.join(HERE, '..', 'fits', 'profiles.json')))['fade']['DES-Dovekie']['1']
    h, wb, wbc, Ok, lam = best['x']
    out = dict(limit=.3, fit=dict(lam=lam, curve=Ok, h=h, w=best['w0']))
    # Start close to the expected values. No saved slope results are read.
    ref = solve(lam, Ok, h, wbc, LEFTOVER*8/LIMIT, 8., multiple=1.)
    show('just enough heating', ref)
    waves, push = ref['radiation']['waves'], ref['radiation']['push']
    dark, just = ref['dark'], ref['heat']
    out['jolt'] = dict(gravitational_waves=waves, push=push, need=just, conversion=LEFTOVER,
                       convergence=radiation.convergence(ref))
    tab = trajectory(ref).table()
    xis, out['heating'] = np.arange(2, 8.1, .75), []
    # Hartree is a diagnostic on the matched benchmark. The threshold is
    # interpolated only inside a monotone, bracketed energy grid.
    with ProcessPoolExecutor(max_workers=min(5,os.cpu_count() or 1)) as pool:
        for parts, lh in ((4, .01), (4, .001), (1, .01), (1, .001)):
            e = list(pool.map(heating, [(tab,x,lh,parts) for x in xis]))
            E = np.array([v[0] for v in e])
            if not (np.all(np.diff(E)>0) and E[0]<just<E[-1]):
                raise ArithmeticError('Unbracketed or nonmonotone heating')
            enough = float(np.interp(np.log(just), np.log(E), xis))
            out['heating'].append(dict(parts=parts, self_coupling=lh, xi=xis.tolist(), energy=E.tolist(),
                                        leftover=(LEFTOVER*dark/E).tolist(), swing=[float(v[1]) for v in e], enough=enough))
            print(f'Hartree {parts} components, quartic {lh}, xi threshold {enough:.4f}', flush=True)
        main = out['heating'][0]['energy']
        common = lam, Ok, h, wbc
        jobs = [('published heating', (*common, main[0], dark), None),
                ('Hartree xi 6.5', (*common, main[6], dark), None),
                ('a thousand times the heating', (*common, 1e3*just, dark), 1e3)]
        for name, bump in [('a bump twice as wide', (.01, .04, 'narrow')),
                           ('a bump ten times taller and five times wider', (.1, .1, 'narrow')),
                           ('a bump with long skirts', (.01, .02, 'skirts'))]:
            jobs.append((name, (*common, just, dark, bump), 1.))
        for name, l in (('slow end of the fade', fade[0]), ('fast end of the fade', fade[1])):
            jobs.append((name, (l, Ok, h, wbc, just, dark), 1.))
        out['runs'] = {'just enough heating': ref, **dict(pool.map(model,jobs))}
    path = os.path.join(HERE, 'slope.json')
    with open(path+'.tmp', 'w') as f:
        json.dump(out, f, indent=1, allow_nan=False)
    os.replace(path+'.tmp', path)
