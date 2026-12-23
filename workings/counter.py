#!/usr/bin/env python3
"""Checks for 'is there a counter to spacetime?'"""
import math
import numpy as np
from scipy.integrate import solve_ivp
G, c = 6.6743e-11, 2.99792458e8
Mpc = 3.0857e22; H0 = 67.36e3/Mpc
Om, Or = 0.3153, 9.2e-5; OL = 1-Om-Or

print("1. The ledger of a flat universe, per comoving volume (contents + expansion = 0)")
rhoc = 3*H0**2/(8*math.pi*G)
R = 46.1e9*9.4607e15; V = 4/3*math.pi*R**3
print(f"   contents of the visible universe today: {rhoc*c**2*V:.2e} J")
# solve the expansion from the second (acceleration) equation only, then test the first one as a check
def rhs(t, y):
    a, v = y
    return [v, a*(-0.5*Om/a**3 - Or/a**4 + OL)]          # units H0 = 1; does NOT use the constraint
a0 = 1e-6; v0 = a0*math.sqrt(Om/a0**3+Or/a0**4+OL)
s = solve_ivp(rhs, (0, 1.6), [a0, v0], method="DOP853", rtol=1e-12, atol=1e-18, dense_output=True, max_step=0.01)
for a_t in (1e-4, 1/1091, 0.1, 1.0, 1.5):
    i = np.searchsorted(s.y[0], a_t); t0, t1 = s.t[max(i-1, 0)], s.t[min(i, len(s.t)-1)]
    for _ in range(80):
        tm = .5*(t0+t1)
        if s.sol(tm)[0] < a_t: t0 = tm
        else: t1 = tm
    a, v = s.sol(t0); stuff = (Om/a**3+Or/a**4+OL)*a**3; exp = -a*v*v
    print(f"   size {a:8.2e}: contents {stuff:+.6e}, expansion {exp:+.6e}, sum/contents {(stuff+exp)/stuff:+.1e}")
print(f"   light alone has lost {100*(1-1/1091):.2f}% of its energy since it was set free")
print(f"   dark energy vs gravity: speeding up began at size {(Om/(2*OL))**(1/3):.3f}; push/pull ratio then 1, today {2*OL/Om:.2f}")
from scipy.integrate import quad
E = lambda z: math.sqrt(Om*(1+z)**3+Or*(1+z)**4+OL)
z = (2*OL/Om)**(1/3)-1
yr = 3.15576e7
print(f"   that was {quad(lambda x: 1/((1+x)*E(x)), 0, z)[0]/H0/yr/1e9:.1f} billion years ago")

print("\n2. Counter-fields: 48 matter fields, 12 force fields, N extra fields (dimension zero)")
for N in (35, 36, 37):
    vac = -2*48 + 2*12 + 2*N
    a = 11/2*48 + 62*12 - 28*N
    cc = 3*48 + 12*12 - 8*N
    print(f"   N = {N}: vacuum push {vac:+d}, anomaly a {a:+.0f}, anomaly c {cc:+d}")
print("   families of matter from 1 to 4 (16 fields each, 12 force fields): N that would zero each sum")
for g in (1, 2, 3, 4):
    n = 16*g
    print(f"   {g}: vacuum {(2*n-24)/2:.2f}, a {(5.5*n+744)/28:.2f}, c {(3*n+144)/8:.2f}")
print("   with a fundamental Higgs (4 ordinary scalars): vacuum", -96+24+72+4, " a", 264+744-1008+4, " c", 144+144-288+4)

print("\n3. Two futures from one middle: 40 bodies, total energy 0, no spin, gravity only")
rng = np.random.default_rng(4); n = 40; m = np.ones(n)/n
x = rng.normal(size=(n, 3)); x -= x.mean(0)
def pot(x):
    d = x[:, None]-x[None]; r = np.sqrt((d**2).sum(-1)); iu = np.triu_indices(n, 1)
    return -(m[iu[0]]*m[iu[1]]/r[iu]).sum(), r[iu]
U, _ = pot(x)
v = rng.normal(size=(n, 3)); v -= v.mean(0)
I3 = sum(mi*(xi@xi*np.eye(3)-np.outer(xi, xi)) for mi, xi in zip(m, x))
L = (m[:, None]*np.cross(x, v)).sum(0); w = np.linalg.solve(I3, L); v -= np.cross(np.broadcast_to(w, x.shape), x)
v -= x*((m[:, None]*x*v).sum()/(m[:, None]*x*x).sum())    # start at the middle: size momentarily constant
v *= math.sqrt(-2*U/(m[:, None]*v*v).sum())
def f(t, y):
    x = y[:3*n].reshape(n, 3); d = x[:, None]-x[None]; r2 = (d**2).sum(-1)+1e-6; np.fill_diagonal(r2, 1)
    return np.concatenate([y[3*n:], (-(m[None, :, None]*d)/r2[..., None]**1.5).sum(1).ravel()])
def cplx(x):
    U, r = pot(x); iu = np.triu_indices(n, 1); mm = m[iu[0]]*m[iu[1]]
    lrms = math.sqrt((mm*r**2).sum()); lmhl = 1/((mm/r).sum())
    return lrms/lmhl
y0 = np.concatenate([x.ravel(), v.ravel()])
for sign, lab in ((1, "forward "), (-1, "backward")):
    q = solve_ivp(f, (0, sign*40), y0, method="DOP853", rtol=1e-9, atol=1e-10, t_eval=sign*np.array([0, 2, 5, 10, 20, 40.]))
    out = []
    for k in range(q.y.shape[1]):
        X = q.y[:3*n, k].reshape(n, 3); W = q.y[3*n:, k].reshape(n, 3)
        out.append((math.sqrt((m[:, None]*X*X).sum()), cplx(X)))
    print("  ", lab, "size", " ".join(f"{o[0]:6.2f}" for o in out), "| clumpiness", " ".join(f"{o[1]:5.2f}" for o in out))
    X = q.y[:3*n, -1].reshape(n, 3); W = q.y[3*n:, -1].reshape(n, 3)
    print("      energy at the end", f"{.5*(m[:, None]*W*W).sum()+pot(X)[0]:+.1e}", "(started at 0; potential then", f"{U:+.2f})")
