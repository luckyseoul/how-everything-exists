#!/usr/bin/env python3
"""What each 'anti' cancels, and what is left over."""
import math
import numpy as np
from scipy.special import zeta
rng = np.random.default_rng(11)
c, hbar, kB, G, e, eps0 = 299792458.0, 1.054571817e-34, 1.380649e-23, 6.6743e-11, 1.602176634e-19, 8.8541878128e-12
me, mp = 9.1093837e-31, 1.67262192e-27

print("1. Electron + anti-electron: charge -1 +1 = 0, but energy left =", f"{2*me*c**2/e/1e6:.3f} MeV")

print("2. A light wave seen by 100,000 random moving witnesses (units c = 1)")
def boost(E, B, v):
    v2 = (v*v).sum(-1, keepdims=True); g = 1/np.sqrt(1-v2); n = v/np.sqrt(v2)
    Ep = g*(E+np.cross(v, B))-(g-1)*(E*n).sum(-1, keepdims=True)*n
    Bp = g*(B-np.cross(v, E))-(g-1)*(B*n).sum(-1, keepdims=True)*n
    return Ep, Bp
N = 100000
u = rng.normal(size=(N, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; v = u*rng.uniform(0.01, 0.999, size=(N, 1))
for name, E, B in (("light          ", [1, 0, 0], [0, 1, 0]), ("a still charge ", [1, 0, 0], [0, 0, 0]), ("a still magnet ", [0, 0, 0], [0, 1, 0])):
    Ep, Bp = boost(np.tile(np.array(E, float), (N, 1)), np.tile(np.array(B, float), (N, 1)), v)
    e2, b2 = (Ep**2).sum(1), (Bp**2).sum(1)
    print(f"   {name} electric minus magnetic, relative: {np.min((e2-b2)/(e2+b2)):+.3f} to {np.max((e2-b2)/(e2+b2)):+.3f}; magnetic share seen: {np.min(b2/(e2+b2)):.3f} to {np.max(b2/(e2+b2)):.3f}")

print("3. The receipt: photons per surviving proton or neutron")
T = 2.7255; ng = 2*zeta(3)/math.pi**2*(kB*T/(hbar*c))**3
H100 = 1e5/3.0857e22; nb = 0.02237*3*H100**2/(8*math.pi*G)/(1.6735e-27*(1-0.0*0.0071))
print(f"   photons {ng/1e6:.0f} per cc, protons+neutrons {nb:.3f} per cubic metre -> {ng/nb/1e9:.2f} billion to one")
gs = 106.75/3.909; eta = nb/ng; asym = 3*eta*gs/(6*4.5)
print(f"   surplus of quarks over antiquarks when hot: {asym:.1e} of the total, i.e. about {2e9*asym:.0f} extra per billion pairs")

print("4. Why gravity runs the show although it is weakest: two protons, electric push / gravity pull =", f"{e*e/(4*math.pi*eps0)/(G*mp*mp):.1e}")
