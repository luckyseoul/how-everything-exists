#!/usr/bin/env python3
"""How 'compressed' were the first 380,000 years? Clock time, space, light travel, and witnessing events."""
import math
import numpy as np
from scipy import integrate

c = 2.99792458e10; sigT = 6.6524587e-25; me = 0.51099895e6
yr = 3.15576e7; Mpc = 3.0856775814913673e24
H0 = 67.36e5/Mpc; Om = 0.3153; Or = 9.2e-5; OL = 1-Om-Or
T0 = 2.7255*8.617333262e-5         # eV
E = lambda z: math.sqrt(Om*(1+z)**3 + Or*(1+z)**4 + OL)
age = lambda z: integrate.quad(lambda u: math.exp(-0*u)/E(math.exp(u)-1), math.log(1+z), math.log(1e15), limit=800)[0]/H0
zrec = 1090.0

print("clock:  age at release of light %.0f yr of %.3e yr = %.4f%% of history" %
      (age(zrec)/yr, age(0)/yr, 100*age(zrec)/age(0)))
eta = lambda z1, z2: integrate.quad(lambda u: math.exp(u)/E(math.exp(u)-1), math.log(1+z1), math.log(1+z2), limit=800)[0]
tot = eta(0, 1e12)
print("light travel (conformal time): %.1f%% of the total" % (100*eta(zrec, 1e12)/tot))
print("space:  every distance %.0f times shorter; today's %.1f Gly horizon was %.0f Mly" %
      (1+zrec, tot*c/H0/Mpc*3.26156e-3, tot*c/H0/Mpc*3.26156/(1+zrec)))

def KN(x):
    if x < 1e-3:
        return 1 - 2*x + 5.2*x*x
    l = math.log(1+2*x)
    return 0.75*((1+x)/x**3*(2*x*(1+x)/(1+2*x)-l) + l/(2*x) - (1+3*x)/(1+2*x)**2)
def sbar(T):                      # photon-number-weighted Klein-Nishina cross section / sigma_T, electron at rest
    f = lambda y: y*y/(math.expm1(y))
    n = integrate.quad(f, 1e-6, 40)[0]
    return integrate.quad(lambda y: f(y)*KN(y*T/me), 1e-6, 40, limit=200)[0]/n
n0 = 410.7
def rate(z):                      # hits per second on one free electron
    T = T0*(1+z)
    return n0*(1+z)**3*sigT*c*(sbar(T) if T > 50 else 1.0)
# redshift at 1 s after the start (radiation era, photon temperature 1 MeV-ish)
z1 = 1.0e6*0.86/T0                # T about 0.86 MeV at 1 s
hits = lambda a, b: integrate.quad(lambda u: rate(math.exp(u)-1)/(H0*E(math.exp(u)-1)), math.log(1+a), math.log(1+b), limit=400)[0]
before, after = hits(zrec, z1), hits(0, zrec)
print("\nhits of light on one always-free electron")
for lab, z in (("1 second", z1), ("3 minutes", 1.0e6*0.076/T0), ("380,000 years", zrec), ("today", 0)):
    r = rate(z)
    print(f"  at {lab:14s}: {r:.1e} per second" + (f" (one every {1/r/yr:.0f} yr)" if r < 1e-9 else f" (one every {1/r:.1e} s)"))
print(f"  total, 1 s to 380,000 yr: {before:.1e};  380,000 yr to today: {after:.1e}")
print(f"  share that happened in the first 380,000 years: {100*before/(before+after):.6f}%")
print(f"  rate at 1 s over rate today: {rate(z1)/rate(0):.0e}")
print("\ndoublings of size since 1 s: %.0f, of which %.0f before light went free" %
      (math.log2(1+z1), math.log2((1+z1)/(1+zrec))))
print("a one-second event at that time reaches us stretched over %.0f minutes" % ((1+zrec)/60))
