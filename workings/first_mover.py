#!/usr/bin/env python3
"""Numbers for 'gravity as a consequence' and 'what proves there was one flip'."""
import math
from scipy import integrate
MP = 2.435e18                      # reduced Planck mass, GeV
hbarc = 1.973269804e-16            # GeV m

print("Induced gravity (one loop, proper-time cutoff L): the fields' fuzz gives, in order,")
print("  L^4 term: uniform push (cosmological constant); L^2 term: R/(16 pi G) = gravity; log term: R^2, Weyl^2, trace anomaly")
# coefficient of R: N_eff L^2/(192 pi^2), N_eff = N0 + N_weyl - 4 N1 (minimal scalars, Weyl fermions, gauge vectors)
for lab, N0, Nw, N1 in (("Standard Model", 4, 45, 12), ("with right-handed neutrinos", 4, 48, 12)):
    N = N0 + Nw - 4*N1
    L = MP*math.sqrt(96*math.pi**2/N)
    dof = (N0 + 2*N1) - 2*Nw
    rho = abs(dof)*L**4/(64*math.pi**2)
    rho_obs = 2.6e-47              # GeV^4
    print(f"  {lab}: N_eff = {N}; right strength needs cutoff {L:.1e} GeV = {hbarc/L:.0e} m;"
          f" the push then comes out ~10^{math.log10(rho/rho_obs):.0f} too strong")

H0c = 299792.458/67.36; Om, Or = 0.3153, 9.2e-5; OL = 1-Om-Or
E = lambda z: math.sqrt(Om*(1+z)**3 + Or*(1+z)**4 + OL)
I = lambda a, b: integrate.quad(lambda u: math.exp(u)/E(math.exp(u)-1), math.log(1+a), math.log(1+b), limit=600)[0]
hor, chi = I(1090, 1e12), I(0, 1090)
th = hor/chi
print(f"\nHow far light could have travelled by 380,000 years: {math.degrees(th):.2f} degrees on today's sky")
print(f"  so spots more than {2*math.degrees(th):.1f} degrees apart never shared a signal; about {4*math.pi/(2*math.pi*(1-math.cos(th))):.0f} separate patches")

As = 2.1e-9
print("\nHow hard the switch was flipped: V^(1/4) from the gravitational-wave share r")
for r in (0.034, 0.004, 0.001):
    print(f"  r = {r}: {(1.5*math.pi**2*As*r)**0.25*MP:.1e} GeV")
