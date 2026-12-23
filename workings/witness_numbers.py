#!/usr/bin/env python3
"""Numbers behind the rebuilt 'witness' picture. Every figure quoted in the review comes from here."""
import math
import numpy as np
from scipy import integrate

# constants (SI unless noted)
c = 2.99792458e8
G = 6.67430e-11
hbar = 1.054571817e-34
kB = 1.380649e-23
eV = 1.602176634e-19
Mpc = 3.0856775814913673e22
yr = 3.15576e7
Gly = 9.4607304725808e24
MP = 2.435e18            # reduced Planck mass, GeV
alpha = 1 / 137.035999
GF = 1.1663787e-5        # GeV^-2
hc2 = 3.8937937e-28      # GeV^2 cm^2
kB_eV = 8.617333262e-5   # eV/K

H0 = 67.4e3 / Mpc
Om, OL, Or = 0.315, 0.685, 9.2e-5


def head(t):
    print("\n" + t + "\n" + "-" * len(t))


head("1. Curvature: what an open bubble at the measured value would mean")
for Ok, err in ((0.0026, 0.0011), (0.0019, 0.0015), (0.0007, 0.0019)):
    Rc = c / H0 / math.sqrt(Ok)
    print(f"  Omega_k = {Ok} +- {err}: {Ok/err:.1f} sigma, curvature radius {Rc/Gly:.0f} Gly,"
          f" our horizon scale left {0.5*math.log(1/Ok):.1f} e-folds after inflation began")
E = lambda z, Ok=0.0: math.sqrt(Om*(1+z)**3 + Or*(1+z)**4 + OL + Ok*(1+z)**2)
chi = c/H0*integrate.quad(lambda z: 1/E(z), 0, 1090, limit=400)[0]
print(f"  comoving distance to the CMB shell: {chi/Gly:.1f} Gly = {chi/(c/H0/math.sqrt(0.0026)):.2f} of that curvature radius")

head("2. When the first light expires (constant Lambda)")
HL = H0*math.sqrt(OL)
RH = c/HL
T0 = 2.7255
lam = 2*math.pi*hbar*c/(2.701*kB*T0)
a_late = (Om/(4*OL))**(1/3)      # a(t) -> a_late * exp(HL t)
N = math.log(RH/lam)
t_exp = (N - math.log(a_late))/HL
print(f"  de Sitter horizon radius {RH/Gly:.1f} Gly, e-fold time {1/HL/yr/1e9:.1f} Gyr")
print(f"  mean CMB photon wavelength {lam*1e3:.2f} mm; needs {N:.1f} e-folds to outgrow the horizon")
print(f"  that happens {t_exp/yr/1e12:.2f} trillion years after the bang")
nph = 410.7e6
Nph = nph*4/3*math.pi*RH**3
t_one = (math.log(Nph)/3 - math.log(a_late))/HL
print(f"  CMB photons inside the horizon drop below one at {t_one/yr/1e12:.2f} trillion years")
TdS = hbar*HL/(2*math.pi*kB)
print(f"  leftover horizon temperature {TdS:.1e} K")
SdS = math.pi*RH**2/(hbar*G/c**3)
print(f"  horizon entropy (cap on all records) {SdS:.1e} nats = {SdS/math.log(2):.1e} bits")
Msun = 1.98892e30
tev = lambda M: 5120*math.pi*G**2*M**3/(hbar*c**4)
for M in (1e10, 1e11):
    print(f"  black hole of {M:.0e} Msun evaporates in {tev(M*Msun)/yr:.0e} yr")
Mlast = (hbar*c**4*1.0/(5120*math.pi*G**2))**(1/3)
print(f"  last second of evaporation: {Mlast:.2e} kg -> {Mlast*c**2:.1e} J")

head("3. Ideal light versus real light (the trace)")
e2 = 4*math.pi*alpha
# QED plasma (photons + e+-) to order e^2: P/T^4 = 11 pi^2/180 - 5 e^2/288; de/dlnT = e^3/(12 pi^2)
trace = -(5/288)*2*e2*e2/(12*math.pi**2)
rho = 11*math.pi**2/60
print(f"  electron-photon plasma at MeV temperatures: trace = {trace:.1e} T^4, i.e. {abs(trace)/rho:.1e} of its energy density")
print(f"  photons today: {5.38e-5:.1e} of the energy budget, zero classical trace")
T_over_rho = (Om + 4*OL)
print(f"  trace today from matter + Lambda: {T_over_rho:.2f} x critical density; so scalar curvature R = {T_over_rho*3:.2f} H0^2/c^2")
R = 3*T_over_rho*(H0/c)**2
print(f"  R = {R:.2e} m^-2")

head("4. Anomaly-driven inflation: the size problem")
# S = (MP^2/2)(R + R^2/(6 M^2)) -> R^2 coefficient MP^2/(12 M^2); amplitude As = N^2 M^2/(24 pi^2 MP^2)
As = 2.1e-9
for Ne in (50, 55, 60):
    M = math.sqrt(24*math.pi**2*As)/Ne
    coeff = 1/(12*M**2)
    print(f"  N={Ne}: M = {M:.2e} MP = {M*MP:.2e} GeV, R^2 coefficient {coeff:.1e}, n_s = {1-2/Ne:.4f}, r = {12/Ne**2:.4f}")
# Standard Model fields: box-R / R^2 type coefficient (1/2880 pi^2)(N0 + 3 N_weyl - 18 N1), minimal set
N0, Nw, N1 = 4, 45, 12
bR = abs(N0 + 3*Nw - 18*N1)/(2880*math.pi**2)
print(f"  Standard Model fields give ~{bR/12:.1e}; shortfall ~10^{math.log10(1/(12*(math.sqrt(24*math.pi**2*As)/55)**2)/(bR/12)):.0f}")

head("5. First light through the gap: scalaron decay")
M = math.sqrt(24*math.pi**2*As)/55       # MP units
G_h = 4*M**3/(192*math.pi)               # four real Higgs components, minimally coupled
gauge = {"gluons": (8, -7.0, 0.027), "SU(2) bosons": (3, -19/6, 0.025), "hypercharge boson": (1, 41/6, 0.0135)}
tot = 0
for k, (n, b, a) in gauge.items():
    g = n*(b*a)**2*M**3/(1536*math.pi**3)
    tot += g
    print(f"  {k:18s}: {g/G_h:.1e} of the Higgs channel")
print(f"  massless force carriers together: {tot/G_h:.1e}, all of it through the trace anomaly")
Gam = G_h + tot
Trh = (90/(math.pi**2*106.75))**0.25*math.sqrt(Gam)
print(f"  reheating temperature ~ {Trh*MP:.1e} GeV")

head("6. How much of the witnessing is light")
ngam = 410.7
sigT = 6.6524587e-25
rg = ngam*sigT*2.998e10
print(f"  a free electron today scatters a CMB photon every {1/rg/yr:.0f} yr")
Tnu = 1.945*kB_eV*1e-9       # GeV
nnu = 6*0.75*1.2020569/math.pi**2*(1.945*kB_eV/1.973269804e-5)**3
E2 = 15*1.0369278/1.2020569*Tnu**2
sig = GF**2*E2/math.pi*hc2
rn = nnu*sig*2.998e10
print(f"  relic neutrinos ({nnu:.0f}/cm^3, massless): every {1/rn/yr:.0e} yr -> light is {rg/rn:.0e} times busier")
for m in (0.05, 0.1):
    v = 3.15*1.945*kB_eV/m
    s2 = GF**2*(m*1e-9)**2/math.pi*hc2
    r2 = nnu*s2*2.998e10*min(1, v)
    print(f"  with a neutrino mass of {m} eV: light is {rg/r2:.0e} times busier")

head("7. The edge: one bounce off a wall moving at Lorentz factor gamma")
for gam in (10, 1e3, 1e6):
    b = math.sqrt(1-1/gam**2)
    f = 1/(gam**2*(1+b)**2)
    print(f"  gamma = {gam:.0e}: light keeps {f:.1e} of its energy (1/(4 gamma^2) = {1/(4*gam**2):.1e})")

head("8. The M-theory vacuum: decay to nothing")
Ml11 = 1/5.2e-8          # M4 * l11
for L in (122.6, 185.3, 187, 196.5):
    Rk = L/(2*math.pi)*Ml11
    # Euclidean 5d Schwarzschild: I = beta*M - S with M = 3 pi R^2/(8 G5), S = pi^2 R^3/(2 G5), beta = 2 pi R,
    # G5 = 2 pi R G4 and 1/G4 = 8 pi M4^2  ->  I = pi R^2/(8 G4) = pi^2 R^2 M4^2
    G4 = 1/(8*math.pi); G5 = 2*math.pi*Rk*G4
    B = 2*math.pi*Rk*3*math.pi*Rk**2/(8*G5) - math.pi**2*Rk**3/(2*G5)
    assert abs(B/(math.pi**2*Rk**2) - 1) < 1e-12
    print(f"  circle of circumference {L} l11: Witten exponent pi^2 R^2 M4^2 = {B:.1e}")
print(f"  Hawking-Moss exponent quoted earlier: 5.2e34")
Hds = math.sqrt(7.0e-35/3)
print(f"  horizon radius c/H = {1.973269804e-16/(Hds*MP):.1e} m; proton radius 8.4e-16 m; horizon temperature {Hds*MP/(2*math.pi):.1f} GeV")

head("9. A light ray at the edge (Witten's bubble of nothing, traced)")
# ds^2 = dr^2/(1-R^2/r^2) - r^2 dtau^2 + ... ; null: dr/dtau = -/+ r sqrt(1-R^2/r^2), exact solution r = R cosh(tau - tau0)
import sympy as sp
t, t0, Rr = sp.symbols('tau tau0 R', positive=True)
r = Rr*sp.cosh(t - t0)
null = sp.simplify(sp.diff(r, t)**2 - r**2*(1 - Rr**2/r**2))
print("  null condition residual:", null, "-> the ray reaches r = R at tau0 and comes back out")
tau0 = 5.0
f = lambda T0: (0.5*math.exp(T0), 0.5*math.exp(-T0))      # incoming x+t, outgoing x-t in units of R
d = 1e-6
(u1, v1), (u2, v2) = f(tau0), f(tau0+d)
ratio = abs((u2-u1)/(v2-v1))
g = math.cosh(tau0)
print(f"  frequency ratio for an approaching edge {ratio:.4e}; double Doppler (1+b)/(1-b) at gamma={g:.2f}: {(g+math.sqrt(g*g-1))**2:.4e}")
print(f"  a receding edge gives the inverse: {1/ratio:.2e} = 1/(4 gamma^2) = {1/(4*g*g):.2e}")
