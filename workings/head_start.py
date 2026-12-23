#!/usr/bin/env python3
"""How much of early galaxy formation is owed to the matter that light can't touch?"""
import numpy as np, camb
from camb import model

def run(ombh2, omch2, label):
    p = camb.CAMBparams()
    p.set_cosmology(H0=67.36, ombh2=ombh2, omch2=omch2, mnu=0.0, omk=0, tau=0.054)
    p.InitPower.set_params(As=2.1e-9, ns=0.965)
    p.set_matter_power(redshifts=[1060., 30., 14., 10., 0.], kmax=200.0)
    p.NonLinear = model.NonLinear_none
    r = camb.get_results(p)
    print(f"\n{label}")
    # smoothed fluctuation for the mass of an early galaxy's halo
    h = 0.6736
    rho = (ombh2 + omch2) * 2.77536627e11            # Msun / Mpc^3
    PK = r.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False)
    k = np.logspace(-4, np.log10(130), 6000)
    for M in (1e8, 1e10, 1e11):
        R = (3*M/(4*np.pi*rho))**(1/3)
        x = k*R
        W = 3*(np.sin(x) - x*np.cos(x))/x**3
        out = []
        for z in (14., 10., 0.):
            s2 = np.trapezoid(k**3*PK.P(z, k)*W**2/(2*np.pi**2), np.log(k))
            out.append(np.sqrt(s2))
        print(f"  {M:.0e} Msun: sigma(z=14) = {out[0]:.2e}, sigma(z=10) = {out[1]:.2e}, sigma(0) = {out[2]:.2e}")
    return r

r = run(0.02237, 0.1200, "Our universe (84% of matter doesn't feel light)")
# ratio of dark to ordinary clumping when light lets go
tr = r.get_matter_transfer_data()
T = tr.transfer_data
kk = T[model.Transfer_kh-1, :, 0]
zs = list(r.Params.Transfer.PK_redshifts[:r.Params.Transfer.PK_num_redshifts])
iz = int(np.argmin(np.abs(np.array(zs) - 1060)))
print("redshifts stored:", zs, "using", zs[iz])
dc = T[model.Transfer_cdm-1, :, iz]; db = T[model.Transfer_b-1, :, iz]
print("\nWhen light lets go of ordinary matter (z = 1060): dark clumping / ordinary clumping")
for kt in (0.5, 1.0, 2.0, 5.0):
    i = int(np.argmin(np.abs(kk*0.6736 - kt)))
    print(f"  k = {kk[i]*0.6736:.2f} /Mpc: {abs(dc[i]/db[i]):.0f}x")
run(0.14237, 1e-6, "Same total matter, all of it coupled to light")
print()
zeq = r.get_derived_params()['zeq']
print("equality at z =", round(zeq), " age", round(r.physical_time(zeq)*1e6), "kyr; light releases matter at z =", round(r.get_derived_params()['zdrag']),
      " age", round(r.physical_time(r.get_derived_params()['zdrag'])*1e6), "kyr")
