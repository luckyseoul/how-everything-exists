"""Sensitivity of the tensor temperature quadrupole to the bubble-wall correction.

CAMB 2.0.5. Compare the two primordial states below p=10 using the tensor TT
transfer. Extrapolation below the smallest CAMB q is a diagnostic, not a bound.
"""
import json

import camb
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline

from sky_theory import FIELD, HERE, ORIGINAL, history


def quadrupole(boost):
    h,b,m,_,ns,tau = ORIGINAL
    ok,extra = FIELD['curve'],FIELD['leftover']
    params = camb.CAMBparams()
    params.set_cosmology(H0=100*h,ombh2=b,omch2=m-b,omk=ok,mnu=.06,num_massive_neutrinos=1,
                         nnu=3.044+extra,TCMB=2.7255,tau=tau)
    a,w = history(h,m,ok,extra,FIELD['lam'])
    params.set_dark_energy_w_a(a,w,dark_energy_model='fluid')
    k,ps,pt = np.loadtxt(HERE/'primordial.dat').T
    params.set_initial_power_table(k,ps,pt,effective_ns_for_nonlinear=ns)
    params.WantTensors = True
    params.WantScalars = False
    params.DoLensing = False
    params.max_l_tensor = 100
    params.max_eta_k_tensor = 600.
    params.Accuracy.TimeStepBoost = boost
    result = camb.get_results(params)
    tr = result.get_cmb_transfer_data('tensor')
    radius = json.loads((HERE/'primordial.json').read_text())['radius_Mpc']
    nu = tr.q*radius
    d = tr.delta_p_l_k[0,0]
    # Reconstruct the standard quadrupole to check normalization.
    def project(p,power,transfer):
        return 18*(2.7255e6)**2*simpson((p*p+3)/(p*p+1)*power*transfer**2,x=np.log(p))
    base = result.get_tensor_cls(lmax=20,CMB_unit='muK')[2,0]
    estimate = project(nu,params.tensor_power(np.sqrt(3+nu**2)/radius),d)
    if tr.L[0] != 2 or abs(estimate/base-1)>.01:
        raise ArithmeticError('normalization check')
    p,_,correction,_,wall = np.loadtxt(HERE/'primordial_wall.dat').T
    standard = wall*np.tanh(np.pi*p/2)/correction
    flat = CubicSpline(nu,d)(np.maximum(p,nu[0]))
    smooth = flat.copy()
    below = p<nu[0]
    smooth[below] = np.polyval(np.polyfit(nu[:6]**2,d[:6],1),p[below]**2)
    return dict(time_step_boost=boost,pmin=float(nu[0]),base=base,recovered=estimate,
                difference_flat=project(p,wall-standard,flat),difference_even=project(p,wall-standard,smooth))


if __name__ == '__main__':
    out = []
    for boost in (4.,6.,10.):
        out.append(quadrupole(boost))
        print(out[-1],flush=True)
    (HERE/'primordial_tt.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
