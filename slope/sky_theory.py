"""CAMB spectra and distance vectors for the saved 171.3 GeV example and flat LCDM."""
from pathlib import Path
import json
import sys

import camb
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'fits'))
from like import SN, Ib, iDM, iDH, vb, zb
from sound import radiation

TARGET = json.loads((HERE/'repeat.json').read_text())['5.0']
FIELD, FIT = TARGET['run'], TARGET['fit']
SNSET = SN('Union3')
WBAO = np.linalg.cholesky(Ib).T
WSN = np.linalg.cholesky(SNSET.I).T
ORIGINAL = [FIELD['h'], FIT['wb'], FIT['wbc'], 0., FIELD['tilt'], .055]
LCDM = [.674, .02237, .14237, 0., .9649, .0544]
# h, physical baryons, physical baryons + CDM, ln(As/2.1e-9), ns, tau
SCALE = np.array([.003,.00015,.0008,.012,.004,.006])


def history(h, m, ok, extra, lam):
    """Frozen initial scalar on the exponential tail. Shoot to H(1) in units H100."""
    def integrate(amplitude, dense=False):
        def rhs(n,y):
            a = np.exp(n)
            v = amplitude*np.exp(-lam*y[0])
            E = np.sqrt((radiation(a,extra)+m*a+ok*h*h*a*a)/a**4+v+y[1]**2/6)
            return y[1]/E, -3*y[1]+3*lam*v/E
        sol = solve_ivp(rhs,(-15.,0.),(0.,0.),rtol=2.e-11,atol=2.e-14,method='DOP853',dense_output=dense)
        if not sol.success:
            raise ArithmeticError(sol.message)
        if dense:
            return sol.sol
        phi,v = sol.y[:,-1]
        return radiation(1.,extra)+m+ok*h*h+amplitude*np.exp(-lam*phi)+v*v/6-h*h
    amp = brentq(integrate,.01,1.)
    n = np.linspace(-15.,0.,601)
    phi,v = integrate(amp,True)(n)
    w = -1.+2*v*v/(v*v+6*amp*np.exp(-lam*phi))
    return np.exp(n),np.maximum(w,-1+1.e-10)


def compute(job, row=FIELD, table=None):
    """Return unscaled C_ell (microkelvin squared), C_phi_phi (unitless), and whitened distances."""
    label,x,accuracy = job
    h,b,m,logamp,ns,tau = x
    field = label != 'flat'
    ok, extra = (row['curve'],row['leftover']) if field else (0.,0.)
    if label == 'standard':
        extra = 0.
    p = camb.CAMBparams()
    p.set_cosmology(H0=100*h,ombh2=b,omch2=m-b,omk=ok,mnu=.06,num_massive_neutrinos=1,
                    nnu=3.044+extra,TCMB=2.7255,tau=tau)
    if field:
        a,w = history(h,m,ok,extra,row['lam'])
        p.set_dark_energy_w_a(a,w,dark_energy_model='fluid')
        if label == 'powerlaw':
            p.InitPower.set_params(As=2.1e-9*np.exp(logamp),ns=ns,r=row['waves'])
        else:
            k,ps,pt = np.loadtxt(HERE/'primordial.dat').T if table is None else table
            if label == 'wall':
                from primordial_wall import wall_table
                k,ps,pt = wall_table()
            if label == 'no_low_p':
                factor = .001+.999/(1.+(5./(k*114235.))**16)
                ps *= factor
                pt *= factor
            p.set_initial_power_table(k,ps*np.exp(logamp),pt*np.exp(logamp),effective_ns_for_nonlinear=ns)
        p.WantTensors = True
    else:
        p.InitPower.set_params(As=2.1e-9*np.exp(logamp),ns=ns)
    p.set_for_lmax(2800 if accuracy>1 else 2550,
                   lens_potential_accuracy=3 if accuracy>1 else 1,nonlinear=True)
    p.NonLinearModel.set_params(halofit_version='mead2016')
    p.set_accuracy(AccuracyBoost=accuracy,lAccuracyBoost=accuracy,lSampleBoost=accuracy)
    r = camb.get_results(p)
    cls = r.get_total_cls(lmax=2508,CMB_unit='muK',raw_cl=True)
    pp = r.get_lens_potential_cls(lmax=2500,raw_cl=True)[:,0]
    d = r.get_derived_params()
    dm = r.angular_diameter_distance(zb)*(1+zb)
    dh = 299792.458/r.hubble_parameter(zb)
    bao = WBAO@(np.where(iDM,dm,np.where(iDH,dh,(zb*dm*dm*dh)**(1/3)))/d['rdrag']-vb)
    dm = r.angular_diameter_distance(SNSET.z)*(1+SNSET.z)
    mag = SNSET.m-5*np.log10((1+SNSET.zh)*dm)
    sn = WSN@(mag-SNSET.I1@mag/SNSET.I11)
    vec = np.r_[cls[:,0],cls[:,1],cls[:,3],pp,bao,sn]
    if not np.all(np.isfinite(vec)):
        raise ArithmeticError('Nonfinite spectra')
    info = dict(w0=float(w[-1]) if field else -1.,N_eff=float(p.N_eff),YHe=float(p.YHe),
                **{k:float(d[k]) for k in ('age','zstar','rstar','rdrag','thetastar')})
    return vec,info


def split(vec):
    tt,ee,te = vec[:7527].reshape(3,-1)
    return tt,ee,te,vec[7527:10028],vec[10028:10028+len(zb)],vec[10028+len(zb):]


if __name__ == '__main__':
    import time
    for label,x in [('flat',LCDM),('field',ORIGINAL)]:
        start = time.time()
        vec, derived = compute((label,x,1.))
        tt,ee,te,pp,bao,sn = split(vec)
        print(label,time.time()-start,derived,tt[2],pp[80],bao@bao,sn@sn,flush=True)
