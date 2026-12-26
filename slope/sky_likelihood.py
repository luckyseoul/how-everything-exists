"""Planck 2018 Plik TTTEEE, Commander TT, SimAll EE and lens reconstruction.

For speed, project the full Plik covariance onto the span of the foregrounds
and local CAMB responses per channel pair. Check scores with unmodified clipy.
"""
import os
os.environ['CLIPY_NOJAX'] = '1'
import clipy
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from sky_theory import HERE, split

DATA = HERE.parent/'fits/data/sky/baseline/plc_3.0'
FILES = ('hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik','low_l/commander/commander_dx12_v3_2_29.clik',
         'low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik',
         'lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing')
# Planck's plik_recommended_priors.txt and the matching Cobaya TTTEEE defaults.
NAMES = ['A_cib_217','xi_sz_cib','A_sz','ps_A_100_100','ps_A_143_143','ps_A_143_217',
         'ps_A_217_217','ksz_norm','gal545_A_100','gal545_A_143','gal545_A_143_217',
         'gal545_A_217','galf_TE_A_100','galf_TE_A_100_143','galf_TE_A_100_217',
         'galf_TE_A_143','galf_TE_A_143_217','galf_TE_A_217','calib_100T','calib_217T','A_planck']
MU = np.array([8.6,10.6,23.5,91.9,.130,.130,.46,.207,.69,1.938,1.0002,.99805,1.])
STD = np.array([2.,2.,8.5,20.,.042,.036,.09,.072,.09,.54,.0007,.00065,.0025])
CENTER = np.r_[[46.,.5,6.,250.,48.,48.,113.,1.],MU]
STEP = np.r_[[8.,.2,1.5,20.,8.,10.,12.,1.5],STD]
LIMITS = [(0.,200.),(0.,1.),(0.,10.)]+[(0.,400.)]*4+[(0.,10.)]
BOUNDS = [((a-c)/s,(b-c)/s) for (a,b),c,s in zip(LIMITS,CENTER,STEP)]+[(-9.,9.)]*13


def penalty(f):
    return float(np.sum(((f[8:]-MU)/STD)**2)+((f[7]+1.6*f[2]-9.5)/3.)**2)


def cmb(vec):
    tt,ee,te = split(vec)[:3]
    cls = np.zeros((6,2509))
    cls[0],cls[1],cls[3] = tt,ee,te
    return cls


class Planck:
    def __init__(self):
        self.high,self.low,self.pol,self.lens = [clipy.clik(str(DATA/file)) for file in FILES]
        self.reference = [float(l(l.default_par)) for l in (self.high,self.low,self.pol,self.lens)]
        if not np.allclose(self.reference,[-1172.465418,-11.625741,-197.989792,-4.421024],rtol=0,atol=2.e-5):
            raise ArithmeticError('Planck reference vector check failed')
        c = self.high._internal
        self.c = c
        self.base = dict(zip(self.high.extra_parameter_names,self.high.default_par[-len(self.high.extra_parameter_names):]))
        self.base.update(dict.fromkeys(NAMES[:18],0.))
        if c.free_calib is not None or c.siginv.shape!=(2289,2289) or len(c.cmp)!=14:
            raise ValueError('Unexpected Planck data layout')
        # Additive components are linear in their amplitudes. The cross term
        # uses xi times sqrt(A_sz A_cib). The last three components multiply.
        def templates(**kwargs):
            return c.get_model_rq(np.zeros((6,2509)),self.base|kwargs,max_cmp=11).ravel()[c.oo]
        self.constant = templates()
        self.fg = np.array([templates(**{k:1.})-self.constant for k in NAMES[:18]])
        self.fg[1] = templates(xi_sz_cib=1.,A_sz=1.,A_cib_217=1.)-self.constant-self.fg[0]-self.fg[2]
        self.channels = c.oo%(c.m*c.m)
        self.ell = np.arange(2,30)
        self.ee = CubicSpline(np.arange(3000)+.5,self.pol._internal.probEE.T,axis=0)

    def project(self,vectors):
        c = self.c
        # Give each distinct T/E frequency pair its own calibration multiplier.
        all_cmb = np.array([c._get_cmb_rq(cmb(v),True).ravel()[c.oo] for v in vectors])
        all_cmb[0] += self.constant
        basis = np.vstack([all_cmb,self.fg])
        ch, k = np.nonzero(np.array([[np.any(line[self.channels==a]) for line in basis]
                                      for a in np.unique(self.channels)]))
        ch = np.unique(self.channels)[ch]
        M = np.column_stack([c.rqh_f, -(basis[k]*(self.channels==ch[:,None])).T])
        P = M.T@(c.siginv@M)
        def score(y,f):
            q = self.base | dict(zip(NAMES[-3:],f[-3:]))
            g = c.cmp[-3].compute_component(q,shape=(1,c.m,c.m)).ravel()/f[-1]**2
            pars = np.concatenate((y,f[:18]))
            pars[len(y)+1] *= np.sqrt(max(0.,f[0]*f[2]))
            z = np.r_[1.,g[ch]*pars[k]]
            return float(z@P@z)
        return score

    def other(self,v,a,smooth):
        tt,ee,te,pp,bao,sn = split(v)
        low = -2*float(self.low(np.r_[tt[:30],a]))
        if smooth:
            l = self.ell
            idx = ee[l]*l*(l+1)/(2*np.pi*a*a*self.pol._internal.stepEE)
            pol = -2*float(self.ee(idx).trace())
        else:
            pol = -2*float(self.pol(np.r_[ee[:30],a]))
        lens = -2*float(self.lens(np.r_[pp,tt[:2501],ee[:2501],te[:2501],a]))
        return dict(lowT=low,lowE=pol,lensing=lens,DESI=float(bao@bao),Union3=float(sn@sn))

    def exact(self,v,f):
        d = self.base|dict(zip(NAMES,f))
        high = -2*float(self.high(cmb(v),d))
        return dict(Plik=high,**self.other(v,f[-1],False),priors=penalty(f))

    def fit(self,vectors,joint,start=None,trust=3.):
        """Use a smooth interpolation only to guide the search through SimAll steps."""
        p = self.project(vectors)
        n = len(vectors)-1
        def obj(x):
            y = np.r_[1.,x[:n]]
            f = CENTER+x[n:]*STEP
            o = self.other(y@vectors,f[-1],True)
            return (p(y,f)+o['lowT']+o['lowE']+o['lensing']+penalty(f)
                    +(o['DESI']+o['Union3'] if joint else 0.))
        x = np.r_[np.zeros(n),np.zeros(len(CENTER)) if start is None else (start-CENTER)/STEP]
        res = minimize(obj,x,bounds=[(-trust,trust)]*n+BOUNDS,method='SLSQP',
                       options={'eps':2e-5,'ftol':2e-7,'maxiter':160})
        if not res.success or not np.isfinite(res.fun):
            raise ArithmeticError(res.message)
        y = np.r_[1.,res.x[:n]]
        f = CENTER+STEP*res.x[n:]
        score = self.exact(y@vectors,f)
        diff = abs(p(y,f)-score['Plik'])
        if diff > 1.e-5:
            raise ArithmeticError(f'Fast and direct Plik disagree by {diff}')
        return res.x[:n], f, score, diff


if __name__=='__main__':
    from sky_grid import cached,ORIGINAL,LCDM
    import time
    l = Planck()
    for k,x in [('field',ORIGINAL),('flat',LCDM)]:
        v,d = cached((k,x,1.))
        t = time.time()
        print(k,l.fit(np.array([v]),True),time.time()-t,flush=True)
