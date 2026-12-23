"""How well a universe fits the distance data: DESI DR2 distances, three numbers from the oldest light, and supernovae.

Parameters, in order: h, wb, wbc, then Ok if space may curve, then the dark energy dials. See universe.py for what they mean.
"""
import os

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

from universe import FADING, HERE, W0WA, Ng, bg, curv

DATA = os.path.join(HERE, "data")

# Sound horizons from CAMB on a small grid. Delete sound_horizon.npz to recompute it (needs camb).
GRID = os.path.join(HERE, "sound_horizon.npz")
if not os.path.exists(GRID):
    import camb
    B = np.linspace(.0215, .0230, 7)
    M = np.linspace(.134, .150, 9)
    a = np.empty((3, 7, 9))
    for i, b in enumerate(B):
        for j, m in enumerate(M):
            p = camb.set_params(H0=67.5, ombh2=b, omch2=m-b, mnu=.06, nnu=3.044, num_massive_neutrinos=1)
            d = camb.get_background(p).get_derived_params()
            a[:, i, j] = d['zstar'], d['rstar'], d['rdrag']
    np.savez(GRID, B=B, M=M, a=a)
R = np.load(GRID)
spl = [RectBivariateSpline(R['B'], R['M'], R['a'][k]) for k in range(3)]

# The oldest light, compressed to (theta*, omega_b, omega_bc): DESI DR2 paper, arXiv:2503.14738
mu = np.array([.01041, .02223, .14208])
Cc = 1e-9*np.array([[.006621, .12444, -1.1929], [.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]])
Ic = np.linalg.inv(Cc)

BAO = os.path.join(DATA, "bao_data", "desi_bao_dr2", "desi_gaussian_bao_ALL_GCcomb_")
if not os.path.exists(BAO+"mean.txt"):
    raise SystemExit("No data yet: run fits/get_data.sh first.")
rows = [ln.split() for ln in open(BAO+"mean.txt") if ln[0] != '#']
zb = np.array([float(x[0]) for x in rows])
vb = np.array([float(x[1]) for x in rows])
kind = [x[2] for x in rows]
Ib = np.linalg.inv(np.loadtxt(BAO+"cov.txt"))
iDM = np.array([t.startswith('DM') for t in kind])
iDH = np.array([t.startswith('DH') for t in kind])


class SN:
    """One supernova set. The overall brightness is left free, so only the shape of the curve counts."""
    def __init__(s, name):
        s.name = name
        if name == 'none':
            return
        D = os.path.join(DATA, "sn_data")
        if name == 'DES-Dovekie':
            f = np.genfromtxt(f'{D}/DES-Dovekie/DES-Dovekie_HD.csv', delimiter=',', names=True)
            s.z, s.zh, s.m = f['zHD'], f['zHEL'], f['MU']
            q = np.load(f'{D}/DES-Dovekie/covtot_inv_000.npz')
            k = len(s.z)
            arr = q[max(q.keys(), key=lambda x: q[x].size)]
            if arr.size == k*k:
                I = arr.reshape(k, k)
            else:
                I = np.zeros((k, k))
                I[np.triu_indices(k)] = arr
                I = I+I.T-np.diag(I.diagonal())
            s.I = I.astype(float)
        elif name == 'DESY5':
            f = np.genfromtxt(f'{D}/DESY5/DES-SN5YR_HD.csv', delimiter=',', names=True)
            s.z, s.zh, s.m = f['zHD'], f['zHEL'], f['MU']
            c = np.loadtxt(f'{D}/DESY5/covsys_000.txt')
            k = int(c[0])
            s.I = np.linalg.inv(c[1:].reshape(k, k)+np.diag(f['MUERR_FINAL']**2))
        elif name == 'Pantheon+':
            f = np.genfromtxt(f'{D}/PantheonPlus/Pantheon+SH0ES.dat', names=True, dtype=None, encoding='utf8')
            c = np.loadtxt(f'{D}/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov')
            k = int(c[0])
            c = c[1:].reshape(k, k)
            g = f['zHD'] > .01
            s.z, s.zh, s.m = f['zHD'][g], f['zHEL'][g], f['m_b_corr'][g]
            s.I = np.linalg.inv(c[np.ix_(g, g)])
        elif name == 'Union3':
            f = np.genfromtxt(f'{D}/Union3/lcparam_full.txt', usecols=(1, 2, 4))
            s.z, s.zh, s.m = f.T
            c = np.loadtxt(f'{D}/Union3/mag_covmat.txt').ravel()
            c = c[1:] if c.size == 22*22+1 else c
            s.I = np.linalg.inv(c.reshape(22, 22))
        else:
            raise ValueError(name)
        s.I1 = s.I.sum(1)
        s.I11 = s.I1.sum()

    def chi2(s, dm):
        if s.name == 'none':
            return 0.
        d = s.m-5*np.log10((1+s.zh)*dm)
        return d@(s.I@d)-(s.I1@d)**2/s.I11


def unpack(th, model, curved):
    h, wb, wbc = th[:3]
    Ok = th[3] if curved else 0.
    ex = list(th[4 if curved else 3:])+[0, 0]
    return h, wb, wbc, Ok, ex[0], ex[1]


def chi2(th, model, curved, sn, full=False):
    """Total misfit. With full=True: the three parts and the curves for expansion, dark energy and w."""
    h, wb, wbc, Ok, p1, p2 = unpack(th, model, curved)
    if not (.4 < h < 1 and .0215 < wb < .023 and .134 < wbc < .15 and abs(Ok) < .2):
        return 1e9
    if model == FADING and not 0 <= p1 < (15 if p2 else 3):
        return 1e9
    if model == W0WA and p1+p2 > -.05:
        return 1e9
    r, (E2, rho, w, DC) = bg(h, wb, wbc, Ok, model, p1, p2)
    if r:
        return 1e9
    zs, rs, rd = [float(q(wb, wbc)[0, 0]) for q in spl]
    ch = 2997.92458/h
    dc = CubicSpline(Ng, DC)
    e2 = CubicSpline(Ng, E2)

    def DM(z):
        return curv(dc(-np.log1p(z)), Ok)*ch
    v = np.array([rs/DM(zs), wb, wbc])-mu
    c1 = v@Ic@v
    dm = DM(zb)
    dh = ch/np.sqrt(e2(-np.log1p(zb)))
    t = np.where(iDM, dm, np.where(iDH, dh, (zb*dm*dm*dh)**(1/3)))/rd-vb
    c2 = t@Ib@t
    c3 = sn.chi2(DM(sn.z)) if sn.name != 'none' else 0.
    if full:
        return c1, c2, c3, (E2.copy(), rho.copy(), w.copy())
    return c1+c2+c3
