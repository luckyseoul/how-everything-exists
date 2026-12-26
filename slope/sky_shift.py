#!/usr/bin/env python3
"""Which way do the oldest light's three numbers move when there is extra radiation?

The distance fits squeeze the oldest light into a sound angle, the ordinary matter and all the matter. Those three were measured with the usual
3.044 neutrino kinds. Give the sky more radiation and it prefers more matter with it, because what its peaks pin down best is the ratio of the two.
Holding the three numbers still while adding radiation is therefore wrong, and by a lot: 0.3 extra kinds moves the matter by 3.5 of its error bars.

This is a forecast. It takes CAMB's spectra, the noise of a Planck-like map, and leaves every other number of the standard universe free. As a
test, it has to give back Planck's own error on the number of neutrino kinds, about 0.18. Writes sky_shift.json. Takes a minute; needs camb.
"""
import json
from pathlib import Path

import camb
import numpy as np

BASE = dict(ombh2=.02223, omch2=.14208-.02223, theta=.010411, As=2.1e-9, ns=.968, tau=.0544, N=3.044)
STEP = dict(ombh2=.0001, omch2=.001, theta=1e-5, As=2e-11, ns=.004, tau=.004, N=.08)
LMAX = 2500


def spectra(p):
    q = camb.set_params(ombh2=p['ombh2'], omch2=p['omch2'], cosmomc_theta=p['theta'], mnu=.06, nnu=p['N'], num_massive_neutrinos=1,
                        As=p['As'], ns=p['ns'], tau=p['tau'], lmax=LMAX+300, lens_potential_accuracy=1)
    c = camb.get_results(q).get_cmb_power_spectra(q, CMB_unit='muK', raw_cl=True)['total'][:LMAX+1]
    return np.array([[c[:, 0], c[:, 3]], [c[:, 3], c[:, 1]]])                     # temperature, their cross, polarization


def forecast(middle, slopes, noise_t, noise_p, beam, sky):
    """Fisher matrix for all seven numbers. Noise in microkelvin-arcminutes, beam in arcminutes."""
    n, l = len(slopes), np.arange(LMAX+1)
    arc = np.pi/180/60
    blur = np.exp(l*(l+1)*(beam*arc/2.3548)**2)
    F = np.zeros((n, n))
    for L in range(30, LMAX+1):
        inv = np.linalg.inv(middle[:, :, L]+np.diag([(noise_t*arc)**2, (noise_p*arc)**2])*blur[L])
        d = [inv@s[:, :, L] for s in slopes]
        F += sky*(2*L+1)/2*np.array([[np.trace(a@b) for b in d] for a in d])
    F[5, 5] += 1/.007**2                                                          # the largest scales pin down when starlight freed the electrons again
    return F


if __name__ == '__main__':
    middle = spectra(BASE)
    slopes = []
    for k, h in STEP.items():
        up, down = (spectra({**BASE, k: BASE[k]+s*h}) for s in (1, -1))
        slopes.append((up-down)/(2*h))
    out = dict(numbers=['sound angle', 'ordinary matter', 'all matter'])
    for name, args in (('planck_like', (33., 70., 7., .6)), ('with_ground_maps', (10., 14., 1.5, .4))):
        F = forecast(middle, slopes, *args)
        s = -np.linalg.solve(F[:6, :6], F[:6, 6])                                 # best values of the other six, per extra neutrino kind
        out[name] = dict(move=[float(s[2]), float(s[0]), float(s[0]+s[1])], error_on_kinds=float(np.linalg.inv(F)[6, 6]**.5))
        print(name, out[name])
    out['fixed_ratio'] = float(.14208*.2271/(1+.2271*3.044))                      # what keeping matter over radiation exactly the same would give
    print('matter per extra kind if its ratio to radiation were kept exactly:', round(out['fixed_ratio'], 5))
    Path(__file__).with_name('sky_shift.json').write_text(json.dumps(out, indent=1)+'\n')
