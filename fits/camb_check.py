#!/usr/bin/env python3
"""Compares background.c with CAMB, the standard code, for a flat and a curved universe with w0-wa dark energy."""
import camb
import numpy as np
from scipy.interpolate import CubicSpline

from universe import CONSTANT, W0WA, Ng, bg

z = np.array([.1, .3, .5, .7, 1, 1.5, 2.3, 3, 10, 100, 1000.])
worst = 0
for h, wb, wbc, Ok, w0, wa in ((.68, .0224, .142, 0, -1, 0), (.676, .02228, .1416, .0028, -1, 0), (.67, .0223, .142, 0, -.84, -.6), (.67, .0223, .142, .003, -.85, -.4)):
    p = camb.set_params(H0=100*h, ombh2=wb, omch2=wbc-wb, omk=Ok, mnu=.06, nnu=3.044, num_massive_neutrinos=1, w=w0, wa=wa, dark_energy_model='ppf')
    r = camb.get_background(p)
    ref = r.comoving_radial_distance(z)
    model = CONSTANT if (w0, wa) == (-1, 0) else W0WA
    err, (E2, rho, w, DC) = bg(h, wb, wbc, Ok, model, w0, wa)
    assert not err
    mine = CubicSpline(Ng, DC)(-np.log1p(z))*2997.92458/h
    d = np.abs(mine/ref-1).max()
    worst = max(worst, d)
    print(f"h={h} Omega_k={Ok} w0={w0} wa={wa}: largest difference {d*1e6:.1f} parts per million")
print(f"worst: {worst*1e6:.1f} ppm")
assert worst < 1e-5
