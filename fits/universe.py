"""How a universe expands. Wraps background.c, which is compiled the first time it is needed (needs gcc).

h: expansion rate today / 100. wb: ordinary matter. wbc: ordinary + dark matter. Ok: the curve of space, positive when it curves open.
Dark energy: CONSTANT, W0WA (dials w0 and wa) or FADING (one dial, lambda: a field rolling down an exponential slope).
FADING takes a second number, the floor: the share of today's push that never runs down. It is 0 unless floor.py sets it.
"""
import ctypes
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, "background.so")
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(os.path.join(HERE, "background.c")):
    subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", SO, os.path.join(HERE, "background.c"), "-lm"])
L = ctypes.CDLL(SO)
P = ctypes.POINTER(ctypes.c_double)
dd = ctypes.c_double

CONSTANT, W0WA, FADING = 0, 1, 2                     # dark energy models in background.c
N0, n = -np.log(1101.), 1600                          # ln(size) from z = 1100 to today
Ng = np.linspace(N0, 0, n+1)
buf = [np.empty(n+1) for _ in range(4)]               # expansion rate squared, dark energy, w, distance
ptr = [b.ctypes.data_as(P) for b in buf]


def bg(h, wb, wbc, Ok, model, p1=0., p2=0.):
    r = L.bg(dd(h), dd(wb), dd(wbc), dd(Ok), model, dd(p1), dd(p2), dd(N0), n, *ptr)
    return r, buf


def set_mnu(m):
    """Total weight of the neutrinos in electronvolts, all of it in one of the three. 0.06 unless neutrinos.py changes it."""
    L.set_mnu(dd(m))


def curv(x, Ok):
    if abs(Ok) < 1e-9:
        return x
    s = np.sqrt(abs(Ok))
    return np.sinh(s*x)/s if Ok > 0 else np.sin(s*x)/s


def history(h, wb, wbc, Ok, model, p1, p2, ago):
    """Strength of dark energy compared with today, at the given times (billions of years ago)."""
    r, (E2, rho, w, DC) = bg(h, wb, wbc, Ok, model, p1, p2)
    assert not r
    f = 1/np.sqrt(E2)
    dN = Ng[1]-Ng[0]
    back = np.concatenate([np.cumsum((.5*dN*(f[1:]+f[:-1]))[::-1])[::-1], [0]])*977.792/(100*h)   # Gyr
    return np.interp(ago, back[::-1], rho[::-1])/rho[-1]
