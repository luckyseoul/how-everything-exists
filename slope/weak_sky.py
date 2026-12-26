"""Score the settled histories in weak.json on the full Planck maps. See weak.md.

Nothing is tuned here except the optical depth and Planck's own foreground and calibration numbers. The densities, the expansion rate,
the slope and the curve are the ones the distance fit chose, with the three compressed sky numbers free to move with the radiation.
Needs the Planck files from get_sky.sh and the distances from fits/get_data.sh. Run python3 slope/weak_sky.py. Writes weak_sky.json.
"""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import primordial
import slope
from sky import totals
from sky_likelihood import Planck
from sky_theory import HERE, SCALE, compute


def spectrum(row):
    radius = 2997.92458/(row['h']*np.sqrt(row['curve']))
    _, _, _, k, ps, pt, _, As, r = primordial.table(slope.trajectory(row), radius, row)
    return (k, ps, pt), float(As), float(r)


def score(name):
    data = json.loads((HERE/'weak.json').read_text())['settled'][name]
    row, fit = data['run'], data['fit']
    table, As, r = spectrum(row)
    like, x, f = Planck(), np.array([row['h'], fit['wb'], fit['wbc'], 0., row['tilt'], .055]), None
    for _ in range(3):
        step = .45*SCALE[5]*np.eye(6)[5]
        mid, low, high = [compute(('field', list(p), 1.), row, table)[0] for p in (x, x-step, x+step)]
        dx, f, _, _ = like.fit(np.vstack([mid, (high-low)/.9]), False, f)
        x[5] += SCALE[5]*dx[0]
        if abs(dx[0]) < .065:
            break
    out = dict(x=x.tolist(), As=As, r=r)
    for tag, accuracy in (('search', 1.), ('tighter', 1.3)):
        vec, derived = compute(('field', list(x), accuracy), row, table)
        _, f, parts, err = like.fit(np.array([vec]), False, f)
        out[tag] = dict(parts=parts, Plik_error=err, derived=derived, **totals(parts))
    return out


if __name__ == '__main__':
    names = list(json.loads((HERE/'weak.json').read_text())['settled'])
    with ProcessPoolExecutor(max_workers=2) as pool:
        out = dict(zip(names, pool.map(score, names)))
    flat = json.loads((HERE/'sky_checks.json').read_text())
    for name, r in out.items():
        r['against_flat'] = {k: r['tighter'][k]-flat['flat_'+k]['profiled'][k] for k in ('cmb', 'joint')}
        print(name, r['against_flat'], r['tighter']['parts'])
    (HERE/'weak_sky.json').write_text(json.dumps(out, indent=1, allow_nan=False)+'\n')
