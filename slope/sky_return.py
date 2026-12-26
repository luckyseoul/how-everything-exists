"""Rebuild the bubble, spectra, scalar heating and gauge test at the two local fits."""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import lattice
import primordial
import slope
import thermal
from sky import totals
from sky_likelihood import NAMES, Planck
from sky_theory import HERE, FIELD, TARGET, compute


def rebuild(job):
    tag,profile = job
    fit = profile['x']
    slope.AS = 2.1e-9*np.exp(fit['log_As_ratio'])
    heat,dark = FIELD['heat'],FIELD['dark']
    track = []
    for _ in range(8):
        row = slope.solve(FIELD['lam'],FIELD['curve'],fit['h'],fit['wbc'],heat,dark)
        lattice.OVERRIDE = thermal.row = row
        lattice.background.cache_clear()
        lattice.modes.cache_clear()
        scalar = lattice.simulate(**TARGET['field']['params'])
        print(tag,heat,scalar.get('heat'),row['leftover'],flush=True)
        if scalar['stopped']:
            break
        err = abs(scalar['heat']/heat-1)
        track.append(dict(input=heat,output=scalar['heat'],error=err))
        if err < .0002:
            break
        heat,dark = scalar['heat'],row['dark']
    else:
        raise ArithmeticError('Heating did not converge')
    out = dict(x=fit,run=row,scalar=scalar,track=track)
    gauge = thermal.test(dt=.01,threshold=4.,channels=9.)
    if gauge['gauss']>1.e-9 or gauge['energy_error']>.02:
        raise ArithmeticError('Gauge error')
    out['gauge'] = gauge
    print(tag,'gauge',gauge.get('stop'),flush=True)
    if scalar['stopped']:
        return out
    run = slope.trajectory(row)
    radius = 2997.92458/(row['h']*np.sqrt(row['curve']))
    _,_,_,k,ps,pt,_,As,r = primordial.table(run,radius,row)
    x = [row['h'],fit['wb'],fit['wbc'],0.,row['tilt'],fit['tau']]
    vec,derived = compute(('field',x,1.3),row,(k,ps,pt))
    like = Planck()
    f0 = np.array([profile['nuisance'][key] for key in NAMES])
    _,f,parts,err = like.fit(np.array([vec]),tag=='field_joint',f0)
    print(tag,totals(parts),flush=True)
    out.update(As=As,r=r,derived=derived,parts=parts,nuisance=dict(zip(NAMES,f)),Plik_error=err,**totals(parts))
    return out


if __name__=='__main__':
    prof = json.loads((HERE/'sky.json').read_text())['profiles']
    keys = ['field_cmb','field_joint']
    with ProcessPoolExecutor(max_workers=2) as pool:
        out = dict(zip(keys,pool.map(rebuild,[(k,prof[k]) for k in keys])))
    (HERE/'sky_return.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
