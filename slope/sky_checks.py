"""Tighter Boltzmann settings and fixed-cosmology tests and nuisance reprofiling."""
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from sky import CASES, AXES, totals
from sky_likelihood import NAMES, Planck
from sky_theory import compute, HERE


def checks(profiles):
    like = Planck()
    jobs = {}
    for tag in CASES:
        jobs[tag] = (tag, CASES[tag][0],1.3)
    for variant in ['powerlaw','standard','wall','no_low_p']:
        jobs[variant] = ('fixed',variant,1.3)
    inputs = [(label,[profiles[t]['x'][key] for key in AXES],accuracy) for t,label,accuracy in jobs.values()]
    results = {}
    with ProcessPoolExecutor(max_workers=int(os.getenv('WORKERS','4'))) as pool:
        for (key,(t,label,accuracy)),(vec,derived) in zip(jobs.items(),pool.map(compute,inputs)):
            f = np.array([profiles[t]['nuisance'][k] for k in NAMES])
            parts = like.exact(vec,f)
            results[key] = dict(profile=t,label=label,accuracy=accuracy,derived=derived,parts=parts,**totals(parts))
            if key in CASES:
                _,fit,score,err = like.fit(np.array([vec]),CASES[key][1],f)
                results[key]['profiled'] = dict(nuisance=dict(zip(NAMES,fit)),parts=score,
                                                 Plik_error=err,**totals(score))
                print(key,'profiled',totals(score),flush=True)
            print(key,totals(parts),flush=True)
    return results


if __name__=='__main__':
    profiles = json.loads((HERE/'sky.json').read_text())['profiles']
    out = checks(profiles)
    (HERE/'sky_checks.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
