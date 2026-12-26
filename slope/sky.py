"""Local profiles of the Planck 2018 likelihood, alone and with DESI DR2 and Union3."""
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from sky_grid import cached, stencil, shifts
from sky_theory import HERE, ORIGINAL, LCDM, SCALE
from sky_likelihood import Planck, NAMES

AXES = ['h','wb','wbc','log_As_ratio','ns','tau']
CASES = {'fixed':('field',False,[5]), 'flat_cmb':('flat',False,shifts('flat')),
         'flat_joint':('flat',True,shifts('flat')), 'field_cmb':('field',False,shifts('field')),
         'field_joint':('field',True,shifts('field'))}


def totals(parts):
    return {'cmb':sum(v for k,v in parts.items() if k not in ('DESI','Union3')),
            'joint':sum(parts.values())}


def fit_case(pool,like,tag):
    label,joint,ix = CASES[tag]
    x = np.array(LCDM if label=='flat' else ORIGINAL)
    mode = 'joint' if joint else 'cmb'
    f = None
    trace = []
    best = None
    for i in range(4):
        v,jac,d = stencil(pool,label,x,ix)
        dx,f,pred,err = like.fit(np.vstack([v,jac]),joint,f)
        x[ix] += SCALE[ix]*dx
        vec,d = cached((label,x.tolist(),1.))
        _,f,parts,diff = like.fit(np.array([vec]),joint,f)
        scores = totals(parts)
        trace.append(dict(max_shift=float(max(abs(dx))),predicted=totals(pred)[mode],
                          actual=scores[mode],Plik_error=max(err,diff)))
        print(tag,i,x,trace[-1],flush=True)
        if best is None or scores[mode]<best[mode]:
            best = dict(x=dict(zip(AXES,x)),free=[AXES[j] for j in ix],nuisance=dict(zip(NAMES,f)),
                        derived=d,parts=parts,**scores)
        if i and max(abs(dx))<.065:
            break
    best['steps'] = trace
    return best


def main():
    like = Planck()
    out = {'reference':like.reference,'profiles':{}}
    with ProcessPoolExecutor(max_workers=int(os.getenv('WORKERS','5'))) as pool:
        for tag in CASES:
            result = fit_case(pool,like,tag)
            out['profiles'][tag] = result
    (HERE/'sky.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
