"""Small local CAMB stencils. Every reported optimum is recomputed with CAMB."""
from concurrent.futures import ProcessPoolExecutor
import json
import hashlib

import camb
import numpy as np
import scipy

from sky_theory import compute, HERE, ORIGINAL, LCDM, SCALE, SNSET, WBAO, vb, zb, iDM, iDH

CACHE = HERE.parent/'fits/data/sky/boltzmann'
CACHE.mkdir(parents=True,exist_ok=True)


def fingerprint():
    # Include the distance inputs in the cache key. The Planck likelihood itself
    # is always evaluated afresh, only predictions and distances are cached.
    versions = [camb.__version__,np.__version__,scipy.__version__]
    digest = hashlib.sha256(json.dumps(versions).encode())
    for name in ['sky_theory.py','sound.py','../fits/like.py','repeat.json','primordial.dat']:
        digest.update((HERE/name).read_bytes())
    for item in [SNSET.z,SNSET.zh,SNSET.m,SNSET.I,WBAO,vb,zb,iDM,iDH]:
        digest.update(item.tobytes())
    return digest.hexdigest()


DIGEST = fingerprint()


def cached(job):
    if job[0] not in ('flat','field'):
        return compute(job)
    key = hashlib.sha256(json.dumps([DIGEST,job],default=float).encode()).hexdigest()
    f = CACHE/(key+'.npz')
    if not f.exists():
        vec,derived = compute(job)
        np.savez(f,v=vec,d=json.dumps(derived))
    with np.load(f,allow_pickle=False) as v:
        return v['v'],json.loads(str(v['d']))


def shifts(label):
    return [0,1,2,3,4,5] if label=='flat' else [0,1,2,3,5]


def stencil(pool,label,x,indices,step=.45,accuracy=1.):
    points = [np.array(x)] + [np.array(x)+sign*step*SCALE*np.eye(6)[i] for i in indices for sign in (-1,1)]
    values = list(pool.map(cached, [(label,p.tolist(),accuracy) for p in points]))
    vectors = np.array([r[0] for r in values])
    first = (vectors[2::2]-vectors[1::2])/(2*step)
    return vectors[0],first,values[0][1]


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        for label,x in [('field',ORIGINAL),('flat',LCDM)]:
            print(label,stencil(pool,label,x,shifts(label))[2],flush=True)
