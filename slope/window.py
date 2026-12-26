"""Finite scan of coupling vs top input for the four-real-component heating test."""
from concurrent.futures import ProcessPoolExecutor
import json

import lattice


if __name__ == '__main__':
    grid = [dict(xi=xi,mt=mt,mh=125.2,nc=4) for mt in (171.2,171.3,172.5)
            for xi in (2.,3.5,4.,4.5,5.,5.5,6.,6.5,8.)]
    row = lattice.background()[0]
    with ProcessPoolExecutor(max_workers=5) as pool:
        cases = list(pool.map(lattice.task,grid))
    result = dict(background={k:row[k] for k in ['M2','g','bump','H_end_GeV','dark']},cases=cases)
    file = lattice.HERE/'window.json'

    # Repeat the interior sample and its upper neighbor with new random phases,
    # and run the middle coupling longer to check for delayed growth.
    trials = [dict(xi=xi,mt=171.3,mh=125.2,nc=4,seed=s) for xi in (5.,5.5,6.,6.5) for s in (11,19)]
    trials += [dict(xi=5.5,mt=171.3,mh=125.2,nc=4,end=3.1),
               dict(xi=5.5,mt=171.3,mh=125.2,nc=4,n=64),
               dict(xi=5.5,mt=172.5,mh=125.2,nc=4,n=64,dt=.02)]
    with ProcessPoolExecutor(max_workers=5) as pool:
        tests = list(pool.map(lattice.task,trials))
    result['repeat'] = tests
    file.with_suffix('.tmp').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
    file.with_suffix('.tmp').replace(file)
