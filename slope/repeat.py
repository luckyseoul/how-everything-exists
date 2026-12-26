"""Repeat the distance and grid iteration for the three initial 171.3 GeV candidates."""
import json
from concurrent.futures import ProcessPoolExecutor

import feedback
import lattice


def repeat(job):
    row, params = job
    lattice.OVERRIDE = row
    lattice.background.cache_clear()
    lattice.modes.cache_clear()
    return lattice.task(params)


def test(xi):
    # Initialize from the saved DES-Dovekie reference grid. The next grid uses
    # the field reconstructed from the Union3 fit at that radiation level.
    scan = json.loads((lattice.HERE/'window.json').read_text())['cases']
    trial = next(c for c in scan if c['params']['mt']==171.3 and c['params']['xi']==xi)
    return feedback.diagnostic(('Union3',4,trial['delta_neff'],trial['heat']),
                               mt=171.3,xi=xi,record_stop=True)


if __name__ == '__main__':
    keys = [5.,5.5,6.]
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = dict(zip(map(str,keys),pool.map(test,keys)))
    trials = [dict(seed=11),dict(seed=19),dict(n=64),dict(mt=172.5)]
    with ProcessPoolExecutor(max_workers=5) as pool:
        for data in results.values():
            params = data['field']['params']
            data['repeat'] = list(pool.map(repeat,[(data['run'],dict(params,**v)) for v in trials]))
    file = lattice.HERE/'repeat.json'
    file.with_suffix('.tmp').write_text(json.dumps(results,indent=1,allow_nan=False)+'\n')
    file.with_suffix('.tmp').replace(file)
