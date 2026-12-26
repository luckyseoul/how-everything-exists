"""Continue the moving fields on reduced grids, with and without current loss."""
from concurrent.futures import ProcessPoolExecutor
import json
from live_current import HERE,run


if __name__=='__main__':
    cases=dict(undamped=dict(n=16,partners=0.),base=dict(n=16),tight=dict(n=16,cut=9.),
               time=dict(n=16,dt=.01))
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs={k:pool.submit(run,**a,end=4.5) for k,a in cases.items()}
        data={k:f.result() for k,f in jobs.items()}
    (HERE/'current_long.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
