"""Check whether the early split persists in longer, smaller boxes."""
import json
from concurrent.futures import ProcessPoolExecutor
from plasma import task, HERE

if __name__=='__main__':
    jobs=[dict(xi=x,n=n,L=32/3,end=3.4) for n in (24,16) for x in (4.5,4.)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(task,jobs))
    (HERE/'later_pairs.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')
