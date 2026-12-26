"""The other six weak.py starts, now with both sources and screening."""
import json
from concurrent.futures import ProcessPoolExecutor
from plasma import task, HERE

if __name__=='__main__':
    jobs=[dict(xi=x,seed=s,end=2.1) for s in (1083,181,301,1598,11,19) for x in (4.5,4.)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(task,jobs))
    (HERE/'starts.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')
