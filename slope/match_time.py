"""Exchange the starting times of the full and reduced boxes."""
import json
from concurrent.futures import ProcessPoolExecutor
from handoff_gas import capture, summarize, HERE, GRIDS


def run(n):
    end=3.4 if n==48 else 2.8
    data=capture(n,end)
    row=summarize(data)
    # Record the evolution of the current share in this same box.
    import lattice
    import numpy as np
    _,_,eta,inv=lattice.background()
    t=np.linspace(0,eta(end),len(data['log']))
    x=inv(t)
    a,b,c,_,_,_,e,h,_,u=data['log'].T
    top,collective=data['top'][:,0],data['top'][:,8]
    total=a+b+c+e+h-e[0]-data['vacuum']+u+top+collective
    j=np.unique(np.searchsorted(x,np.arange(2.6,end+.01,.05)).clip(max=len(x)-1))
    row['series']=[dict(x=x[i],total=total[i],collective=collective[i],fermions=top[i]+u[i]) for i in j]
    return row


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        for n,row in zip(GRIDS[::-1],pool.map(run,GRIDS[::-1])):
            (HERE/f'match_{n}.json').write_text(json.dumps(row,indent=1,allow_nan=False)+'\n')
            print(n,row['energy'],flush=True)
