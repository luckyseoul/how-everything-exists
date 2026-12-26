"""Let collisions start after x=3.4 on the same live grid with a matched control."""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import live_current as live
from live_current import HERE,lattice
import thermal


def solve(opts,correction=None):
    thermal.use_history(4.5)
    t0=lattice.background()[2](3.4)
    rec={}

    def hook(src):
        src=live.hook(src)
        if correction is not None:
            src=correction(src,t0)
        # Keep logging the gas susceptibility. Stop resizing the current
        # when requested, so the external work of that prescription vanishes.
        if opts['fixed']:
            if src.count('resize_current(vol,ga,')!=2:
                raise ArithmeticError('Unexpected response hooks')
            # The first resize precedes the integer-time record. The other
            # follows it and must already be off on the last saved step.
            src=src.replace('resize_current(vol,ga,response*sqrt(d[7]))',
                            f'if(t*dt<={t0:.17g}) resize_current(vol,ga,response*sqrt(d[7]))')
            src=src.replace('resize_current(vol,ga,response*sqrt(.5*g*g*h))',
                            f'if((t+1)*dt<={t0:.17g}) resize_current(vol,ga,response*sqrt(.5*g*g*h))')
        return src.replace('nu=partners*projected',f'nu=(t*dt>{t0:.17g}?partners:0.)*projected')

    row=live.run(n=16,partners=opts['partners'],cut=opts.get('cut',4.),end=4.5,
                 transform=hook,capture=rec)
    if correction is not None:
        row['gross']=rec['record'][:,3].sum()
        row['pair_work']=rec['record'][:,5].sum()
        row['pair_balance']=max(rec['record'][:,6])
    x=lattice.background()[3](np.arange(len(rec['log']))*rec['dt'])
    log,top=rec['log'],rec['top']
    raw=log[:,[0,1,2,6,7,9]].sum(axis=1)+top[:,0]+top[:,8]
    E=raw-raw[-1]+row['total']
    for a in row['series']:
        i=round(a['eta']/rec['dt'])
        a.update(work=top[i,9],susceptibility=top[i,7],total=E[i],light=log[i,9],top=top[i,0])
        if abs(x[i]-a['x'])>1.e-9 or abs(a['collective']-top[i,8])>1.e-9:
            raise ArithmeticError('Misaligned data')
    first,last=row['series'][6],row['series'][-1]
    exchange=last['work']-first['work']
    net=first['collective']-last['collective']
    if opts['fixed'] and exchange!=0:
        raise ArithmeticError('Changing normalization')
    row.update(fixed=opts['fixed'],work=exchange,net=net,
               fraction_lost=net/first['collective'],refill=last['heat']-net-exchange,
               budget_change=last['total']-first['total']-exchange)
    return row


def main():
    cases=dict(held=dict(fixed=True,partners=0.),fixed=dict(fixed=True,partners=8.),
               tight=dict(fixed=True,partners=8.,cut=9.),dynamic=dict(fixed=False,partners=8.),
               free=dict(fixed=False,partners=0.))
    with ProcessPoolExecutor(max_workers=5) as pool:
        result=dict(zip(cases,pool.map(solve,cases.values())))
    if any(abs(a[k]-b[k])>1.e-9 for r in result.values()
           for a,b in zip(r['series'][:7],result['held']['series'][:7]) for k in a):
        raise ArithmeticError('Different starts')
    (HERE/'current_pair.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
