"""Iterate a late distance fit, a bubble trajectory and a classical heating test.

A consistency diagnostic, not a constrained likelihood minimum. See sound.md.
"""
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import lattice
import open_modes
import radial
import slope
import sound

HERE = Path(__file__).resolve().parent


def diagnostic(job, mt=171.1, xi=8., record_stop=False):
    name, components, extra, heat = job
    saved = next(r for r in map(json.loads,(HERE.parent/'fits/results.jsonl').read_text().splitlines())
                 if (r['sn'],r['model']) == (name,'fading curved'))
    dark = 8.
    history = []
    for i in range(12):
        # The saved runs keep the oldest light's three numbers fixed. weak.py lets them move.
        late = sound.refit(name,saved,[extra],held=True)[0]['free']
        lam, ok = late['slope'], late['Omega_k']
        if ok <= 0:
            raise ArithmeticError('Unconstrained distance optimum outside open domain')
        row = slope.solve(lam,ok,late['h'],late['wbc'],heat,dark)
        lattice.OVERRIDE = row
        lattice.background.cache_clear()
        lattice.modes.cache_clear()
        field = lattice.simulate(xi=xi,mt=mt,mh=125.2,nc=components,seed=73)
        if field['stopped'] and record_stop:
            print(name,components,mt,xi,'stopped at',field['stop_at'],flush=True)
            return dict(history=history,fit=late,run=row,field=field)
        if field['stopped'] or field['heat']<=0:
            raise ArithmeticError('No finite positive heating')
        res = max(abs(field['heat']/heat-1), abs(field['delta_neff']/extra-1), abs(row['leftover']/extra-1))
        history.append(dict(extra=extra,heat=heat,output=field['delta_neff'],new_heat=field['heat'],
                            dark=row['dark'],slope=lam,curve=ok,error=res))
        print(name,components,history[-1],flush=True)
        if res < .001:
            modes = open_modes.evaluate(row,dict(lam=lam,curve=ok,h=late['h']),late['wbc'])
            return dict(history=history,fit=late,run=row,field=field,radial=radial.check(row),modes=modes)
        heat, extra, dark = field['heat'], field['delta_neff'], row['dark']
    raise ArithmeticError('Feedback failed to converge')


if __name__ == '__main__':
    jobs = [('Union3',1,.1,220.),('none',1,.1,220.),('Union3',4,.04,640.)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        output = dict(zip([name+' '+str(nc) for name,nc,_,_ in jobs],pool.map(diagnostic,jobs)))
    dest = HERE/'feedback.json'
    dest.with_suffix('.tmp').write_text(json.dumps(output,indent=1,allow_nan=False)+'\n')
    dest.with_suffix('.tmp').replace(dest)
