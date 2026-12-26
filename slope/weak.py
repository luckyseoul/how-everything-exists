"""Which settings survive once the weak force is in? See weak.md.

Runs the same solver as thermal.py over the top mass and the curvature coupling. Then it settles two histories completely: the distances,
the slope and the heating are repeated until the leftover radiation stops changing, with the oldest light's numbers free to move.
Run from the repository root: OPENBLAS_NUM_THREADS=1 python3 slope/weak.py. Writes weak.json. About 20 minutes on two cores.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import lattice
import slope
import sound
import thermal

HERE = lattice.HERE
BASE = thermal.row    # the background of the 171.3 GeV example in repeat.json
KEEP = ('xi', 'mt', 'n', 'L', 'seed', 'dt', 'end', 'channels', 'stop', 'energy', 'heat', 'gauge', 'peak_scale_GeV', 'gauss', 'energy_error')


def run(params):
    p = dict(dict(mt=171.3, end=2.1, threshold=4.), **params)
    r = thermal.test(**p)
    r = dict(r, **p)
    if 'heat' in r:
        r['leftover'] = slope.LEFTOVER*thermal.row['dark']/r['heat']
    return {k: float(r[k]) for k in (*KEEP, 'leftover') if k in r}


def use(row):
    lattice.OVERRIDE = thermal.row = row
    lattice.background.cache_clear()
    lattice.modes.cache_clear()


def settle(job):
    """Repeat distances, slope and heating until the leftover radiation stops changing."""
    xi, extra, heat = job
    saved = next(r for r in map(json.loads, (HERE.parent/'fits/results.jsonl').read_text().splitlines())
                 if (r['sn'], r['model']) == ('Union3', 'fading curved'))
    dark, track = 7.65, []
    for _ in range(8):
        late = sound.refit('Union3', saved, [extra])[0]['free']
        row = slope.solve(late['slope'], late['Omega_k'], late['h'], late['wbc'], heat, dark)
        use(row)
        field = run(dict(xi=xi, end=2.8))
        if 'heat' not in field:
            return dict(fit=late, run=row, field=field, track=track)
        change = max(abs(field['heat']/heat-1), abs(field['leftover']/extra-1))
        track.append(dict(extra=extra, heat=heat, new_heat=field['heat'], leftover=field['leftover'], change=change))
        print(xi, track[-1], flush=True)
        if change < .005:
            repeats = [run(dict(xi=xi, seed=s)) for s in (11, 1083)]
            return dict(fit=late, run=row, field=field, track=track, repeats=repeats)
        heat, extra, dark = field['heat'], field['leftover'], row['dark']
    raise ArithmeticError('did not settle')


def fixed(params):
    if thermal.row is not BASE:
        use(BASE)
    return run(params)


TOPS, COUPLINGS = (171., 171.1, 171.2, 171.25, 171.3, 171.35, 171.4), (3., 3.5, 4., 4.5, 5.)


def main():
    small = dict(n=32, L=64/3)
    grid = [dict(small, xi=xi, mt=mt) for mt in TOPS for xi in COUPLINGS]
    both = (4., 4.5)
    big = [dict(xi=xi, seed=s) for xi in both for s in (73, 11, 19, 1083, 181, 301, 1598)]
    big += [dict(xi=xi, channels=9.) for xi in both]+[dict(xi=xi, dt=.01) for xi in both]
    big += [dict(xi=xi, n=64) for xi in both]+[dict(xi=xi, mt=171.4) for xi in (3., 3.5)]
    big += [dict(xi=5., seed=s) for s in (73, 11, 19)]
    out = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        first = pool.map(settle, [(4.5, .074, 294.), (4., .179, 122.)])
        out['grid'] = list(pool.map(fixed, grid))
        out['checks'] = list(pool.map(fixed, big))
        out['settled'] = dict(zip(('4.5', '4.0'), first))
    worst = [r for r in out['grid']+out['checks'] if r['gauss'] > 1e-9 or ('stop' not in r and r['energy_error'] > .003)]
    if worst:
        raise ArithmeticError(f'energy or charge not conserved in {worst}')
    (HERE/'weak.json').write_text(json.dumps(out, indent=1, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
