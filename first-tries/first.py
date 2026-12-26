#!/usr/bin/env python3
"""Do the first few tries of a brand-new quantum state follow the rules as well as the rest?

w/*.f32 holds, for each circuit and in archived order, w_i = 2^n p(bits on try i) - 1. Its average is the
fidelity F: how much of the quantum prediction survives the noise. If the rules only settle in after some repeats, the
early tries should average less than F. Each circuit gets weight F/s^2, which is the best weight for spotting that.

R(block) = the average match in that block over the average match in the rest of the run. One is the later reference. Uniform bits have expected score zero. The error bar comes from the spread of R over thousands of other blocks of the same length, later in the
same runs, so it is a descriptive spread, not a null distribution.
"""
import glob, json, math, re, sys
import numpy as np

SKIP = 1000                                                         # the first tries, kept out of every reference value
files = sorted(glob.glob('w/*.f32'))
sizes = sorted({int(re.search(r'n(\d+)_', f).group(1)) for f in files})
W = np.stack([np.fromfile(f, dtype=np.float32) for f in files])     # circuits by tries
C, M = W.shape
rest = W[:, SKIP:]
F, s2 = rest.mean(1, dtype=np.float64), rest.var(1, dtype=np.float64)
wt = F/s2
norm = (F*wt).sum()
r = (wt[:, None]*W).sum(0)/norm                                     # R for each single try number, all circuits together
theory = 1/math.sqrt((F*F/s2).sum())
print(f'{C} circuits, {sizes[0]} to {sizes[-1]} qubits, {M:,} tries each. Fidelity {F.max():.2f} down to {F.min():.3f}. One try number: 1 ± {theory:.2f}')
out = {'circuits': C, 'qubits': sizes, 'tries': M, 'first': {}, 'bins': []}


def score(a, b):
    k = b-a
    x = r[a:b].mean()
    m = (M-SKIP)//k
    other = r[SKIP:SKIP+m*k].reshape(m, k).mean(1)
    sd = other.std() if m > 30 else theory/math.sqrt(k)
    lower = (other <= x).mean() if m > 30 else float('nan')
    return x, sd, lower, m


print('\nfirst k tries      R    ± (from later blocks)   later SD from 1   later SD from 0   later blocks that came out lower')
for k in (1, 2, 3, 5, 10, 20, 30, 50, 100, 300, 1000):
    x, sd, lower, m = score(0, k)
    out['first'][k] = [x, sd, lower]
    print(f'{k:8d}      {x:6.3f}   {sd:.3f}   {(x-1)/sd:16.1f} {x/sd:14.1f}        {100*lower:5.1f}% of {m:,}')
print('\ntries                 R        ±')
e = [0, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 250000, M]
for a, b in zip(e, e[1:]):
    x, sd, _, _ = score(a, b)
    out['bins'].append([a+1, b, x, sd])
    print(f'{a+1:7,d} to {b:7,d}   {x:.3f}   {sd:.4f}')
json.dump(out, open('first.json', 'w'), indent=1)
