#!/usr/bin/env python3
"""Check the calculated claims and the saved numerical runs cited by framework.md.

A line fails if the recomputed value is off, or if the words in quotes are no longer in framework.md. A few numbers in gaps.md
are checked the same way.
Exits 1 on any failure. Needs numpy and scipy. Run the programs in fits/ and slope/ separately to regenerate their saved results.
"""
import csv
import datetime
import json
import math
import os
import re
import sys

from scipy import integrate, stats
from scipy.special import zeta

HERE = os.path.dirname(os.path.abspath(__file__))
FRAME, GAPS = 'framework.md', 'gaps.md'
TEXT = {}
for page in (FRAME, GAPS):
    TEXT[page] = re.sub(r'\]\(https?://[^)\s]+\)', ']', open(os.path.join(HERE, page), encoding='utf8').read())
    TEXT[page] = re.sub(r'[\[\]*]', '', TEXT[page])
bad = 0


def head(t):
    print('\n'+t)


def check(name, value, ok, *said, page=FRAME):
    """name: what it is. value: what came out. ok: is it what the text claims. said: the words that must be in the text."""
    global bad
    missing = [s for s in said if s not in TEXT[page]]
    good = bool(ok) and not missing
    bad += not good
    print(f"  {'ok  ' if good else 'FAIL'} {name}: {value}" + (f"   not in {page}: {missing}" if missing else ''))


def near(x, y, tol):
    return abs(x/y-1) <= tol


# ---------------------------------------------------------------- constants (SI unless noted) and the standard universe
c, G, hbar, kB = 299792458.0, 6.6743e-11, 1.054571817e-34, 1.380649e-23
Msun, yr, Mpc, Gly = 1.98892e30, 3.15576e7, 3.0856775815e22, 9.4607304725808e24
MP = 2.435e18                                         # reduced Planck mass, GeV
H0, Om, Or = 67.36e3/Mpc, 0.3153, 9.2e-5              # Planck 2018
OL = 1-Om-Or
As = 2.1e-9                                           # strength of the ripples


def E(z):
    return math.sqrt(Om*(1+z)**3+Or*(1+z)**4+OL)


def age(z):                                           # years since the start
    return integrate.quad(lambda x: 1/E(math.exp(x)-1), math.log(1+z), 60, limit=500)[0]/H0/yr


def path(a, b):                                       # light's path between two redshifts, in units of c/H0
    return integrate.quad(lambda u: math.exp(u)/E(math.exp(u)-1), math.log(1+a), math.log(1+b), limit=800)[0]


now = age(0)
head('The clock')
check('age of the universe', f'{now/1e9:.2f} billion years', near(now, 13.8e9, .005), '13.8 billion years')
check('Sun and Earth form', f'{now/1e9-4.567:.1f} billion years in', near(now-4.567e9, 9.2e9, .01), '9.2 billion years in', '4.6 billion years ago')
check('light is set free', f'{age(1090):,.0f} years', 3.6e5 < age(1090) < 3.8e5, 'By 380,000 years')
check('its temperature then', f'{2.7255*1091:.0f} K', near(2.7255*1091, 3000, .02), 'About 3,000 kelvin')
check('helium catches its electrons, z = 2000', f'{age(2000):,.0f} years', near(age(2000), 1.3e5, .03), 'at about 130,000 years')
check('share of history before that light', f'{100*age(1090)/now:.4f}%', f'{100*age(1090)/now:.4f}' == '0.0027', '0.0027% of history')
check('stretch since then', '1,091 times; 1 second becomes %.0f minutes' % (1091/60), round(1091/60) == 18, '1,091 times shorter', 'stretched to 18 minutes')
check('first stars, z = 30 to 20', f'{age(30)/1e6:.0f} to {age(20)/1e6:.0f} million years', 9e7 < age(30) < 1.1e8 and 1.6e8 < age(20) < 2.1e8, '100 to 200 million years')
check('oxygen galaxy, z = 14.18', f'{age(14.18)/1e6:.0f} million years', age(14.18) < 3e8, 'from before 300 million years')
check('oldest fossils, 3.5 billion years ago', f'{now/1e9-3.5:.1f} billion years in', near(now-3.5e9, 10.3e9, .01), 'within about ten billion years')
zeq = Om/Or-1
check('dark matter starts clumping', f'{age(zeq):,.0f} years', near(age(zeq), 5.1e4, .03), 'about 51,000 years')
T = 156e6/8.617333e-5
t = 2.42/math.sqrt(30)/0.156**2*1e-6
check('quarks lock up at 156 MeV', f'{T:.1e} K after {t:.0e} s', near(T, 2e12, .12) and near(t, 2e-5, .15), 'About 2 trillion kelvin', 'About 20 millionths of a second')

head('The burst')
th = path(1090, 1e12)/path(0, 1090)
n = 2/(1-math.cos(th))
check('patches that never touched', f'{n:,.0f}', 9000 < n < 10000, 'nearly 10,000 patches')
V4 = (1.5*math.pi**2*As*0.033)**0.25*MP
check('most energy the burst can have had, waves below 0.033', f'{V4:.1e} GeV', f'{V4:.1e}' == '1.4e+16', '1.4 × 10¹⁶ GeV')
check('compared with a 13.6 TeV collision', f'{V4/13600:.1e} times', near(V4/13600, 1e12, .1), 'roughly a trillion times a collision at the Large Hadron Collider')
rho_now = 3*(1.4377e-42)**2*MP**2*OL                  # GeV^4; H0 = 1.4377e-42 GeV
drop = math.log10(V4**4/rho_now)
check('how far the push has weakened', f'10^{drop:.1f}', round(drop) == 111, 'up to 10¹¹¹ times weaker')
check('pull of light and push of dark energy that sits still, same energy (rho + 3p)', f'{1+3/3:+.0f} and {1-3:+.0f}', 1+3/3 == -(1-3), 'dark energy that sits perfectly still pushes exactly as hard as light pulls')
z = (2*OL/Om)**(1/3)-1
back = integrate.quad(lambda x: 1/((1+x)*E(x)), 0, z)[0]/H0/yr/1e9
check('the push takes the lead again', f'{back:.1f} billion years ago', near(back, 6, .05), 'took the lead again about 6 billion years ago')
H = V4**2/math.sqrt(3)/MP
S0 = 8*math.pi**2*(MP/H)**2
check('room for disorder at the start', f'{S0:.0e}', 10.9 < math.log10(S0) < 11.5, 'about 10¹¹ units of disorder')
hor = integrate.quad(lambda x: 1/E(x), -1, 0)[0]*c/H0
S1 = math.pi*hor**2/(hbar*G/c**3)
check('room for disorder now', f'{S1:.0e}', 122 <= math.log10(S1) < 122.5, 'room for about 10¹²²')
N = 4+48-4*12                                         # ordinary scalars, matter fields with neutrino partners, force fields
cut = MP*math.sqrt(96*math.pi**2/N)                   # cutoff at which field jitter alone gives gravity its strength
push = abs(4+2*12-2*48)*cut**4/(64*math.pi**2)
low, high = math.log10(MP**4/rho_now), math.log10(push/rho_now)      # low end: stop at the reduced Planck mass
check('field jitter over the push we see', f'10^{low:.1f} to 10^{high:.1f}', (round(low), round(high)) == (120, 124), '10¹²⁰ to 10¹²⁴ times harder')
check('field jitter, the same in the list of gaps', f'10^{low:.1f} to 10^{high:.1f}', True, '10¹²⁰ to 10¹²⁴', page=GAPS)
fell = 125.2**2*246.22**2/8                           # Higgs mass and resting value in GeV: how far the floor fell when it settled
check('the drop when the Higgs field settled, over the push we see', f'10^{math.log10(fell/rho_now):.1f}', round(math.log10(fell/rho_now)) == 55, 'about 10⁵⁵ times today’s push')
life = []
for tensor in (.003, .009):                           # a stuck sky with the burst's energy, for the weakest and strongest waves we expect
    Hs = (1.5*math.pi**2*As*tensor)**.5*MP/math.sqrt(3)
    life += [math.log(MP/Hs)/Hs*6.582e-25, 8*math.pi**2*(MP/Hs)**2/Hs*6.582e-25]      # 1909.11063 and 1810.11002, in seconds
check('a stuck sky under the two proposed rules', f'{min(life):.0e} to {max(life):.0e} s', max(life) < 1e-24, 'less than a trillionth of a trillionth of a second')
check('the same in the list of gaps', f'{max(life):.0e} s at most', max(life) < 1e-24, 'under 10⁻²⁴ seconds', page=GAPS)
steady = c**5/(hbar*G**2)*(math.sqrt(hbar*G/c**5)/(now*yr))**2/(3*H0**2/(8*math.pi*G)*OL)
check('a push falling as 1/time² from the Planck density, over the push we see', f'{steady:.1f}', 10 < steady < 15, 'a little over ten times what we see', page=GAPS)

head('The books')
V = 4/3*math.pi*(path(0, 1e12)*c/H0)**3
U = 3*H0**2/(8*math.pi*G)*c**2*V
check('everything in the part we can see', f'{U:.2e} J', near(U, 2.7e71, .03), '2.7 × 10⁷¹ joules')
ng = 2*zeta(3)/math.pi**2*(kB*2.7255/(hbar*c))**3
nb = 0.02237*3*(1e5/Mpc)**2/(8*math.pi*G)/1.6735e-27
check('photons per proton or neutron', f'{ng/nb/1e9:.2f} billion', near(ng/nb, 1.6e9, .04), 'about 1.6 billion photons', 'About one particle in a billion')

head('Light')
for name, M, R, say, tol in (("Earth's surface", 5.972e24, 6.371e6, 1.4e-9, .02), ("the Sun's surface", Msun, 6.957e8, 4.2e-6, .02), ('a neutron star, 1.4 Suns, 12 km', 1.4*Msun, 1.2e4, 1/3, .05)):
    f = 2*G*M/(R*c*c)
    check('light falls short at '+name, f'{f:.2g}', near(f, say, tol), '1.4 parts in a billion', '4 parts in a million', 'About a third')
gas = integrate.quad(lambda x: 1/((1+x)*E(x)), 0, 1.15)[0]/H0/yr/1e9
check('when light crossed a gas cloud at redshift 1.15', f'{gas:.1f} billion years ago', 8 < gas < 9, 'over 8 billion years ago', page=GAPS)
alpha = 7.2973525693e-3


def slowed(b):                                        # light crossing a magnetic field at a right angle, one-loop QED, in its slower polarization
    def f(x):                                         # b: field over 4.414e13 gauss. For a weak field this gives 7 alpha b^2/(90 pi)
        return math.exp(-x/b)*(7*x/45 if x < 1e-3 else 1/math.tanh(x)/3-(1/math.tanh(x)-x/math.sinh(x)**2)/(2*x*x))
    return alpha/(2*math.pi)*(integrate.quad(f, 0, 30, limit=400)[0]+integrate.quad(lambda x: math.exp(-x/b)*(1/3-1/(2*x*x)), 30, math.inf)[0])


waist, pole = slowed(2.2e14/4.414e13), slowed(4.4e14/4.414e13)      # 1E 1547.0-5408, arXiv:2509.19446
check("a magnetar's field, at its waist and its poles", f'{waist:.1e} and {pole:.1e}', near(slowed(.01), 7*alpha*1e-4/(90*math.pi), .01) and 1e-3 < waist < pole < 4e-3, 'up to a few parts in a thousand')
gain = 11*math.pi**2/8100*alpha**2*(hbar/(9.1093837e-31*c)/1e-6)**4
check('gain between mirrors a micrometer apart', f'{gain:.1e}', round(math.log10(gain)) == -32, 'about one part in 10³²', 'a thousandth of a millimeter apart')


def klein(x):                                         # how much weaker a hit is at high energy
    if x < 1e-3:
        return 1-2*x+5.2*x*x
    ln = math.log(1+2*x)
    return .75*((1+x)/x**3*(2*x*(1+x)/(1+2*x)-ln)+ln/(2*x)-(1+3*x)/(1+2*x)**2)


T0 = 2.7255*8.617333262e-5                            # eV


def hits(z):                                          # per second, on one free electron
    T = T0*(1+z)
    k = 1.
    if T > 50:
        g = [integrate.quad(lambda y: y*y/math.expm1(y)*w(y), 1e-6, 40, limit=200)[0] for w in (lambda y: klein(y*T/510998.95), lambda y: 1)]
        k = g[0]/g[1]
    return 410.7*(1+z)**3*6.6524587e-25*2.99792458e10*k


z1 = .86e6/T0                                         # one second after the start
tot = [integrate.quad(lambda u: hits(math.exp(u)-1)/(H0*E(math.exp(u)-1)), math.log(1+a), math.log(1+b), limit=400)[0] for a, b in ((1090, z1), (0, 1090))]
check('strikes on an electron at one second', f'{hits(z1):.0e} a second', near(hits(z1), 1e17, .1), 'about 10¹⁷ times a second')
check('share of strikes before atoms', f'{100*tot[0]/sum(tot):.5f}%', f'{100*tot[0]/sum(tot):.5f}' == '99.99997', '99.99997% of all the strikes')

head('Pieces: quarks and electrons')
el = {'H': (1, 1), 'He': (2, 4), 'C': (6, 12), 'N': (7, 14), 'O': (8, 16), 'P': (15, 31), 'U': (92, 238)}


def pieces(f):
    return sum(n*(3*el[e][1]+el[e][0]) for e, n in f.items())


got = [pieces(f) for f in ({'He': 1}, {'C': 1}, {'U': 1}, {'C': 10, 'H': 14, 'N': 5, 'O': 7, 'P': 1})]
check('helium, carbon, uranium, one letter of RNA', got, got == [14, 42, 806, 1221])
letters = ({'C': 10, 'H': 12, 'N': 5, 'O': 6, 'P': 1}, {'C': 9, 'H': 11, 'N': 2, 'O': 8, 'P': 1}, {'C': 10, 'H': 12, 'N': 5, 'O': 7, 'P': 1}, {'C': 9, 'H': 12, 'N': 3, 'O': 7, 'P': 1})
chain = sum(pieces(f) for f in letters)/4*45
check('a 45-letter chain', f'{chain:,.0f}', near(chain, 51000, .01), 'about 51,000 quarks and electrons')
cell = 4/3*math.pi*(200e-7)**3*1.1*6.022e23*3.55
check('the simplest lab-grown cell', f'{cell:.1e}', near(cell, 8e10, .03), 'about 80 billion', 'roughly 80 billion')

head('Neutrinos')
d21, d31 = 7.388e-5, 2.509e-3                         # JUNO, arXiv:2609.37895
total = math.sqrt(d21)+math.sqrt(d31)
check('all three, if the lightest weighs nothing', f'{total:.4f} eV', f'{total:.3f}' == '0.059', '0.059 electronvolts')
seesaw = [y*y*246.22**2/2/(math.sqrt(d31)*1e-9) for y in (.04, 1)]
check('partner weight from the 0.05 eV neutrino, coupling 0.04 to 1', f'{seesaw[0]:.0e} to {seesaw[1]:.0e} GeV', seesaw[0] < 1.2e14 < seesaw[1], 'points to an overlapping range')

head('The fits (fits/results.jsonl, fits/profiles.json, fits/curves.csv)')
fits = {(r['sn'], r['model']): r for r in map(json.loads, open(os.path.join(HERE, 'fits', 'results.jsonl')))}


def sigma(d):                                         # two extra dials
    return stats.norm.isf(stats.chi2.sf(d, 2)/2)


ahead = 0
for sn, row in (('Pantheon+', 'Pantheon+'), ('Union3', 'Union3'), ('DES-Dovekie', 'Dark Energy Survey, recalibrated'), ('DESY5', 'Dark Energy Survey, original'), ('none', 'None')):
    base = fits[sn, 'constant flat']['chi2']
    a, b = (base-fits[sn, m]['chi2'] for m in ('fading curved', 'w0wa flat'))
    ahead += b > a
    s = f'{sigma(a):.1f} sigma | {sigma(b):.1f} sigma'
    check(row, f'{s}   (chi2 better by {a:.2f} and {b:.2f})', fits[sn, 'fading curved']['x'][3] > 0, f'| {row} | {s} |')
check('sets where the usual formula is ahead', ahead, ahead == 4, 'four of the five fits')
d = fits['none', 'constant flat']['chi2']-fits['none', 'w0wa flat']['chi2']
check("same as the DESI paper's own result without supernovae, 8.0", f'{d:.1f}', abs(d-8.0) < .2, 'They match the survey’s own published result')
check('supernovae in the recalibrated set', fits['DES-Dovekie', 'fading curved']['N'], fits['DES-Dovekie', 'fading curved']['N'] == 1820, '1,820 recalibrated Dark Energy Survey supernovae')
prof = json.load(open(os.path.join(HERE, 'fits', 'profiles.json')))
miss = 100*prof['Omega_k']['best']
check('how far expansion and contents miss each other once space curves', f'{miss:.2f}%', round(miss, 1) == .3, 'about 0.3% in our fit')
nu = json.load(open(os.path.join(HERE, 'fits', 'neutrinos.json')))['DES-Dovekie']
gap = {k: nu[k]['sigma_below_lab'] for k in nu}
flat, bent = gap['push that only fades, flat'], gap['push that only fades, may curve']
check('neutrinos at 0.059 if the push only fades', f'{flat:.2f} sigma off in flat space, {bent:.2f} with the curve', (f'{flat:.1f}', f'{bent:.1f}') == ('2.7', '1.6'), '2.7 sigma without the curve and 1.6 with it')
check('the same in the list of gaps', f'{flat:.2f} and {bent:.2f}', True, '2.7 sigma off in flat space and 1.6 with the curve', page=GAPS)
flat, bent = gap['constant push, flat'], gap['constant push, may curve']
check('and if the push is constant', f'{flat:.2f} and {bent:.2f}', f'{flat:.1f}' == '1.9' and bent <= 0, 'they give 1.9 and nothing', page=GAPS)
k = prof['Omega_k']
check('curve of space', f"{k['best']:.4f} +{k['plus']:.4f} -{k['minus']:.4f}", round(k['best'], 4) == .0028 and round(k['plus'], 4) == round(k['minus'], 4) == .0012, '0.0028 ± 0.0012', 'Our fit gives 0.0028')
curve = [tuple(map(float, r)) for r in list(csv.reader(open(os.path.join(HERE, 'fits', 'curves.csv'))))[1:]]
fall = 1-1/curve[-1][1]
check('the push is down over 12 billion years', f'{100*fall:.1f}%', curve[-1][0] == 12 and round(100*fall) == 9, 'down about 9% over the last 12 billion years')
check('it only ever falls', all(a[1] <= b[1] for a, b in zip(curve, curve[1:])), all(a[1] <= b[1] for a, b in zip(curve, curve[1:])), 'a leftover can only run down')
top = max(curve, key=lambda r: r[2])[0]
w = fits['DES-Dovekie', 'fading curved']['w0']                       # pressure over energy today. -1 would be sitting still
check('push of our dark energy today, over the pull of light', f'{-(1+3*w)/2:.3f}, with {100*(1+w)/2:.1f}% of it moving', round(-(1+3*w)/2, 1) == .9 and round(100*(1+w)/2) == 3, 'about 3% of it is moving', 'today it pushes about 90% as hard')
floor = {}
for q in json.load(open(os.path.join(HERE, 'fits', 'floor.json')))['points']:
    floor.setdefault(q['share'], {})[q['set']] = q['worse_by']
upto = {s: max(v.values()) for s, v in floor.items() if s <= .75}
check('how much worse a floor from far below zero to 75% can fit, any set', f'{max(upto.values()):.2f} in chi2', max(upto.values()) < 1 and len(floor[.75]) == 5, 'Anything from far below zero to 75% of today’s push fits about as well, whichever supernovae go in')
check('the same in the list of gaps', f'{max(upto.values()):.2f}', True, 'anywhere from far below zero to 75% of today', page=GAPS)
allf = {n: math.sqrt(v) for n, v in floor[1].items()}
check('a push that is all floor, sigma', ', '.join(f'{n} {v:.1f}' for n, v in allf.items()), round(allf['DES-Dovekie']) == 2 and round(min(allf.values()), 1) == .3 and round(max(allf.values())) == 3, 'by about 2 sigma with our main set and by 0.3 to 3 with the others', page=GAPS)
fut = json.load(open(os.path.join(HERE, 'fits', 'future.json')))
ours, every = fut['DES-Dovekie']['fades'], [fut[k]['fades'] for k in fut if k not in ('floors', 'soonest')]
span = lambda f: (min(map(f, every)), max(map(f, every)))
check('push at half strength', f"{ours['push_halves']:.1f} billion years", round(ours['push_halves']) == 37, 'about 37 billion years to drop to half')
check('time between hits on a stray electron now', f"{ours['years_between_hits_now']:.0f} years", round(ours['years_between_hits_now'], -3) == 4000, 'about once every 4,000 years')
check('hits left on it, and when one is expected', f"{ours['hits_left']:.3g}, {ours['one_hit_left']:.0f} billion years", round(ours['hits_left']/1e6, 1) == 1.4 and round(ours['one_hit_left'], -1) == 160, 'about 1.4 million hits left', 'The last one should come in about 160 billion years')
check('nearest groups of galaxies out of reach', f"{ours['gone']['near']:.0f} billion years", round(ours['gone']['near'], -1) == 560, 'about 560 billion years')
a, b, d = span(lambda r: r['push_halves']), span(lambda r: r['one_hit_left']), span(lambda r: r['gone']['near'])
check('the same three with every set', [f'{x:.0f} to {y:.0f}' for x, y in (a, b, d)], (round(a[0]), round(a[1]), round(b[0], -1), round(b[1], -1), round(d[0], -2), round(d[1], -2)) == (26, 78, 100, 250, 200, 2900), 'from 26 to 78 billion years, 100 to 250 billion, and 200 billion to 2.9 trillion')
ends = [(q['crunch'], q['set'], q['share']) for q in fut['floors'] if 'crunch' in q]
edge = {k: v['2'] for k, v in fut['soonest'].items()}
check('falling back together, soonest best fit', f'{min(ends)[0]:.1f} billion years ({min(ends)[1]})', len(ends) == 30 and round(min(ends)[0]) == 37, 'the best fits have it in 37 billion years at the soonest')
check('deep floor, delta chi2 = 4', ', '.join(f'{k} {v:.0f}' for k, v in edge.items()), len(edge) == 5 and round(min(edge.values())) == 25, 'at 2 sigma the data allow it in about 25 billion')
check('both in the list of gaps', f'{min(ends)[0]:.1f} and {min(edge.values()):.1f}', True, 'earliest optimum in the scan gives 37 billion years', 'rise of 4 in χ² allows about 25 billion', page=GAPS)
check('and only then', 'every floor at or above zero grows forever', all(('crunch' in q) == (q['share'] < 0) for q in fut['floors']), 'so no crunch')
check('age of the universe in our own fit', f"{ours['age']:.2f} billion years", round(ours['age'], 1) == 13.7, 'Our own fit makes it 13.7')
check('the usual formula peaks', f'{top:.1f} billion years ago', 4 <= top <= 4.5, 'growing until about 4 billion years ago')

head('One slope, from the bubble to today (slope/slope.json)')
sl = json.load(open(os.path.join(HERE, 'slope', 'slope.json')))
one, jolt, runs = sl['runs']['just enough heating'], sl['jolt'], sl['runs']
check('curve, expansion and fade today match the fits', f"{one['curve']:.4f}, {one['h']:.4f}, w = {one['w']:.4f}", near(one['curve'], sl['fit']['curve'], .001) and near(one['h'], sl['fit']['h'], .001) and abs(one['w']-sl['fit']['w']) < 1e-4, 'One slope runs the whole way, from the bubble to today')

def saved_field(name):
    with open(os.path.join(HERE, 'slope', name+'.json')) as file:
        return json.load(file)


def bubble_ok(row):
    b = row['bubble']
    return (b['out'] < b['top'] < b['far'] < b['sky'] and b['crossings'] == 1
            and b['join_error'] < 1e-8 and b['constraint_error'] < 1e-8 and b['action_error'] < 1e-7
            and near(row['leak'], b['rarity']/row['M2'], 1e-9) and 0 < b['rarity'] < b['hawking_moss'])


def radial_ok(r):
    return (r['nodes'] == 1 and r['lowest'][0] < 0 < r['lowest'][1] and
            r['min_Q'] > 0 and r['max_change'] < 1e-4)


def modes_ok(data, row):
    inputs = dict(data['input'])
    return (inputs.pop('out') == row['bubble']['out'] and all(row[k] == v for k, v in inputs.items())
            and max(data['checks'].values()) < 1e-5 and max(map(abs, data['residuals'].values())) < 3e-4
            and len(data['scalar_over_power_law']) == 6)


def matched_ok(row):
    return (max(map(abs, row['log_residuals'])) < 1e-4 and bubble_ok(row)
            and near(sum(row['radiation'].values()), row['dark'], 5e-6)
            and near(row['leftover'], factor*row['dark']/row['heat'], 1e-9))


factor = 4/7*(11/4)**(4/3)*3.909**(4/3)*106.75**(-1/3)
baseline = fits['DES-Dovekie', 'fading curved']
check('baseline parameters from the saved distance fit', 'DES-Dovekie, standard radiation',
      all(near(sl['fit'][k],v,1e-8) for k,v in zip(('h','curve','lam','w'),
          (baseline['x'][0],baseline['x'][3],baseline['x'][4],baseline['w0']))))
radial = saved_field('radial')
check('regular single crossing and fitted backgrounds', f"{len(runs)} cases, B = {one['leak']:.4g} at the reference",
      len(runs) == 9 and all(map(matched_ok, runs.values())) and one['bump']['height'] == .01, 'A bump 1% high')
check('one negative radial mode under the chosen reduction', f"minimum Q = {min(r['min_Q'] for r in radial.values()):.4f}",
      radial.keys() == runs.keys() and all(radial_ok(radial[k]) and
      radial[k]['inputs'] == [r[t] for t in ('alpha','g','M2','bump')]+[r['bubble']['out']] for k,r in runs.items()))
check('tilt of the ripples', f"{one['tilt']:.4f}", round(one['tilt'], 3) == .967 and abs(one['tilt']-.969) < .004, 'Our slope, further down, gives 0.967', 'The tilt is 0.967')
check('waves from the burst', f"{one['waves']:.4f}", round(one['waves'], 4) == .0046, 'waves near 0.0046 of the ripples’ power')
kind = jolt['push']/(jolt['gravitational_waves']/2)
check("the push's own ripples over each kind of gravitational wave", f'{kind:.1f} times', round(kind) == 53, 'about 53 times the energy of each kind of gravitational wave')
conv = jolt['convergence']
check('finite band and extended band', f"{conv[-2]['dark']:.6f} vs {conv[-1]['dark']:.6f}",
      len(conv) == 6 and conv[-1]['kmin'] < conv[-2]['kmin'] and near(conv[-2]['dark'],one['dark'],5e-6)
      and all(near(conv[-1][k],conv[-2][k],2e-4) for k in ('waves','push')))
check('heat needed at the chosen radiation boundary', f"{jolt['need']:.3f}",
      near(factor,jolt['conversion'],1e-12) and near(factor*one['dark']/.3, jolt['need'],1e-8)
      and near(one['leftover'],.3,1e-8) and round(jolt['need'],2) == 77.23)
heat = sl['heating']
xi = [q['enough'] for q in heat]
over = [q['leftover'][0] for q in heat]
check('estimated Hartree thresholds', ', '.join(f'{x:.1f}' for x in xi),
      (round(xi[0],1), round(min(xi),1), round(max(xi),1)) == (5.8,4.8,7.8) and
      all(q['xi'][0] == 2 and q['leftover'][-1] < .3 < q['leftover'][0] for q in heat),
      'the least ξ between 4.8 and 7.8', page=GAPS)
check('extra radiation at ξ = 2 on this background', f'{min(over):.0f} to {max(over):.0f}',
      (round(min(over)),round(max(over))) == (10,48))
check('visible radiation equals kinetic energy', f"{one['heat_GeV']:.2e} GeV", round(one['heat_GeV']/1e7,2) == 2.35)
modes = saved_field('open_modes')
check('open-space evolution and de Sitter test', f"{len(modes['runs'])} bumps",
      modes['fit'] == sl['fit'] and modes['tensor_test'] < 1e-6 and len(modes['runs']) == 4 and
      all(modes_ok(v,runs[k]) for k,v in modes['runs'].items()))
narrow, wide = [modes['runs'][name]['scalar_over_power_law'][0] for name in ('just enough heating','a bump ten times taller and five times wider')]
check('longest sampled primordial mode relative to power law', f'{narrow:.5f} and {wide:.5f}',
      one['largest']['2'] > 1 and round(100*(1-narrow),1) == 1.6 and round(100*(1-wide)) == 47,
      '1.6% below','47% below', page=GAPS)

head('Classical heating and distance sensitivity')
grid = saved_field('lattice')
cases, tie = grid['cases'], grid['matched']
ref = cases['reference']
check('classical grid, finite heat proxy', f"{ref['heat']:.3f}, equivalent ΔN_eff = {ref['delta_neff']:.5f}",
      all(one[k] == v for k,v in grid['background'].items()) and ref['params']['mt'] == 171.1 and
      ref['params']['mh'] == 125.2 and ref['params']['xi'] == 8 and round(ref['delta_neff'],3) == .105
      and near(factor*one['dark']/ref['heat'], ref['delta_neff'],1e-10))
check('time, mesh, volume, seed and free-field controls', f"{len(cases)} cases",
      len(cases) == 25 and abs(cases['free conformal']['heat']) < 1e-4 and
      all(near(cases[k]['heat'],ref['heat'],.01) for k in ('finer','finest','half step','later')) and
      all(near(cases[k]['heat'],ref['heat'],.08) for k in ('second seed','third seed','fourth seed','fifth seed','larger box','lower cutoff','higher cutoff'))
      and near(cases['four fields finer']['heat'],cases['four fields']['heat'],.01)
      and all(r['wronskian'] < 1e-5 and (r['stopped'] or r['balance_error'] < .005) for r in cases.values())
      and abs(ref['nonminimal_late']/ref['heat']) < .005)
check('dependence on mass inputs', 'stop at 172.5 and 171.3 GeV, outcome changes at higher Higgs mass',
      all(cases[k]['stopped'] for k in ('mt 172.5','mt 171.3','mt 171.3 finer')) and
      not cases['mt 171.3 higher Higgs']['stopped'] and not ref['stopped'])
check('heat remeasured after matching the background', f"{tie['mismatch']:.3g} relative change",
      matched_ok(tie['run']) and tie['lattice']['params'] == ref['params'] and
      near(tie['lattice']['heat'],tie['run']['heat'],.001) and tie['mismatch'] < .001)
sound = saved_field('sound')
moved, held = [[r['free']['Omega_k'] for r in sound['Union3'+k]] for k in ('', ' held')]
check('the curve as radiation goes from 0 to 0.30, Union3', f"{moved[0]:+.5f} to {moved[-1]:+.5f}, and {held[-1]:+.5f} if the sky's numbers are held",
      min(r['free']['Omega_k'] for k in ('none', 'Union3', 'DES-Dovekie') for r in sound[k]) > .0015 and moved[0] == held[0] > 0 > held[-1]
      and all(abs(sound[k][0]['free']['chi2']-fits[k, 'fading curved']['chi2']) < .0005 for k in ('none', 'Union3', 'DES-Dovekie')))
shift = saved_field('sky_shift')['planck_like']
check("how far the sky's matter moves at 0.30, in its own error bars", f"{.3*shift['move'][2]/.00122:.1f}, and the forecast's error on neutrino kinds is {shift['error_on_kinds']:.2f}",
      round(.3*shift['move'][2]/.00122, 1) == 3.6 and .16 < shift['error_on_kinds'] < .20)

window = saved_field('window')
scan = window['cases']
def range_at(mt):
    return [x['params']['xi'] for x in scan if x['params']['mt']==mt and not x['stopped'] and x['delta_neff'] < .3]


check('four-component grid at 125.2 GeV', f"ξ passing energy target at top input 171.3 GeV {range_at(171.3)}",
      window['background'] == grid['background'] and len(scan) == 27 and len(window['repeat']) == 11 and
      range_at(171.2) == [5.,5.5,6.,6.5,8.] and range_at(171.3) == [5.,5.5,6.] and
      sum(r['stopped'] and r['params']['mt']==172.5 for r in scan) == 9 and
      all(r['params']['nc']==4 and r['params']['mh']==125.2 and
          (r['stopped'] or near(factor*one['dark']/r['heat'],r['delta_neff'],1e-9)) for r in scan))
variation = [r for r in scan+window['repeat'] if r['params']['mt']==171.3 and r['params']['n']==48 and r['params']['end']==2.8]
failures = [sum(r['stopped'] for r in variation if r['params']['xi']==x) for x in (5.,5.5,6.,6.5)]
check('stops among three seeds at ξ = 5, 5.5, 6, 6.5', failures, failures == [0,0,1,3])


def consistent(data):
    row, field, fit = data['run'], data['field'], data['fit']
    return (matched_ok(row) and not field['stopped'] and data['history'][-1]['error'] < .001
            and near(row['leftover'],fit['extra'],.001) and near(field['delta_neff'],fit['extra'],.001)
            and near(row['heat'],field['heat'],.001) and near(row['h'],fit['h'],.0003)
            and near(row['curve'],fit['Omega_k'],.0003) and near(row['lam'],fit['slope'],.0003)
            and modes_ok(data['modes'],row) and radial_ok(data['radial']))


coupled = saved_field('feedback')
check('feedback on the late fits, extra radiation', {k:round(d['run']['leftover'],4) for k,d in coupled.items()},
      set(coupled) == {'Union3 1','Union3 4','none 1'} and all(map(consistent,coupled.values()))
      and all(v['run']['curve'] > 0 for v in coupled.values()))
full = coupled['Union3 4']['run']
check('Union3 and four real components, ξ = 8', f"n_s = {full['tilt']:.5f}, r = {full['waves']:.5f}, Ω_k = {full['curve']:.5f}",
      [round(full[k],5) for k in ('tilt','waves','curve')] == [.96711,.00292,.00267] and round(full['leftover'],4)==.0258)

retest = saved_field('repeat')
candidate = retest['5.0']
check('Union3 retest at 171.3 GeV and ξ = 5', f"ΔN_eff = {candidate['run']['leftover']:.4f}",
      consistent(candidate) and candidate['field']['params']['mt']==171.3 and candidate['field']['params']['xi']==5.
      and round(candidate['run']['leftover'],4)==.1116 and
      all(not r['stopped'] and r['delta_neff'] < .3 for r in candidate['repeat'][:3]) and candidate['repeat'][3]['stopped'])
check('first Union3 updates at higher coupling', 'growth stop at ξ = 5.5 and 6',
      all(retest[k]['field']['stopped'] and not retest[k]['history'] and
          matched_ok(retest[k]['run']) and len(retest[k]['repeat'])==4 and all(r['stopped'] for r in retest[k]['repeat']) for k in ('5.5','6.0')))

head('The 171.3 GeV candidate')
fixed_run = candidate['run']
st = saved_field('stability')
ss = st['summary']
bad_seeds = [1083,181,301,1598]
check('scalar evolution, unselected seeds and selected stress tests', f"0 of 96 early stops, then {ss['ranked_stops']}",
      st['params']==candidate['field']['params'] and all(fixed_run[k]==v for k,v in st['background'].items())
      and ss['screen_stops']==0 and all(not st['screen']['seed '+str(i)]['stopped'] and
          st['screen']['seed '+str(i)]['last_x'] >= 2.1 for i in range(96))
      and ss['score_range']==[96,2047] and len(ss['ranked_seeds'])==8
      and ss['ranked_stops']==ss['repeated_stops']==ss['lowpass_stops']==bad_seeds and
      all(st['late']['ranked '+str(i)]['stopped']==(i in bad_seeds) for i in ss['ranked_seeds']) and
      all(st['probes'][k+str(i)]['stopped'] for k in ('repeat ','lowpass ') for i in bad_seeds),
      'including the four that broke a stronger setting')
xs = [st['probes'][k]['stop_x'] for k in ['repeat fine 48','repeat 1083','repeat fine 80']]
check('stop on three meshes, seed 1083', [round(x,4) for x in xs],
      max(xs)-min(xs)<.004 and 1.7<min(xs)<1.71 and
      st['late']['high 57']['max_mu_over_zero']>1.1 and not st['late']['high 57']['stopped'] and
      all(st['late'][k+' change finer']['stopped'] for k in ('top','Higgs','scale')))
th = saved_field('thermal')
gauge = th['runs']
deep = [gauge['deep '+k] for k in ('reference','nine channels')]
check('SU(2) with and without modeled decays, four times the first zero', [round(r['stop'],4) for r in deep],
      all(v==(st['params'] if k=='params' else fixed_run[k]) for k,v in th['input'].items())
      and near(th['zero_GeV'],st['barrier']['quartic_zero_GeV'],1e-10)
      and [r['channels'] for r in deep]==[0.,9.] and
      all(r['peak_scale_GeV']>=4*th['zero_GeV'] and r['seed']==73 and r['threshold']==4
          and 1.67<r['stop']<1.68 and 'heat' not in r for r in deep)
      and near(gauge['weak control']['heat'],candidate['field']['heat'],.001))
check('gauge constraint and step refinement', f"{len(gauge)} runs",
      len(gauge)==21 and all(v['gauss']<1.e-9 and v['energy_error']<.003 for v in gauge.values()) and
      all(abs(gauge[k]['stop']-gauge[v]['stop'])<.003 for k,v in
          [('reference','half step'),('reference','finer'),('nine channels','nine half step'),
           ('extended','extended half step'),('selected 1083','selected 1083 half step')]))
rate = th['rates']
check('conditional minimum visible fraction at the 0.30 budget', f"{rate['visible_fraction']:.6f}",
      near(rate['visible_fraction'],(1+fixed_run['dark']/fixed_run['heat'])/(1+.3/factor),1.e-10)
      and 0 < rate['early_depth_scale'] < .004 < rate['required_depth'] < rate['late_depth_scale'])
prim = saved_field('primordial')
wall = saved_field('primordial_wall')
quad = saved_field('primordial_tt')
with open(os.path.join(HERE,'slope','primordial.dat')) as file:
    spectrum = [list(map(float,l.split())) for l in file if not l.startswith('#')]
point = next(data for data in spectrum if data[0]==.05)
check('continuum in CAMB conventions', f"{len(spectrum)} samples, r = {point[2]/point[1]:.8f}",
      prim['input']==candidate['modes']['input'] and prim['points']==len(spectrum)==1206 and
      all(len(p)==3 and min(p)>0 and all(map(math.isfinite,p)) for p in spectrum) and
      all(a[0]<b[0] for a,b in zip(spectrum,spectrum[1:])) and near(point[1],prim['As'],1.e-10)
      and near(point[2]/point[1],prim['r'],1.e-10) and near(prim['r'],fixed_run['waves'],.0002)
      and max(prim['six_samples']+prim['join']+prim['varied'])<1e-6)
check('bubble wall and tensor quadrupole check', f"peak p = {wall['peak_p']:.5f}",
      wall['input']==[fixed_run['g'],fixed_run['M2'],fixed_run['bubble']['out']] and
      wall['flux']<1e-6 and len(quad)==3 and all(near(v['recovered'],v['base'],.01)
      and .0038<v['difference_even']<.0042 and .0038<v['difference_flat']<.0042 for v in quad))
planck = saved_field('sky')
sky = planck['profiles']
fine = saved_field('sky_checks')
pin = sky['fixed']


def scores_ok(r):
    p = r['parts']
    return (set(p)=={'Plik','lowT','lowE','lensing','DESI','Union3','priors'} and
            abs(r['joint']-sum(p.values()))<1.e-7 and
            abs(r['joint']-r['cmb']-p['DESI']-p['Union3'])<1.e-7)


check('Planck reference scores, foreground fits and fixed background', f"100 theta* = {pin['derived']['thetastar']:.6f}",
      [round(x,4) for x in planck['reference']]==[-1172.4654,-11.6257,-197.9898,-4.421] and
      all(scores_ok(r) and len(r['nuisance'])==21 and r['steps'][-1]['max_shift']<.1 and
          max(v['Plik_error'] for v in r['steps'])<1.e-5 for r in sky.values())
      and pin['free']==['tau'] and pin['x']['h']==fixed_run['h'] and pin['x']['log_As_ratio']==0
      and pin['x']['wb']==candidate['fit']['wb'] and pin['x']['wbc']==candidate['fit']['wbc']
      and near(pin['derived']['w0'],fixed_run['w'],1.e-5)
      and near(pin['derived']['N_eff'],3.044+fixed_run['leftover'],1.e-8))
for data, who, values in [(sky,'search',[21.19,9.98,3.5,-1.99]),(fine,'tighter',[20.98,9.89,3.31,-2.12])]:
    deltas = [data['fixed' if pinning else 'field_'+k][k]-data['flat_'+k][k]
              for pinning in (True,False) for k in ('cmb','joint')]
    check('Planck then joint differences from flat, fixed then refitted, '+who,
          [round(d,2) for d in deltas], all(abs(a-b)<.02 for a,b in zip(deltas,values)))
check('sensitivity to primordial shape at fixed parameters', 'change below 0.03 in Planck score',
      all(scores_ok(r) for r in fine.values()) and all(abs(fine[k]['cmb']-fine['fixed']['cmb'])<.03
      for k in ['powerlaw','wall','no_low_p']) and fine['standard']['cmb']-fine['fixed']['cmb']>150)


back = saved_field('sky_return')
for code in ('cmb','joint'):
    tag = 'field_'+code
    r = back[tag]
    field, trial, weak = r['run'], r['scalar'], r['gauge']
    check('refitted bubble, scalar and SU(2) test, '+code, f"conditional ΔN_eff = {field['leftover']:.5f}, gauge stop at {weak['stop']:.4f}",
          r['x']==sky[tag]['x'] and matched_ok(field) and near(field['h'],r['x']['h'],1.e-4)
          and field['lam']==fixed_run['lam'] and near(field['curve'],fixed_run['curve'],.0003)
          and not trial['stopped'] and trial['params']==st['params'] and r['track'][-1]['error']<.0002
          and near(trial['heat'],field['heat'],.0002) and near(r['As'],2.1e-9*math.exp(r['x']['log_As_ratio']),.0002)
          and near(r['r'],field['waves'],.0002) and near(r['derived']['N_eff'],3.044+field['leftover'],1.e-9)
          and near(r['derived']['w0'],field['w'],1.e-5) and abs(fine[tag][code]-r[code])<.2
          and scores_ok(r) and r['Plik_error']<1.e-5 and weak['channels']==9 and weak['seed']==73
          and 'heat' not in weak and weak['gauss']<1.e-9 and weak['energy_error']<.001
          and weak['peak_scale_GeV']>=4*th['zero_GeV'] and 1.67<weak['stop']<1.68)


final_deltas = []
for code in ('cmb','joint'):
    base = fine['flat_'+code]['profiled']
    for trial in (fine['fixed']['profiled'],back['field_'+code]):
        final_deltas.append(round(trial[code]-base[code],2))
check('Planck then joint, original and rebuilt differences in each', final_deltas,
      final_deltas==[20.97,3.27,9.88,-2.17] and
      all(scores_ok(fine[k]['profiled']) and fine[k]['profiled']['Plik_error']<1.e-5 for k in sky),
      'missed Planck by 21 points', page=GAPS)
gas = saved_field('screening')
sr = gas['runs']
check('fermion response, zero coupling and two extreme gas assignments',
      [round(sr[k]['stop'],5) for k in ('free','light','top')],
      gas['input']['original_params']==st['params'] and gas['input']['H_end_GeV']==fixed_run['H_end_GeV']
      and gas['quadrature_error']<1.e-11 and near(sr['free']['stop'],deep[1]['stop'],1.e-9)
      and near(sr['free']['final']['gas'],deep[1]['final_daughters'],1.e-8)
      and all(v['gauss']<1.e-9 and v['energy_error']<.002 and v['deposit_error']<1.e-12 and
              v['final']['peak_over_zero']>=4 and 1.67<v['stop']<1.70 for v in sr.values())
      and all(abs(sr[k]['stop']-sr[k+' half']['stop'])<.0004 for k in ('top','light'))
      and .02<sr['top']['stop']-sr['free']['stop']<.021)


head('Two settings that survive the weak force (slope/weak.json)')
wk, wsky = saved_field('weak'), saved_field('weak_sky')
need = factor*fixed_run['dark']/.3
def alive(rows): return all('stop' not in r for r in rows)


def cell(mt, x): return next(r for r in wk['grid'] if r['mt'] == mt and r['xi'] == x)


okay = {mt: [x for x in (3., 3.5, 4., 4.5, 5.) if 'stop' not in cell(mt, x) and cell(mt, x)['energy'] > need] for mt in sorted({r['mt'] for r in wk['grid']})}
check('couplings that hold enough energy, by top mass', okay, okay[171.3] == [4., 4.5] and not okay[171.35] and not okay[171.4] and all('stop' in cell(171.4, x) for x in (3., 3.5, 4., 4.5, 5.))
      and 'stop' in cell(171.3, 5.) and all('stop' in r for r in wk['checks'] if r['mt'] == 171.4 or r['xi'] == 5.), 'With a top quark of 171.3 GeV, two settings passed the first test', 'At 171.35 GeV none of the settings we tried passed')
same = [r for r in wk['checks'] if r['mt'] == 171.3 and r['xi'] < 5]

check('other starts, finer steps, finer grids and decays at 4 and 4.5', f"{len(same)} runs, {min(r['energy'] for r in same if r['xi'] == 4.):.0f} to {max(r['energy'] for r in same if r['xi'] == 4.):.0f} and "
      f"{min(r['energy'] for r in same if r['xi'] == 4.5):.0f} to {max(r['energy'] for r in same if r['xi'] == 4.5):.0f}",
      alive(same) and {1083., 181., 301., 1598.} <= {r['seed'] for r in same} and min(r['energy'] for r in same) > need
      and all(r['gauss'] < 1e-9 and r['energy_error'] < .003 for r in wk['grid']+wk['checks'] if 'stop' not in r))
done = {k: v['run'] for k, v in wk['settled'].items()}
check('both histories agree with themselves', {k: f"{v['curve']:+.4f}, tilt {v['tilt']:.4f}, waves {v['waves']:.4f}, extra {v['leftover']:.4f}" for k, v in done.items()},
      all(matched_ok(v) for v in done.values()) and all(v['track'][-1]['change'] < .005 and alive([v['field']]+v['repeats']) for v in wk['settled'].values())
      and [round(done[k]['curve'], 4) for k in ('4.5', '4.0')] == [.0027, .0024] and all(round(v['tilt'], 3) == .967 for v in done.values()),
      'by 0.0024 to 0.0027')
check('the same in the list of gaps', [f"{done[k]['lam']:.2f}, {done[k]['waves']:.4f}, {wk['settled'][k]['field']['leftover']:.3f}, {done[k]['heat_GeV']:.1e}" for k in ('4.5', '4.0')], True,
      '0.0027 and 0.0024', '0.86 and 0.88', '0.0029 and 0.0027', '0.080 and 0.184', '7.4 and 4.0 × 10⁷ GeV', page=GAPS)
turn = [(1+v['dark']/v['heat'])/(1+.3/factor) for v in (done['4.5'], done['4.0'])]
check('least share of the energy that has to become heat', ', '.join(f'{t:.4f}' for t in turn), [int(100*t) for t in turn] == [93, 96],
      'more than 93% of the energy has to make it at ξ = 4.5, and more than 96% at ξ = 4', page=GAPS)
gap = [[wsky[k]['tighter'][t]-fine['flat_'+t]['profiled'][t] for t in ('joint', 'cmb')] for k in ('4.5', '4.0')]
check('full Planck maps against the best flat universe, with distances and alone', ', '.join(f'{a:+.2f} {b:+.2f}' for a, b in gap),
      [[round(v, 1) for v in g] for g in gap] == [[-2.9, 7.3], [1.6, 12.3]], 'comes out 3 points ahead', 'it’s 7 points behind')
past = [(172.52-e)/math.hypot(.33, .42) for e in (171.3, 171.35)]
check('the direct top mass over our limit', f'{past[1]:.2f} to {past[0]:.2f} sigma', all(round(v) == 2 for v in past), 'about 2 sigma past it')

def check_particles():
    head('Fermion production and plasma screening at 171.3 GeV')
    methods = saved_field('fermion_checks')
    spin = methods['dirac']
    wave = methods['wave']
    k2 = (2*math.sin(math.pi/16))**2
    check('free jump, local weak rotations, dense exponential, static screening',
          f"wave mean {wave['mean'][-1]:.6f}, exact {wave['static']:.6f}",
          spin['errors']['quench']<1e-6 and all(v<1e-11 for k,v in spin['errors'].items() if k!='quench')
          and near(wave['static'],k2/(k2+.6**2),1e-12) and abs(wave['mean'][-1]-wave['static'])<1e-5
          and wave['gauss']<1e-10 and max(methods['top'].values())<1e-10
          and all(3.9<a/b<4.1 for series in (spin['split'],wave['max_error']) for a,b in zip(series,series[1:])))
    probes = saved_field('fermions')

    def observed(xi, n=16, **changes):
        args = dict(dict(xi=xi,n=n,y=.5,degree=255,noise=0,dt=.02,frozen=False), **changes)
        (row,) = [r for r in probes if all(r[k]==v for k,v in args.items())]
        return sum(row['trace'][-1]['energy'])/2

    def constrained(r):
        return r['gauss']<1e-9 and r.get('energy_error',r.get('error',1.))<.01

    settings = [4.,4.5]
    check('3D probe on both original histories', [round(observed(x,48),3) for x in settings],
          len(probes)==20 and all(constrained(r) and all(p['norm_error']<1.e-10 and min(p['energy'])>0
                and min(p['number'])>0 for p in r['trace']) for r in probes)
          and all(near(r['E'],wk['settled'][str(r['xi'])]['field']['energy'],1.e-8)
                  for r in probes if r['xi'] in settings and r['n']==48)
          and max(max(p['energy']) for r in probes if r['frozen'] for p in r['trace'])<1.2e-7
          and [round(observed(x,48),3) for x in settings]==[4.457,4.748])
    ratios = [observed(x,32)/observed(x) for x in settings]
    check('late probe energy when doubling resolution at fixed volume', [round(x,2) for x in ratios],
          min(ratios)>4 and all(near(observed(x,**p),observed(x),.01)
              for x in settings for p in [dict(dt=.01),dict(noise=1),dict(degree=511)])
          and all(1.4<observed(x,y=0.)<1.5 for x in settings))
    rare = saved_field('rare')
    top = saved_field('yukawa')['runs']
    light = saved_field('kinetic')['runs']
    check('top modes alone, energy shares', [round(top[str(x)+' full']['R_over_E'],4) for x in settings],
          len(top)==18 and all(constrained(r) and r['spin_error']<1e-9 and r['peak_occupation']<=1+1.e-10
              and ('E' not in r or near(1+r['R_over_E'],1+r['R']/r['E'],1.e-9)) for r in top.values())
          and all(top[str(x)+' full']['final']['peak_occupation']>.9 and top[str(x)+' free']['peak_R']<1e-12
              and 'stop' in top[str(x)+' tail'] for x in settings)
          and [round(top[str(x)+' full']['R_over_E'],4) for x in settings]==[.064,.0919])
    check('light decay pairs alone, energy shares', [round(light[k]['fraction'],3) for k in ('4','4.5')],
          all(constrained(r) and r['peak_f']<=1+1e-10 and r['deposit_error']<1e-11
              and ('fraction' not in r or near(r['fraction'],r['fermions']/r['total'],1.e-9))
              for r in light.values()) and all(.25<light[k]['fraction']<.37 and 'stop' in light[k+' stress']
              for k in ('4','4.5')))
    for x, target in [(4.,14.),(4.5,8.)]:
        r = rare[str(x)]
        a = r['conditioned']
        check('imposed fluctuation, ξ = '+str(x), [round(a[k]['stop'],4) for k in ('reference','half','finer')],
              near(r['H_end_GeV'],done[str(x)]['H_end_GeV'],1.e-11)
              and all(constrained(t) and t['target']==target and t['zero_crossing']<t['stop']<2.1
                  for t in a.values()) and a['finer']['n']==64 and a['half']['dt']==.005
              and max(abs(a[k]['stop']-a['reference']['stop']) for k in ('half','finer'))<.003
              and all(constrained(t) and 'stop' in t for t in r['gas'].values())
              and 'stop' not in r['smaller']['48'] and (x!=4 or 'stop' in r['smaller']['64']))
    combined, longer, starts = [saved_field(k) for k in ('plasma','later_pairs','starts')]
    full = sorted((r for r in combined if r['n']==48 and r['response']==1 and r['end']==2.8),
                  key=lambda r:r['xi'])
    check('both sources and the weak current, shares at 4 and 4.5', [f"{100*r['fraction']:.2f}%" for r in full],
          [r['xi'] for r in full]==settings and [round(100*r['fraction']) for r in full]==[36,40]
          and all(r['seed']==73 and r['peak_over_zero']<.6 and r['peak_collective']>0
                  and r['current_variation']/r['total']<.006 and r['equal_energy_FD_distance']>.59
                  and r['highest']['debye2']<.01*r['highest']['W_mass2'] for r in full),
          'about 36% and 40%')
    check('balance of work, charge and particle energy', f"{len(combined+longer+starts)} runs",
          len(combined)==16 and all(constrained(r) and r['spin_error']<1.e-9 and r['deposit_error']<1.e-11
          and r['current_variation']+1.e-10>=abs(r['current_work'])
          and 0<=r['peak_top']<=1+1.e-10 and 0<=r['peak_light']<=1+1.e-10
          and (r['response']!=0 or r['peak_collective']==r['current_work']==0.)
          for r in combined+longer+starts)
          and all(near(r['fraction'],(r['light']+r['top'])/r['total'],1.e-9)
                  and near(r['extra_if_all'],factor*done[str(r['xi'])]['dark']/r['total'],1.e-9)
                  and near(r['needed'],(factor+r['extra_if_all'])/(factor+.30),1.e-9)
                  and ('energy_by_p' not in r or near(sum(r['energy_by_p']),r['final']['light'],1.e-9))
                  for r in combined+longer if 'fraction' in r))
    small = [r for r in combined if r['n']==24]
    check('separate source limits and time step test', [round(r['fraction'],4) for r in small],
          len(small)==9 and near(small[-1]['fraction'],top['4.5 small']['R_over_E'],1.e-8)
          and near(small[-2]['fraction'],light['small']['fraction'],1.e-8)
          and small[3]['dt']==.01 and small[3]['energy_error']<.3*small[0]['energy_error']
          and abs(small[3]['fraction']-small[0]['fraction'])<.001)
    check('seven earlier starts with both sources, peak / first zero',
          [round(max(r['peak_over_zero'] for r in full+starts if r['xi']==x),3) for x in settings],
          len(starts)==12 and all({r['seed'] for r in full+starts if r['xi']==x}==
          {73,11,19,1083,181,301,1598} for x in settings)
          and all(r['n']==48 and r['L']==32 and r['response']==1 and r['end']>=2.1
                  and r['peak_over_zero']<1 and 'stop' not in r for r in full+starts),
          'all seven starts held up in the early test')
    stops = sorted((r for r in combined if 'stop' in r),key=lambda r:r['xi'])
    check('runaways despite the response, two imposed patches and ξ = 5',
          [round(r['stop'],4) for r in stops],
          [(r['xi'],r.get('target')) for r in stops]==[(4.,14.),(4.5,8.),(5.,None)] and
          all(r['peak_over_zero']>=4 and r['crossing']['x']<r['stop']<1.8 and
              r['crossing']['light_mass2']+r['crossing']['top_mass2']<.002*abs(r['crossing']['curvature'])
              and r['crossing']['debye2']<.01*r['crossing']['W_mass2'] for r in stops))
    check('extended gas spectra, distance from Fermi–Dirac',
          [round(r['equal_energy_FD_distance'],3) for r in longer],
          {(r['xi'],r['n']) for r in longer}=={(x,n) for x in settings for n in (16,24)}
          and all(r['end']==3.4 and .58<r['equal_energy_FD_distance']<.66
                  and [a['end'] for a in r['windows']]==[2.8,3.1,3.4]
                  and all(near(a['fraction'],(a['light']+a['top'])/a['total'],1.e-9)
                          and .35<a['fraction']<.44 for a in r['windows']) for r in longer))


check_particles()


def check_scattering():
    head('Scattering and a common gas at ξ = 4.5')
    source = saved_field('handoff_gas')
    swapped = {n:saved_field('match_'+n) for n in source}
    def inventory(r):
        e = r['energy']
        if not (r['xi']==4.5 and r['seed']==73 and r['energy_error']<.002
                and r['gauss']<1.e-9 and r['ledger_error']<1.e-10 and
                near(sum(e[k] for k in ('higgs','gauge','collective','top','light')),e['total'],1.e-10)):
            return False
        for k in ('light','top'):
            a = r[k]
            h = a['dp']
            numbers = [a['states']*h**3*((j+.5)**2+(1/12 if k=='light' else 0))*v/(2*math.pi**2)
                       for j,v in enumerate(a['f'])]
            if not (min(a['f'])>=-1.e-12 and max(a['f'])<=1+1.e-9
                    and near(sum(numbers),a['number'],1.e-9)
                    and near(sum((j+.5)*h*v for j,v in enumerate(numbers)),a['E0'],1.e-9)
                    and near(sum(math.hypot((j+.5)*h,a['mass'])*v for j,v in enumerate(numbers)),e[k],1.e-9)):
                return False
        return True
    check('energy, charge and the incoming distributions at two times', sorted(source),
          set(source)=={'16','24','48'} and all(
          source[n]['source_error']<1.e-8 and source[n]['L']==swapped[n]['L']
          and {source[n]['x'],swapped[n]['x']}=={2.8,3.4}
          and all(inventory(d[n]) for d in (source,swapped))
          and near(swapped[n]['series'][-1]['total'],swapped[n]['energy']['total'],1.e-10) for n in source))
    rates = saved_field('hard_rate')
    ev = rates['evolution']
    times = [round(ev[k]['within_one_percent']['x'],2) for k in ('mean','high_tight')]
    check('four lepton states, 1% kinetic shape, two cuts', times,
          times==[7.19,9.29] and near(ev['mean']['rate'],rates['grids']['48']['runs']['mean']['rate'],.001)
          and all(max(r['conservation_error'],r['balance_error'])<1.e-9 for r in ev.values()))
    evap, drift = saved_field('evaporation'), saved_field('drift')
    check('Higgs amplitude, angular integrals and weak drift',
          f"reference rate {drift['mean']['rate']:.4g}",
          max(evap['max_trace_error'],evap['max_quadrature_relative_change'])<1.e-7
          and sum(bool(r['reached']) for r in evap['fast_bath'])==3
          and all(near(r['rate'],r['coarse'],.01) and r['se']<.005*r['rate'] for r in drift.values()))
    tests = saved_field('scatter_checks')
    check('direct reaction sums, derivatives, equilibrium and thermal rate',
          f"max relative rate error {max(abs(r['relative']) for r in tests['thermal_limit']):.2g}",
          all(max(r['energy'],r['equilibrium'],r['fold'])<1.e-12 and
              r['entropy']>0 and r['jacobian']<1.e-7 for r in tests['kernels'].values())
          and tests['kernels']['closed']['number']<1.e-12 and tests['count']['DN_lower']>1.
          and all(abs(r['relative'])<.001 for r in tests['thermal_limit']))
    hard, contact = saved_field('scatter_channels'), saved_field('scatter_contact')
    def valid(r):
        a = r['inputs']
        d = (swapped if a['alternate'] else source)[str(a['grid'])]
        E = d['energy']['total']
        f = r['end']['gas']
        D = done['4.5']['dark']
        minimum = (1+D/E)/(1+.30/factor)
        initial = (d['light']['E0']+d['top']['E0'])/E
        if not (near(E,r['E'],1.e-10) and near(initial,r['initial']['gas'],1.e-9)
                and near(r['initial']['x'],d['x'],1.e-10) and near(r['minimum'],minimum,1.e-10)
                and near(r['extra_if_gas_thermal'],factor*(1-f+D/E)/f,1.e-8)
                and r['min_f']>=-1.e-6 and r['min_number']>=-1.e-6 and r['max_pauli']<=1.00001
                and r['energy_error']<3.e-7):
            return False
        for key,tol in [('thermal',.01),('strict',.001)]:
            def passed(v):
                return max(v['DE'],v['DN'],v['species']/2)<=tol+1.e-9 and v['overlap']>=minimum-1.e-9
            if passed(r['end'])!=(r[key] is not None):
                return False
            if r[key] and not (passed(r[key]) and d['x']<=r[key]['x']<=r['end']['x']):
                return False
        for row in [r['initial'],r['end']]+r.get('track',[]):
            if (not near(row['gas']+sum(row['reservoir'])+a['locked']*(1-initial),1.,3.e-7)
                    or not near(row['overlap'],row['gas']*(1-row['DE']),1.e-8)):
                return False
        return True
    check('energy, exclusion, overlap and extra radiation', len(hard)+len(contact),
          len(hard)==37 and len(contact)==7 and all(valid(r) for r in [*hard.values(),*contact.values()]))
    early = hard['hard']
    pct = [round(100*hard[k]['end']['gas'],1) for k in ('hard','hard8')]
    check('common gas at equality, two Higgs cuts in percent', pct,
          pct==[94.9,81.9] and round(early['minimum']*100)==93 and hard['hard8']['thermal'] is None
          and round(early['thermal']['x'],2)==10.12 and early['strict'] and hard['hard5']['strict']
          and all(abs(hard[k]['thermal']['x']-early['thermal']['x'])<.002 for k in ('fine','short','tolerance')),
          'need about 93%', 'the gas reached 94.9%', 'it reached 81.9%')
    check('closed channels and incomplete equilibration',
          f"gas alone {100*hard['only_gas']['end']['gas']:.2f}%",
          all(hard[k]['thermal'] is None for k in ('no_weak','no_higgs','no_scatter','only_gas','line_only'))
          and contact['locked10']['strict'] and contact['locked15']['thermal'] is None
          and contact['no_exchange']['end']['gas']>.999 and contact['no_exchange']['thermal'] is None)
    late = [hard['late'+n] for n in source]
    check('delayed switch, current held or released', [round(r['end']['gas'],4) for r in late],
          all(hard[k]['strict'] for k in ('early16','early24','hard'))
          and all(not r['thermal'] for r in late)
          and all(hard['drift'+n]['strict'] for n in source)
          and all(near(r['current'],hard[r['name']]['initial']['reservoir'][2],1.e-9)
                  and near(1-r['release'],min(1.,(1-r['minimum'])/r['current']),1.e-9)
                  and abs(r['depth']-r['epsilon']*r['available']*drift['mean']['rate'])<1.e-9
                  for r in tests['floor']))
    late48 = next(r for r in tests['floor'] if r['name']=='late48')
    check('48³, minimum fraction of stored current energy needed', f"{100*late48['release']:.2f}%",
          round(100*late48['release'],2)==64.38 and .000078<late48['epsilon']<.000080
          and hard['below']['thermal'] is None and hard['above']['strict']
          and round(100*hard['late48']['end']['gas'],1)==80.3
          and round(100*hard['faint48']['end']['gas'],2)==94.62
          and hard['tight_faint']['thermal'] is None and hard['higher_cut_at_late']['strict']
          and hard['tight_early_fast']['thermal'] is None
          and all(near(r['end']['reservoir'][2],late48['current']*math.exp(-late48['available']*r['inputs']['drift']),.001)
                  for r in (hard[k] for k in ('late48','below','above','faint48','heavy_drift'))),
          'at least 64% of that back')


check_scattering()


def check_dissipation():
    head('Weak charge and current at ξ = 4.5')
    grid, modes = saved_field('moment_grid'), saved_field('active_modes')
    limits = saved_field('current_limits')
    z, a = modes['48'], limits['48']
    check('split charge and current, gauge and energy checks', [round(z[k],3) for k in ('X','Y')],
          set(grid)==set(modes)==set(limits)=={'16','24','48'} and all(
              max(r['checks'].values())<1.e-8 and r['xi']==4.5 and r['seed']==73
              and near(r['final']['collective'],modes[k]['X']+modes[k]['Y'],1.e-9)
              and near(r['needed_Y_if_X_held'],modes[k]['need_if_X_stays'],1.e-9)
              and r['bounds']['mD']['max_Y']<.01 for k,r in grid.items())
          and round(100*z['required'],1)==64.4 and round(100*z['need_if_X_stays'],1)==83.7)
    def capacity(n):
        q = limits[n]
        r = saved_field('match_48') if n=='48' else saved_field('handoff_gas')[n]
        h = r['light']['dp']
        Q = .55/2*36*h**3/(2*math.pi**2)*sum(
            (j*j+j+1/3)*min(f,1-f) for j,f in enumerate(r['light']['f']))
        b = q['late']
        return (near(b['energy_limit'],Q**2/(2*r['debye2']),1.e-9)
                and b['energy_limit']<=b['light_energy']/4<b['collective']
                and q['local']['min_number_center']>b['number']
                and q['local']['min_energy_volume']>b['light_energy']
                and q['history']['global_limit']['persistent']<3.4)
    check('48³, collective energy and isotropic capacity',
          [round(a['late'][k],2) for k in ('collective','energy_limit')],
          all(capacity(n) for n in limits) and round(a['late']['energy_limit'],1)==19.0
          and round(a['late']['collective'],1)==54.9 and a['history']['site_limit']['persistent']<2.8,
          '54.9 units', 'at most 19.0')
    angular, rates = saved_field('angular')['runs'], saved_field('weak_rate')
    check('angular collision response, rate per conformal time', f"{rates['48']['eight']:.6g}",
          len(angular)==15 and all(near(r['projection'],(8*r['direct']+r['cross'])/9,1.e-10)
              and near(r['first_leg'],r['direct'],.005)
              and all(0<=v['free_energy']<=v['current']<=1 for v in r['depths']) for r in angular.values())
          and all(near(r['pair']*8,r['eight'],1.e-10) and r['relative_error']<.01 for r in rates.values())
          and near(rates['48']['independent'],rates['48']['pair'],.001)
          and near(rates['48']['eight'],.000528676,.0001)
          and near(rates['48']['occupancy'],.00008085,.0001)
          and near(rates['thermal_0.05']['pair'],angular['1.50 mean']['direct'],.0003))
    check('Gauss constraint, static energy and active oscillators', round(z['static'],4),
          all(max(r['gauss'],r['error'],r['residual'])<1.e-8
              and near(r['nu_over_H'],r['nu']/r['q'],1.e-10)
              and near(r['nu_GeV'],r['nu']*saved_field('weak')['settled']['4.5']['run']['H_end_GeV']*math.exp(-3.4),1.e-10)
              and near(r['static'],r['static_X']+r['static_E'],1.e-9)
              and near(r['static']+r['mobile'],r['electric']+r['X']+r['Y'],1.e-9)
              and 0<r['static']<r['cap'] and near(r['nu'],rates[k]['eight'],1.e-10)
              and near(r['required'],1-r['cap']/(r['X']+r['Y']),1.e-9)
              for k,r in modes.items()))
    results = saved_field('recovery')
    rows = results['runs']
    def budget(r):
        inputs = r['inputs']
        p = modes[str(inputs['grid'])]
        E,S = r['E'],inputs['static']
        reserve = p['mobile'] if inputs['mode']=='block' else p['Y']
        return (r['release'] and r['strict'] and r['energy_error']<3.e-7
                and r['min_f']>=-1.e-6 and r['max_pauli']<=1.00001
                and near(E*r['initial']['reservoir'][2],reserve,1.e-8)
                and near(S+E*r['release']['reservoir'][2],p['cap'],1.e-8)
                and r['onset']<r['release']['x']<r['strict']['x']<r['end']['x']
                and r['end']['overlap']>=r['minimum'] and r['extra_if_gas_thermal']<=.30
                and all(near(v['gas']+sum(v['reservoir'])+S/E,1.,1.e-7)
                        for v in (r['initial'],r['release'],r['thermal'],r['end'])))
    check('conditional 48³ heat shares with the drive removed, percent',
          [round(100*rows[k]['end']['gas'],2) for k in ('current','block','held_hardest')],
          len(rows)==12 and results['jacobian']<1.e-7 and all(budget(r) for r in rows.values())
          and round(100*rows['current']['end']['gas'],2)==95.45
          and round(100*rows['block']['end']['gas'],2)==99.68
          and all(abs(rows[k]['thermal']['x']-rows['block']['thermal']['x'])<.002
                  for k in ('points','finer')))
    live, extended, pair = map(saved_field,('live_current','current_long','current_pair'))
    def end_heat(r):
        return r['series'][-1]['heat']
    check('expanding grid with the hard collision term, cumulative transfer',
          [round(end_heat(live[n]),3) for n in ('16','24','48')],
          len(live)==8 and len(extended)==4 and len(pair)==5
          and all(r['gauss']<1.e-9 and r['residual']<1.e-10 and r['energy_error']<.003
              and r['max_field']<1. and r['peak']<=1.0000001 and min(j['rate'] for j in r['series'])>=0
              for d in (live,extended,pair) for r in d.values())
          and end_heat(live['none'])==0 and near(live['none']['collective'],grid['16']['final']['collective'],1.e-10)
          and near(end_heat(live['points']),end_heat(live['16']),.01)
          and near(end_heat(live['time']),end_heat(live['16']),.02)
          and near(end_heat(extended['time']),end_heat(extended['base']),.01)
          and all(live[n]['collective']>live[n]['light']/4 for n in grid))
    check('matched starts, fraction lost by x = 4.5', {k:round(r['fraction_lost'],4) for k,r in pair.items()},
          all(all(abs(a[k]-b[k])<1.e-9 for a,b in zip(r['series'][:7],pair['held']['series'][:7]) for k in a)
              and (not r['fixed'] or r['work']==0)
              and near(r['fraction_lost'],1-r['collective']/r['series'][6]['collective'],1.e-8)
              and abs(r['net']+r['refill']+r['work']-end_heat(r))<1.e-9
              for r in pair.values()) and pair['dynamic']['work']>0 and pair['fixed']['work']==0)
    paid = saved_field('screening_cost')
    def balanced(r):
        first,last = r['series'][6],r['series'][-1]
        U = end_heat(r)
        return (all(abs(a[k]-b[k])<1.e-9 for a,b in zip(r['series'][:7],pair['held']['series'][:7]) for k in a)
                and abs(last['x']-4.5)<1.e-10 and first['heat']==0
                and r['gauss']<1.e-9 and r['residual']<1.e-10 and r['pair_balance']<1.e-10
                and r['peak']<=1.0000001 and r['max_field']<1. and r['energy_error']<.003
                and abs(r['work'])<1.e-7 and abs(last['total']-first['total'])<.02
                and abs(last['work']-first['work']-r['work'])<1.e-9
                and abs(first['collective']-last['collective']-r['net'])<1.e-9
                and abs(r['net']/first['collective']-r['fraction_lost'])<1.e-10
                and abs(U+r['cost']-r['gross'])<1.e-9
                and abs(U-r['net']-r['refill']-r['work'])<1.e-9)
    check('screening work paid after the switch, net release in percent',
          {k:round(100*r['fraction_lost'],2) for k,r in paid.items()},
          set(paid)=={'control','base','tight'} and all(balanced(r) for r in paid.values())
          and paid['control']['gross']==paid['control']['cost']==0
          and all(0<r['cost']<r['gross'] and r['pair_work']<0 and r['partners']==8
                  for r in (paid['base'],paid['tight']))
          and paid['control']['net']<0<paid['tight']['net']<paid['base']['net']
          and round(100*paid['base']['fraction_lost'],1)==17.8
          and round(100*paid['tight']['fraction_lost'],1)==11.7
          and round(paid['base']['gross']-paid['base']['cost'],2)==39.14
          and paid['base']['fraction_lost']<z['required'] and paid['base']['cut']==4 and paid['tight']['cut']==9)


check_dissipation()

head('One dial, two ends')
lam = prof['lambda']
r = {}                                                # waves against ripples
for name, v in (('low', lam['best']+lam['plus']), ('best', lam['best']), ('high', lam['best']-lam['minus'])):
    r[name] = 8/(v*v*one['e_folds_left']**2)          # alpha = 2/(3 lambda^2), r = 12 alpha/N^2, N from the slope
check('gravitational waves from the fade rate', f"{r['low']:.4f} to {r['high']:.4f}, best {r['best']:.4f}", round(r['low'], 3) == .003 and round(r['high'], 3) == .009, 'The 1 sigma range is 0.003 to 0.009')
ends = [runs[k]['waves'] for k in ('fast end of the fade', 'slow end of the fade')]
check('the same from the slope itself', f'{ends[0]:.4f} to {ends[1]:.4f}', (round(ends[0], 3), round(ends[1], 3)) == (.003, .009))
wave = lambda v: 8/(v*v*one['e_folds_left']**2)
fade = prof['fade']
low2, cap = wave(fade['DES-Dovekie']['2'][1]), math.sqrt(8/.033)/one['e_folds_left']
check('the same at 2 sigma', f"from {low2:.4f} up; a fade of {cap:.2f} gives waves at the limit, and 2 sigma reaches down to {fade['DES-Dovekie']['2'][0]:.2f}", round(low2, 3) == .002 and fade['DES-Dovekie']['2'][0] < cap, 'from 0.002 up to today’s limit')
low3 = {k: wave(v['3'][1]) for k, v in fade.items()}
check('the weakest waves at 3 sigma, any set', ', '.join(f'{k} {v:.4f}' for k, v in low3.items()), len(low3) == 5 and round(min(low3.values()), 3) == .001, 'Anything below about 0.001 of the ripples’ power would strain')
first = json.load(open(os.path.join(HERE, 'first-tries', 'first.json')))
match, spread, percentile = first['first']['10']
check('new quantum states, first ten tries against the rest', f"{match:.2f} ± {spread:.2f} in {first['circuits']} circuits", round(match, 2) == .98 and round(spread, 2) == .12 and first['circuits'] == 200 and round(100*percentile,1) == 42.9 and (first['tries']-1000)//10 == 49900, '0.98 ± 0.12', 'Of 49,900 later blocks, 42.9%', page=GAPS)
check('first archived row, relative score', first['first']['1'][:2], abs(first['first']['1'][0]-1) < first['first']['1'][1], 'first ten rows across 200 circuits')
quant = [round(ours['last_hit_quantiles'][p]) for p in ('0.05','0.5','0.95')]
check('last CMB hit on one free electron, Poisson quantiles (Gyr)', quant, quant == [136,163,218], 'nine times out of ten between 136 and 218 billion')
costs = [round(nu['push that only fades, '+k]['cost_of_lab_weight'],2) for k in ('flat','may curve')]
check('cost of 0.059 eV relative to nonnegative masses', f'{costs}, or {costs[0]**.5:.2f} and {costs[1]**.5:.2f} sigma', costs == [2.94,.67] and [round(c**.5,1) for c in costs] == [1.7,.8], 'it shrinks to about 1.7 and 0.8')
union = next(q for q in fut['floors'] if q['set']=='Union3' and q['share']==-10)
check('Union3 counterexample to former 50 Gyr lower bound', union['crunch'], union['crunch'] < 50 and abs(union['worse_by']) < 1)

head('What if the neutrinos hold the push? (fits/stopped.json)')
held = json.load(open(os.path.join(HERE, 'fits', 'stopped.json')))
ours_ = {(q['sn'], q['model']): q['chi2'] for q in map(json.loads, open(os.path.join(HERE, 'fits', 'results.jsonl')))}
theirs = {(q['sn'], q['push'], q['may_curve']): q['chi2'] for q in held['fits']}
SETS5 = ['none', 'Pantheon+', 'Union3', 'DES-Dovekie', 'DESY5']
check('constant push, against the earlier fits', 'ten fits', all(abs(theirs[s, 'constant', c]-ours_[s, 'constant '+k]) < .01 for s in SETS5 for c, k in ((False, 'flat'), (True, 'curved'))))
behind = {s: [theirs[s, k, True]-ours_[s, 'fading curved'] for k in ('held', 'slope 30')] for s in SETS5}
check('points behind our fading push, curve free', ', '.join(f'{s} {v[1]:+.1f}' for s, v in behind.items()),
      all(2 < x < 9.5 for s, v in behind.items() if s != 'none' for x in v) and all(abs(x) < .3 for x in behind['none']),
      'it scores 2 to 9 points behind our fading push, and without them the two are level')
with_sn = [behind[s][1] for s in SETS5[1:]]
check('the same in the list of gaps', f'{min(with_sn):.1f} to {max(with_sn):.1f}, or {min(with_sn)**.5:.2f} to {max(with_sn)**.5:.2f} sigma',
      [round(min(with_sn), 1), round(max(with_sn), 1)] == [2.3, 8.7] and [int(10*v**.5)/10 for v in (min(with_sn), max(with_sn))] == [1.5, 2.9], '2.3 to 8.7 points behind', '1.5 to 2.9 sigma', page=GAPS)
flat3 = [theirs[s, 'slope 30', False]-ours_[s, 'fading flat'] for s in SETS5[1:]]
check('in flat space, against our fading push', ', '.join(f'{v:+.1f}' for v in flat3), sum(abs(v) < 1 for v in flat3) == 3, 'within a point of ours on three of the four supernova sets', page=GAPS)
gain = [ours_[s, 'constant flat']-theirs[s, 'slope 30', False] for s in SETS5]
check('in flat space, against a constant push', ', '.join(f'{v:.1f}' for v in gain), all(round(v) == 3 for v in gain), 'it beats a plain constant push by about 3 points', page=GAPS)
h1 = held['one']
check('how much faster the weight changes than the push', f"{h1['gamma']:.0f}", round(h1['gamma'], -2) == 500, 'about 500 times as fast as the push does')
check('the neutrinos when space was half its size', f"{h1['weight_over_today']['1']:.3f} of today's weight", near(h1['weight_over_today']['1'], 1/8, .05), 'about an eighth as much when the universe was half its size')
check('the push today, pressure over density', f"{h1['w_today']:.4f}", round(h1['w_today'], 3) == -.998, 'w = −0.998', page=GAPS)
check('share of the energy early on, slope 30 and 10, against the 0.36% allowed', ', '.join(f"{100*h1[k]['share_of_matter_era']:.2f}%" for k in ('slope 30', 'slope 10')),
      h1['slope 30']['share_of_matter_era'] < .0036 < h1['slope 10']['share_of_matter_era'])
check('pull between neutrinos over gravity', f"{h1['slope 30']['pull_over_gravity']:.1e}", 1e8 < h1['slope 30']['pull_over_gravity'] < 1e9, 'hundreds of millions of times harder than gravity does', page=GAPS)

head('A twist in the oldest light (slope/twist.json)')
tw = saved_field('twist')
part = {z: [100*tw[k]['share'][z] for k in ('4.5', '4.0')] for z in ('0.5', '1', '2')}
check('share of the full twist', ', '.join(f'{v[0]:.1f}%' for v in part.values()), [[round(x) for x in v] for v in part.values()] == [[57, 57], [79, 79], [93, 93]],
      'light that left 5 billion years ago should carry 57% of the full twist, 8 billion 79% and 10 billion 93%', page=GAPS)
check('when that light left, billions of years ago', ', '.join(f"{tw['4.5']['billions_of_years_ago'][z]:.1f}" for z in part), [round(tw[k]['billions_of_years_ago'][z]) for k in ('4.5', '4.0') for z in part] == [5, 8, 10]*2)
check('the field, against the full run', f"{tw['4.5']['moved']:.4f} and {tw['4.5']['moved_in_the_full_run']:.4f}", all(near(tw[k]['moved'], tw[k]['moved_in_the_full_run'], .001) and abs(tw[k]['w']-tw[k]['w_in_the_full_run']) < 1e-4 for k in ('4.5', '4.0')))
check('room under the X-ray limit', f"{tw['4.5']['limit_over_need']:.1e}", round(tw['4.5']['limit_over_need'], -7) == 4e7)

head('Ripples, xenon and an early black hole')
lean = 5/12*(1-json.load(open(os.path.join(HERE, 'slope', 'weak.json')))['settled']['4.5']['run']['tilt'])
check('lean in the ripples from one push, and how far off the test is', f'{lean:.4f}, {5.1/lean:.0f} times', round(5.1/lean, -1) == 370, 'about 370 times too coarse')
xenon, fast = 131.293*.931494, (544+263)*1e3/c        # GeV, and the fastest a particle bound to our galaxy can meet Earth in June


def hardest(m):                                       # the hardest hit on a xenon nucleus by a particle of m GeV, in keV
    mu = m*xenon/(m+xenon)
    return 2*(mu*fast)**2/xenon*1e6


soft = 248/hardest(7e-6)
check('a 7 keV partner hits this many times too softly', f'{soft:.0e}', 1e13 < soft < 1e14, 'tens of trillions of times too softly')
least = math.sqrt((248-math.hypot(23, 23))*1e-6*xenon/2)/fast
least = least*xenon/(xenon-least)/.938272
check('lightest thing that can hit that hard, in protons', f'{least:.0f}', round(least, -1) == 70, 'at least about 70 times as heavy as a proton', page=GAPS)
check('the early black hole, z = 7.04', f'{age(7.04)/1e6:.0f} million years', near(age(7.04), 7.5e8, .02), 'about 750 million years in')
days = [datetime.date(*d).toordinal() for d in ((2023, 3, 27), (2024, 4, 1), (2026, 12, 31))]   # start and end of the published LZ run, and now
more = (days[2]-days[1])/(days[1]-days[0])            # the published run kept 220 of its days, so the pace cancels
check('LZ data since, at the same pace', f'{more:.1f} times', round(more, 1) == 2.7, 'about 2.7 times as much data', page=GAPS)

head('Endings and odds')
gone = 5120*math.pi*G**2*(1e11*Msun)**3/(hbar*c**4)/yr
check('a black hole of 100 billion Suns is gone after', f'{gone:.0e} years', 99 < math.log10(gone) < 101, 'roughly 10¹⁰⁰ years')
check('coupling black holes can have, over what dark energy needs', f'{.48/3:.2f}', .48/3 <= 1/6, 'at most a sixth of the growth it needs')
odds = [1/(2*stats.norm.sf(s)) for s in (2, 3)]
check('chance alone gives 2 and 3 sigma once in', f'{odds[0]:.0f} and {odds[1]:.0f} tries', [round(o) for o in odds] == [22, 370], 'once in 22 tries', 'once in 370')

print(f"\n{'all checks passed' if not bad else str(bad)+' FAILED'}")
sys.exit(bool(bad))
