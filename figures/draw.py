#!/usr/bin/env python3
"""Draws chain.svg and dark-energy.svg. The chart reads fits/curves.csv and fits/results.jsonl, so it follows the fits."""
import csv
import json
import os

from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
FITS = os.path.join(HERE, '..', 'fits')
INK, QUIET, EDGE, GRID, BLUE, MUTED = '#1d1d1b', '#5f5e58', '#a3a198', '#e4e2da', '#2a6fd6', '#b3b1a8'
FONT = "font-family=\"'Helvetica Neue', Helvetica, Arial, 'Liberation Sans', sans-serif\""


def text(x, y, s, size=12.5, weight=400, fill=INK, anchor='start'):
    return f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{s}</text>'


def svg(w, h, title, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{title}" {FONT}>\n'
            f'<title>{title}</title>\n<rect width="{w}" height="{h}" rx="6" fill="#ffffff"/>\n'+'\n'.join(body)+'\n</svg>\n')


# ------------------------------------------------------------------ the chain
LOOK = {'measured': (INK, 2, '', 'none'), 'supported': (EDGE, 1.25, '', 'none'),
        'guess': (EDGE, 1.25, ' stroke-dasharray="5 4"', 'none'), 'unseen': (BLUE, 2, ' stroke-dasharray="5 4"', '#e6eefb')}
R1, R2, R3, R4, BH = 172, 276, 380, 484, 74


def rect(x, y, w, h, kind):
    stroke, sw, dash, fill = LOOK[kind]
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="8" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{dash}/>'


def box(x, y, w, kind, name, a, b):
    m = x+w/2
    return [rect(x, y, w, BH, kind), text(m, y+25, name, 14, 600, INK, 'middle'), text(m, y+45, a, anchor='middle'), text(m, y+62, b, anchor='middle')]


def arrow(d, tip=True):
    return f'<path d="{d}" fill="none" stroke="{EDGE}" stroke-width="1.25"'+(' marker-end="url(#a)"' if tip else '')+'/>'


def chain():
    t = 'Only two parts of the chain are new'
    b = [f'<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="{EDGE}"/></marker></defs>',
         text(220, 24, t, 16, 600, INK, 'middle'),
         arrow('M220 114V146', False), arrow('M103 146H327', False), arrow(f'M103 146V{R1}'), arrow(f'M327 146V{R1}'),
         arrow(f'M103 {R1+BH}V{R2}'), arrow(f'M309 {R1+BH}V{R2}'), arrow(f'M103 {R2+BH}V{R3}'), arrow(f'M250 {R2+BH}V{R2+BH+15}H160V{R3}'),
         arrow(f'M198 {R3+37}H222'), arrow(f'M103 {R3+BH}V{R4}'), arrow(f'M198 {R4+37}H222'), arrow(f'M416 {R1+BH}V{R4}')]
    b += box(100, 40, 240, 'guess', 'Nothing and everything', 'One state from outside,', 'every state from inside')
    b += [text(230, 135, 'lets go: odds, but no trigger', 12, fill=QUIET)]
    b += box(8, R1, 190, 'supported', 'Light breaks loose', 'Its gravity pulls', 'things together')
    b += box(222, R1, 210, 'unseen', 'One push that fades', 'First the burst,', 'then dark energy')
    b += box(8, R2, 190, 'unseen', 'Neutrino partners', 'Two tip it toward matter,', 'one may be dark matter')
    b += box(222, R2, 174, 'measured', 'First ripples', 'The seeds of every', 'star and galaxy')
    b += box(8, R3, 190, 'measured', 'Atoms and stars', 'Each step is built', 'from the last one')
    b += box(222, R3, 174, 'guess', 'First life', 'A chain copies itself,', 'then gets a wall')
    b += [text(113, R3+BH+19, 'gravity gathers it', 12, fill=QUIET)]
    b += box(8, R4, 190, 'measured', 'Black holes', 'Hide what fell in,', 'then leak faint light')
    b += box(222, R4, 210, 'guess', 'Thin, even and dark', 'Space keeps spreading', 'the leak until it is even')
    for x, kind, name in ((8, 'measured', 'Measured'), (112, 'supported', 'Supported'), (224, 'guess', 'Guess'), (312, 'unseen', 'Not seen yet')):
        b += [rect(x, 588, 24, 16, kind), text(x+30, 600, name, 12, fill=QUIET)]
    return svg(440, 616, t, b)


# ------------------------------------------------------------------ dark energy's history in two fits
def dark_energy():
    rows = [tuple(map(float, r)) for r in list(csv.reader(open(os.path.join(FITS, 'curves.csv'))))[1:]]
    fits = {r['model']: r['chi2'] for r in map(json.loads, open(os.path.join(FITS, 'results.jsonl'))) if r['sn'] == 'DES-Dovekie'}
    sig = [stats.norm.isf(stats.chi2.sf(fits['constant flat']-fits[m], 2)/2) for m in ('fading curved', 'w0wa flat')]
    x0, x1, y0, y1, lo, hi = 46, 424, 88, 282, .5, 1.15

    def X(a): return x0+(12-a)/12*(x1-x0)
    def Y(v): return y1-(v-lo)/(hi-lo)*(y1-y0)

    def line(k, color, sw):
        pts = ' '.join(f'{X(r[0]):.1f},{Y(r[k]):.1f}' for r in rows)
        return f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="{sw}" stroke-linejoin="round"/>'
    t = 'The data don’t need dark energy to have grown'
    b = [text(8, 24, t, 16, 600), text(8, 44, 'Strength compared with today, in two fits to the same data', 12, fill=QUIET)]
    for v in (.6, .8, 1):
        b += [f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{EDGE if v == 1 else GRID}" stroke-width="{1.25 if v == 1 else 1}"/>',
              text(x0-6, round(Y(v)+4, 1), f'{100*v:.0f}%', 12, fill=QUIET, anchor='end')]
    for a in (12, 9, 6, 3, 0):
        b += [text(round(X(a), 1), y1+18, a or 'now', 12, fill=QUIET, anchor='middle' if a else 'end')]
    b += [text((x0+x1)/2, y1+36, 'Billions of years ago', 12, fill=QUIET, anchor='middle'), line(2, MUTED, 2.5), line(1, BLUE, 3),
          text(108, 210, f'Usual formula, in flat space: {sig[1]:.1f} sigma', fill=QUIET),
          text(x0+4, 86, f'Push that only fades, in an open bubble: {sig[0]:.1f} sigma', weight=600),
          text(8, 340, 'Sigma is how strongly each one beats a push that never changes.', 12, fill=QUIET)]
    return svg(440, 352, t, b)


for name, f in (('chain', chain), ('dark-energy', dark_energy)):
    with open(os.path.join(HERE, name+'.svg'), 'w', encoding='utf8') as out:
        out.write(f())
    print('figures/'+name+'.svg')
