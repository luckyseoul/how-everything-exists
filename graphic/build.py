#!/usr/bin/env python3
"""Builds both artboards of 'From a ripple to a cell' from art.py and the copy below."""
import json, os, sys
import art
from art import INK, PAPER, WHITE, GREY, DN

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
HEAD = "'Barlow Condensed', 'Arial Narrow', sans-serif"
BODY = "Barlow, 'Helvetica Neue', Arial, sans-serif"
M, S, X = "Measured", "Supported", "Speculative"
# number, title, when, how sure, words, pieces, what the pieces are in, picture description
STEPS = [
 (1, "The first ripple", "First instant", S, "It comes apart. Space expands fast and stretches tiny quantum ripples to cosmic size. Their pattern still shows in the oldest light.", None, None, "An even grid of parts with a ripple spreading from the middle"),
 (2, "Quarks and electrons", "By a trillionth of a second", M, "The energy that drove it breaks loose as a hot soup of light and particles. Colliders can make tiny drops of it. These three kinds build everything below.", "1", "loose quark or electron", "Loose up quarks, down quarks and electrons flying about"),
 (3, "Protons and neutrons", "About 20 millionths of a second", M, "Quarks lock together in threes. A proton on its own is already a hydrogen nucleus.", "3", "in a proton", "A proton made of two up quarks and one down quark, and a neutron made of one up and two down"),
 (4, "Helium nuclei", "3 to 20 minutes", M, "Protons and neutrons fuse. About a quarter of ordinary matter, by weight, ends up as helium before it gets too cool to go on.", "12", "in a helium nucleus", "Two protons and two neutrons packed together"),
 (5, "First atoms", "By 380,000 years", M, "It’s finally cool enough for nuclei to hold electrons. Helium goes first, then hydrogen, and light is set free.", "14", "in a helium atom", "A helium atom with two electrons and a hydrogen atom with one"),
 (6, "First stars", "100 to 200 million years", S, "Gravity works on the old ripples and squeezes gas until it lights up. Stars are the forge for the next steps.", None, None, "A star forming in a swirl of gas, with nuclei fusing inside"),
 (7, "Carbon, oxygen, iron", "Seen by 300 million years", M, "Big stars fuse helium into carbon, then oxygen, and on up to iron. When they explode, most of it scatters.", "42", "in a carbon atom", "Three helium nuclei make a carbon nucleus, beside a star cut open to show layers from hydrogen down to iron"),
 (8, "Gold and uranium", "When dead stars collide", M, "Colliding neutron stars cram in neutrons faster than an ordinary star can. Telescopes caught a pair doing it in 2017.", "806", "in a uranium atom", "Two neutron stars spiralling together, and a uranium nucleus of 238 protons and neutrons"),
 (9, "Sun and Earth", "9.2 billion years (4.6 billion years ago)", M, "Ash from earlier stars gathers into a new star with rocky planets, water and a full set of elements.", None, None, "Tiles for nine elements above the young Sun, a disc of dust and the Earth"),
 (10, "Life’s ingredients", "Already there in asteroids", M, "A base, a sugar and a phosphate make one letter of RNA. All three have turned up in samples of asteroid Bennu, with no sign of life.", "1,221", "in one RNA letter", "One letter of RNA drawn atom by atom"),
 (11, "A chain that copies itself", "Date unknown", X, "Letters link into a chain that can build copies of itself. In the lab, a 45-letter RNA manages both halves of that job, slowly and in separate runs.", "51,000", "in a 45-letter chain", "A folded chain of 45 letters above a strand being copied three letters at a time"),
 (12, "First cell", "By 10.3 billion years (3.5 billion years ago)", X, "Chemistry gets a wall around it and starts to live. The oldest undisputed fossils are 3.5 billion years old, and genes point to 4.2 billion. How the first cell formed is unknown.", "80 billion", "in the simplest cell grown in a lab", "A simple cell with a wall, a loop of genes and protein makers inside"),
]
SHORT = {1: 'First instant', 2: 'By a trillionth of a second', 3: '20 millionths of a second', 4: '3 to 20 minutes', 5: 'By 380,000 years', 6: '100 to 200 million years', 7: 'Seen by 300 million years', 8: 'When dead stars collide', 9: '9.2 billion years', 10: 'Already in asteroids', 11: 'Date unknown', 12: 'By 10.3 billion years'}
ZERO = ("Nothing and everything", "Before step 1", "Every part is already here, but nothing is apart from anything else. There’s no space between the dots. They’re only a way to draw it.")


def badge(n, how, d=44, fs=26):
    look = {M: f"background: {INK}; color: {WHITE}; border: 3px solid {INK}", S: f"background: {WHITE}; color: {INK}; border: 3px solid {INK}",
            X: f"background: {WHITE}; color: {INK}; border: 3px dashed {INK}"}[how]
    return (f'<span style="flex: none; box-sizing: border-box; width: {d}px; height: {d}px; border-radius: 50%; {look}; display: flex; align-items: center; justify-content: center; '
            f'font-family: {HEAD}; font-weight: 700; font-size: {fs}px; line-height: 1">{n}</span>')


def pic(n, label, extra=""):
    return f'<svg viewBox="0 0 360 200" width="100%" role="img" aria-label="{label}" style="display: block{extra}">{getattr(art, f"s{n}")()}</svg>'


def part(name, t, d=34):
    inner = art.quark(17, 17, 14, t) if t in "ud" else art.electron(17, 17, 9)
    return f'<span style="display: flex; align-items: center; gap: 10px"><svg width="{d}" height="{d}" viewBox="0 0 34 34" aria-hidden="true">{inner}</svg><span>{name}</span></span>'


def page(title, w, h, inner, bg=PAPER):
    return f'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<script src="./support.js"></script>
</head>
<body>
<x-dc>
<helmet>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Barlow+Condensed:wght@600;700&family=Barlow:wght@400;500;600&display=swap">
<style>
body{{margin:0;background:{bg}}}
a{{color:{DN}}}a:hover{{color:{INK}}}
</style>
</helmet>
{inner}
</x-dc>
<script type="text/x-dc" data-dc-script data-props='{{"$preview":{{"width":{w},"height":{h}}}}}'>
class Component extends DCLogic {{
renderVals() {{ return {{}}; }}
}}
</script>
</body>
</html>
'''


def main_board(h):
    key = "".join(f'<div style="display: flex; align-items: center; gap: 12px">{badge("", k, 28, 12)}<span><b style="font-weight: 600">{k}.</b> {t}</span></div>' for k, t in
                  ((M, "Seen directly, or made in a lab."), (S, "Fits the evidence, but not seen directly."), (X, "A best guess, or still unknown.")))
    b = [f'''<div style="background: {PAPER}; color: {INK}; font-family: {BODY}; font-size: 17px; line-height: 1.45">
<div style="max-width: 720px; margin: 0 auto; box-sizing: border-box; padding: 0 24px 56px">
<header style="padding: 44px 0 36px; display: flex; flex-direction: column; gap: 18px">
<p style="margin: 0; font-weight: 600; color: {GREY}">Assembly guide: 12 steps, 3 kinds of part</p>
<h1 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: clamp(56px, 15vw, 104px); line-height: 0.92; letter-spacing: -0.01em; text-wrap: balance">From a ripple to a cell</h1>
<p style="margin: 0; font-size: 20px; line-height: 1.4; max-width: 32em; text-wrap: pretty">It took about ten billion years to get from the first ripple to the first living cell. Each step is built from what the earlier ones made.</p>
<div style="background: {WHITE}; border: 2px solid {INK}; border-radius: 12px; padding: 18px 20px; display: flex; flex-direction: column; gap: 14px">
<p style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 24px; line-height: 1.1">Parts in the box</p>
<div style="display: flex; flex-wrap: wrap; gap: 12px 32px; font-weight: 600; font-size: 18px">{part("Up quark", "u")}{part("Down quark", "d")}{part("Electron", "e")}</div>
<p style="margin: 0; text-wrap: pretty">Everything you can touch is made of these three. “Pieces” counts how many of them are in the thing each step makes.</p>
</div>
<div style="display: flex; flex-direction: column; gap: 10px">
<p style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 24px; line-height: 1.1">How sure are we?</p>
{key}
</div>
</header>''']
    b.append(f'''<section style="padding: 26px 0 30px; border-top: 2px solid {INK}; display: flex; flex-direction: column; gap: 16px">
<svg viewBox="0 0 672 96" width="100%" role="img" aria-label="A perfectly even grid of all three parts" style="display: block">{art.s0()}</svg>
<div style="display: flex; flex-direction: column; gap: 6px">
<div style="display: flex; align-items: center; gap: 12px">{badge("0", X)}<h2 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 32px; line-height: 1.05">{ZERO[0]}</h2></div>
<p style="margin: 0; font-weight: 600; color: {GREY}">{ZERO[1]}. {X}</p>
<p style="margin: 0; max-width: 36em; text-wrap: pretty">{ZERO[2]}</p>
</div>
</section>''')
    for n, title, when, how, words, pcs, what, alt in STEPS:
        cnt = ""
        if pcs:
            about = "About " if pcs in ("51,000", "80 billion") else ""
            unit = "piece" if pcs == "1" else "pieces"
            tail = f"a {what}" if pcs == "1" else what
            cnt = (f'<p style="margin: 4px 0 0; display: flex; flex-wrap: wrap; align-items: baseline; gap: 0 8px"><b style="font-family: {HEAD}; font-weight: 700; font-size: 34px; line-height: 1.1">{about}{pcs}</b>'
                   f'<span style="font-weight: 500">{unit}{":" if pcs == "1" else ""} {tail}</span></p>')
        b.append(f'''<section style="display: flex; flex-wrap: wrap; align-items: center; gap: 14px 30px; padding: 26px 0; border-top: 2px solid {INK}">
<div style="flex: 1 1 300px; min-width: 0">{pic(n, alt)}</div>
<div style="flex: 1 1 270px; min-width: 0; display: flex; flex-direction: column; gap: 6px">
<div style="display: flex; align-items: center; gap: 12px">{badge(n, how)}<h2 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 32px; line-height: 1.0; text-wrap: balance">{title}</h2></div>
<p style="margin: 0; font-weight: 600; color: {GREY}">{when}. {how}</p>
<p style="margin: 0; text-wrap: pretty">{words}</p>
{cnt}
</div>
</section>''')
    b.append(f'''<section style="border-top: 2px solid {INK}; padding: 32px 0 0; display: flex; flex-direction: column; gap: 14px">
<h2 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: clamp(38px, 9vw, 56px); line-height: 0.98; text-wrap: balance">The biggest jump is still unexplained</h2>
<p style="margin: 0; font-size: 19px; max-width: 34em; text-wrap: pretty">From a loose quark to a copying chain, no step multiplies the pieces by much more than 40. From that chain to a cell, they multiply about 1.6 million times.</p>
<p style="margin: 10px 0 0; font-size: 15px; color: {GREY}; text-wrap: pretty">Not to scale. Times count from the first instant. Pieces are quarks plus electrons.<br>Sources: ESO 2025 (early oxygen). Simons Foundation 2025 (neutron stars). Nanowerk, December 2026 (Bennu). Gianni and others, Science 2026 (45-letter RNA). Scientific American 2026 (oldest fossils).</p>
</section>
</div>
</div>''')
    return page("From a ripple to a cell", 720, h, "\n".join(b))


def sheet_board():
    W, H = 816, 1056
    key = "".join(f'<span style="display: flex; align-items: center; gap: 7px">{badge("", k, 20, 8)}{k}</span>' for k in (M, S, X))
    cells = ""
    for n, title, when, how, words, pcs, what, alt in STEPS:
        count = f'<b style="font-weight: 700; color: {INK}">{pcs} {"piece" if pcs == "1" else "pieces"}</b>' if pcs else ""
        cells += f'''<section style="min-width: 0; border-top: 2px solid {INK}; padding-top: 8px; display: flex; flex-direction: column; gap: 4px">
<div style="display: flex; align-items: center; gap: 7px">{badge(n, how, 27, 16)}<h2 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 20px; line-height: 1; white-space: nowrap">{title}</h2></div>
{pic(n, alt)}
<p style="margin: 0; font-family: {HEAD}; font-weight: 600; font-size: 16px; line-height: 1.2; color: {GREY}; display: flex; justify-content: space-between; gap: 8px"><span>{SHORT[n]}</span>{count}</p>
</section>
'''
    inner = f'''<div style="width: {W}px; height: {H}px; box-sizing: border-box; padding: 40px 40px 0; background: {PAPER}; color: {INK}; font-family: {BODY}; font-size: 15px; line-height: 1.35; display: flex; flex-direction: column; gap: 12px; overflow: hidden">
<header style="display: flex; align-items: flex-end; justify-content: space-between; gap: 28px">
<h1 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 58px; line-height: 0.9; letter-spacing: -0.01em; flex: none; width: 300px">From a ripple to a cell</h1>
<div style="display: flex; flex-direction: column; gap: 8px; width: 400px">
<p style="margin: 0; text-wrap: pretty">Ten billion years and three kinds of part. Pieces count the quarks and electrons in what each step makes.</p>
<div style="display: flex; gap: 18px; font-weight: 600">{part("Up quark", "u", 24)}{part("Down quark", "d", 24)}{part("Electron", "e", 24)}</div>
<div style="display: flex; gap: 18px; font-weight: 600">{key}</div>
</div>
</header>
<section style="border-top: 2px solid {INK}; padding-top: 9px; display: flex; align-items: center; gap: 18px">
<svg viewBox="0 0 420 48" width="420" height="48" role="img" aria-label="A perfectly even grid of all three parts" style="display: block; flex: none">{art.s0(420, 48, 12)}</svg>
<div style="display: flex; flex-direction: column; gap: 3px"><div style="display: flex; align-items: center; gap: 7px">{badge("0", X, 27, 16)}<h2 style="margin: 0; font-family: {HEAD}; font-weight: 700; font-size: 20px; line-height: 1">{ZERO[0]}</h2></div>
<p style="margin: 0; font-family: {HEAD}; font-weight: 600; font-size: 16px; line-height: 1.2; color: {GREY}">Before step 1. Nothing is apart from anything else.</p></div>
</section>
<div style="display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 12px 38px">
{cells}</div>
</div>'''
    return page("From a ripple to a cell, one page", W, H, inner)


if __name__ == "__main__":
    h = int(sys.argv[1]) if len(sys.argv) > 1 else 5200
    os.makedirs(OUT, exist_ok=True)
    open(f"{OUT}/Main.dc.html", "w").write(main_board(h))
    open(f"{OUT}/Sheet.dc.html", "w").write(sheet_board())
    idx = json.load(open(f"{OUT}/canvas.json"))
    idx["boards"]["Main.dc.html"].update({"w": 720, "h": h})
    idx["boards"]["Sheet.dc.html"] = {"x": 800, "y": 0, "w": 816, "h": 1056, "title": "One page, for print or a document"}
    idx["order"] = ["Main.dc.html", "Sheet.dc.html"]
    json.dump(idx, open(f"{OUT}/canvas.json", "w"))
    for n in ("Main", "Sheet"):
        print(n, os.path.getsize(f"{OUT}/{n}.dc.html"))
