# How everything exists

Nicholas Perry ([ORCID 0009-0006-4412-4445](https://orcid.org/0009-0006-4412-4445)) · Council Bluffs, Iowa · started November 2026

A speculative framework that runs from nothing to first life in one chain, and on to the end. It keeps as much as science can currently back up, and every guess is marked as a guess.

**This is a working draft.** Four links have an answer on paper that nobody has tested, and four are still open. [gaps.md](gaps.md) is the list to work from.

![The chain from nothing to the end](figures/chain.svg)

## The short version

1. Everything adds up to one undivided thing. From outside it has a single possible state, and from inside it holds every possibility.
2. A region lets go. The parting makes the forces: light breaks loose and pulls, and dark energy stays put and pushes.
3. Dark energy is the receipt, the part that never separated.
4. Light turns into matter, gravity gathers it, and within about ten billion years simple parts have built a living cell.
5. Black holes take some of it partway back. Space spreads the rest until it's thin, even and dark.
6. It ends patch by patch, when nothing is left within reach of anything else. That's worked out from our own fits, and it assumes the push fades all the way to zero.
7. Ours is one universe among many, and the whole is far older than our 13.8 billion years.

Two proposed additions to the known physics are one push that fades, and three partners for the neutrinos. Three smaller guesses come with them.

## Where to look

| File | What it's for |
| --- | --- |
| [framework.md](framework.md) | The whole framework, with a source or a calculation behind each claim |
| [gaps.md](gaps.md) | What is missing, what would settle it, and what to do next |
| [papers.md](papers.md) | Papers behind each link: what helps and what cuts against it |
| [log.md](log.md) | Where each idea came from, and why some were dropped |
| [HANDOFF.md](HANDOFF.md) | Where things stand today. Start here to pick up the work |
| [AGENTS.md](AGENTS.md) | House rules for anyone, or any AI, working in this repo |
| `check.py` | Checks calculations and compares saved fit results with the text |
| `fits/` | Dark energy and the curve of space, fitted to public data |
| [slope/](slope/README.md) | One field from the bubble to today, with every test it has been through. Start with the [two candidate settings](slope/weak.md), [particle production](slope/fermions.md), [scattering](slope/scatter.md) and [the weak current](slope/dissipation.md) |
| `first-tries/` | The first archived runs of 200 circuits score much like later ones |
| `scan/` | The 281 paper searches, the 14,757 papers they found, and a script that finds new ones |
| `figures/`, `graphic/` | The drawings, and the code that makes them |
| `workings/` | Earlier calculations, kept as they were run |
| `archive/` | The November 2026 write-up this grew out of |

Start with [the framework](framework.md) and [the evidence for and against it](papers.md). The [graphic](graphic/out/) shows the steps from the first ripple to the first cell.

A related note, on what a universe with no light would do, has [its own repo](https://github.com/luckyseoul/universe-without-light).

## Run it

~~~sh
pip install -r requirements.txt
python3 check.py              # a few seconds; exits 1 if any number is off

./fits/get_data.sh            # 285 MB of public distance data
python3 fits/fit.py           # about a minute on two cores; needs gcc
python3 fits/profiles.py      # error bars, and how strong the burst's waves should be; about two minutes
python3 fits/floor.py         # could part of the push be a floor, above or below zero? About ten minutes
python3 fits/neutrinos.py     # how heavy the neutrinos can be if the push only fades; about ten minutes
python3 fits/future.py        # runs the fits forward to the end; a few seconds
python3 fits/stopped.py       # what if the neutrinos hold the push up? About five minutes
python3 figures/draw.py       # redraws the chain and the chart

python3 slope/slope.py        # bubble to today, including the radiation grid. Needs gcc
python3 slope/twist.py        # how much our push should twist light from each distance; a second
# See slope/README.md for the independent checks, 3D heating runs, distance tests and Planck fit.

./first-tries/run.sh          # 2.2 GB of public quantum computer runs, then about two minutes

python3 scan/scan.py --since 2026-12-23    # papers that came out after the last scan
~~~

## Status

Working draft, prepared with AI assistance. Gemini, another AI, [reviewed it](https://share.gemini.google/JklRluBZucRT) on December 24, 2026. Astra 6.3 reviewed it on December 25 and reran some of the fits. No person has reviewed it independently.
