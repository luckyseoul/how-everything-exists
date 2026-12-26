# One slope, from the bubble to today

**It works, with one condition.** A single field on a single slope can sit in a stuck sky, tunnel out as a bubble, drive the first burst, fill the bubble with light and heat, and then fade into today's dark energy. It passes all six targets in [gaps.md](../gaps.md), but only if the Higgs field feels the bending of space more than twice as strongly as the published recipe has it.

## The slope

It's the "Exp II" slope of [Kallosh and co-authors](https://arxiv.org/abs/2608.19781), whose floor sits at zero, with a narrow bump added near the top. The bump is [Andrei Linde's trick](https://arxiv.org/abs/hep-ph/9807493) from 1998 for getting a bubble out of a one-field slope, and [Chudaykin and co-authors](https://arxiv.org/abs/2607.28445) suggested adding one to a slope like this. [Jing and co-authors](https://arxiv.org/abs/2605.00735) had already followed this kind of slope from the burst to today. As far as our search found, nobody had put the bubble on as well.

Four things are matched to the data and not predicted: how strong the ripples are (the slope's height), how strong the push is today (how far it drops), how fast it fades (the dial), and how much space curves (where the bump sits). The rest comes out.

## What comes out

| What | Target | This slope |
| --- | --- | --- |
| Curve of space | 0.0028 ± 0.0012 | 0.0028, by placing the bump |
| Today's fade | λ = 0.67, give or take 0.2 | 0.67, by setting the dial. Today's w comes out at -0.932, the same as in the fits |
| Tilt of the ripples | 0.969 ± 0.004 | 0.967 |
| Waves from the burst | Below 0.033 | 0.0046, and 0.0031 to 0.0090 over the 1 sigma range of the fade |
| Leftover radiation, ΔN_eff | Below about 0.3 | 8 to 37 with the published heating. Below 0.3 only with stronger heating |
| Heat when light takes over | Hot enough to make helium | 2 × 10⁷ GeV |

## What the run taught us

- **The push's own ripples are the trouble.** The jolt shakes them loose along with gravitational waves, and per kind they come out about 50 times stronger. They froze in while the slope was gentle, and they grow as it steepens. They never turn into light, so they count as leftover radiation. The published estimate took them to be no stronger than gravitational waves. [Eröncel and co-authors](https://arxiv.org/abs/2501.17226) found the same excess for any free fall of this kind in 2025.
- **How strong the heating has to be.** The Higgs field has to feel the bending of space at ξ = 5.5 or more, where the published recipe uses about 2. The answer runs from 4.5 to 7.3, depending on how strongly the Higgs field acts on itself at that energy and on whether one or all four of its parts are counted.
- **The bump can be small.** One 1% high and 0.02 Planck masses wide is enough for a bubble. The leak through it is so slow that the sky outside grows far faster than bubbles can fill it.
- **It has to be compact.** Linde's own shape has long skirts, and they push the tilt to 0.978, more than 2 sigma off.
- **The largest ripples say how wide it is.** With the narrow bump they change by less than 2%. With one ten times taller and five times wider, the very largest come out 45% weaker.

## What it can't say

- **Why the slope has this shape.** It's put in by hand.
- **How good the heating number is.** The Higgs field is treated with an averaging shortcut (Hartree). It gives the published answers to within about a factor of two for the published setup. [Lattice runs](https://arxiv.org/abs/2307.03774) seem to give a few times more heat at stronger couplings, so 5.5 may be on the high side.
- **Whether the Higgs field survives it.** Shaken this hard it would tip over for good, unless the top quark weighs less than about 171.5 GeV ([Laverda and Rubio](https://arxiv.org/abs/2402.06000)).
- **The exact size of the largest ripples.** The curve of space is in the background here but not in the ripples themselves. That should matter by less than about 1% for anything we can see.

## Checks

- The quanta were redone one at a time with a different solver and a different variable. They agree to within 1%.
- For a sudden stop, the solver gives the textbook answer to within 0.3%.
- Far down the slope the field sees a plain exponential, so the last stretch is the same as in `fits/`. Today's w agrees to five digits.

## Run it

~~~sh
python3 slope/slope.py        # about six minutes; needs gcc. Writes slope.json
~~~
