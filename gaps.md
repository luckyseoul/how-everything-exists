# What's still missing

Updated December 23, 2026. This is the list to work from.

- [What would make it worth publishing](#what-would-make-it-worth-publishing)
- [Order of work](#order-of-work)
- [Answers waiting for a test](#answers-waiting-for-a-test): links 1 to 4
- [No answer yet](#no-answer-yet): links 5 to 8
- [The misfit](#the-misfit)
- [The case against](#the-case-against)
- [What to watch](#what-to-watch)

## What would make it worth publishing

The framework as a whole is a map, and most of the results on it belong to other people. One piece could stand as a paper of its own: **a single slope for the push, run from the bubble to today.**

Each half is already in print. [Kallosh and co-authors](https://arxiv.org/abs/2608.19781) have one field that drives the burst and then fades into dark energy. [Chudaykin and co-authors](https://arxiv.org/abs/2607.28445) show what an open bubble needs: a sharp peak in the slope, about 50 e-folds before the burst ends. (One e-fold is one stretch by a factor of 2.7.) The December 2026 scan found no paper that runs both in one model. Renata Kallosh and Andrei Linde are on both papers, and the second lists related work in progress, so check for something new from them first.

The slope has to pass all six of these at once:

| What | Target | Where the target comes from |
| --- | --- | --- |
| Curve of space | 0.0028 ± 0.0012 | `fits/profiles.json` |
| Today's fade | λ = 0.67, give or take 0.2 | `fits/profiles.json` |
| Tilt of the ripples | 0.969 ± 0.004 | [2607.28445](https://arxiv.org/abs/2607.28445) |
| Waves from the burst | Below 0.033. Our fits expect 0.003 to 0.009 | [2612.16093](https://arxiv.org/abs/2612.16093), `check.py` |
| Leftover radiation from the jolt, mostly gravitational waves | ΔN_eff below about 0.3 | [2608.19781](https://arxiv.org/abs/2608.19781) |
| Heat when light takes over | Hot enough to make helium afterward | [2608.19781](https://arxiv.org/abs/2608.19781) |

If no slope passes, the one-push idea is dead, and that is worth knowing too. If one does, it makes a seventh prediction. The field rolls fast just after the bubble forms, which weakens the very largest ripples, and the sky maps to check that against already exist.

The link between today's fade and the burst's waves isn't ours. [Zhumabek, Denissenya and Linder](https://arxiv.org/abs/2306.03154) worked it out in 2023, and their formula gives 0.005 for our fit, next to our own 0.0045.

## Order of work

1. **One slope, start to finish.** Integrate the field through the burst, the jolt, the long wait and today, then score it against the table above.
2. **A third partner with no helper.** Work out what it would have to weigh for the jolt alone to make all the dark matter. There are two leads under link 4, and if either works, the chain needs one guess less.
3. **Better fits.** The fits squeeze the oldest light into three numbers. Rerun them with the full sky maps. That is a job for the lab machine.
4. **Rescan every month.** Run `python3 scan/scan.py --since 2026-12-23 --add`, moving the date up to the last scan each time. Read what matters and update [papers.md](papers.md).

## Answers waiting for a test

### 1. Why it comes apart

- **Have:** stuck energy can't last ([one rule](https://arxiv.org/abs/1909.11063), [one calculation](https://arxiv.org/abs/1701.08776)), and the odds of a closed universe [come out near 1](https://arxiv.org/abs/2602.02682).
- **Missing:** the same result in full gravity. All of it uses simplified models, and [a rival calculation](https://arxiv.org/abs/2509.14327) disagrees with the single starting state.
- **Would settle it:** space curving open at 5 sigma would back the bubble. Space curving closed would end it.
- **Next:** job 1.

### 2. How stuck energy became particles

- **Have:** the Higgs field can do it if it feels the bending of space, [worked through in 2022](https://arxiv.org/abs/2210.05214).
- **Missing:** a reason for the odd slope. Gravity alone can't do the heating, because it leaves [5 to 10 times too much leftover radiation](https://arxiv.org/abs/2608.19781). With the Higgs helping, the total comes to 0.13 to 0.18, inside the limit of 0.3.
- **Would settle it:** a background of very high-pitched gravitational waves, which is [what this kind of jolt leaves behind](https://arxiv.org/abs/1905.06823).
- **Next:** job 1, keeping count of the leftover radiation.

### 3. Why matter won

- **Have:** the jolt can make [enough heavy partners](https://arxiv.org/abs/2605.05304) to tip the scale.
- **Missing:** a sighting. Every sign so far is indirect.
- **Would settle it:** a nuclear decay that shows neutrinos are their own antiparticles, a total weight of 0.059, and the normal ordering confirmed past 5 sigma.
- **Next:** watch. Nothing here needs a calculation nobody else is doing.

### 4. What dark matter is

- **Have:** a light third partner. [The simplest way to make it is ruled out](https://arxiv.org/abs/2210.05214), so it needs an extra helper particle.
- **First lead:** make the third partner heavy instead. [Boyle, Finn and Turok](https://arxiv.org/abs/1803.08928) showed that one symmetry keeps it stable with no helper, and that the lightest neutrino then weighs nothing, which this chain already says. Their weight, 4.8 × 10⁸ GeV, comes from a mirror universe that we dropped, so it has to be worked out again for our jolt.
- **A second lead:** keep it light, but let gravity's own quantum effects make it right after the burst. [Koutroulis and co-authors](https://arxiv.org/abs/2310.15906) find that this works over a wide range of weights, again with no helper.
- **Would settle it:** an X-ray line would point to the light one. [A black hole lighter than the Sun](https://arxiv.org/abs/2603.25795) would point somewhere else entirely.
- **Next:** job 2.

## No answer yet

### 5. Why there are rules

- **Have:** [Müller](https://arxiv.org/abs/1712.01826) starts from a witness alone and finds a world with simple laws. It still takes one rule to get going, about how a witness should bet on what comes next.
- **Missing:** why the undivided state follows quantum rules, or any rules.
- **Would settle it:** no known test.
- **Next:** leave it until there is a new idea.

### 6. Why the receipt is so small

- **Have:** survivor bias [misses by about 500](https://arxiv.org/abs/2411.07301). A near-perfect cancellation [gets the size right](https://arxiv.org/abs/astro-ph/0209274) but [has trouble with the oldest light](https://arxiv.org/abs/2307.13743).
- **Missing:** a reason. In the one-push models the size is [still put in by hand](https://arxiv.org/abs/2608.19781), as a number near 125 picked to match what we see.
- **Would settle it:** a theory that fixes that number.
- **Next:** none yet.

### 7. How chemistry became life

- **Have:** many of the steps, shown one at a time in different labs.
- **Missing:** the whole run in one place, and a wall that grows and splits along with the chain.
- **Would settle it:** one lab run from loose letters to a chain that copies itself and improves. Life somewhere else, with its own start, would say how easy it is.
- **Next:** watch, with `scan.py --link 9`.

### 8. What is inside a black hole

- **Have:** calculations that say [the record leaks back out](https://arxiv.org/abs/2006.06872), and [a cold-atom stand-in](https://arxiv.org/abs/1809.00913) that leaks the right way.
- **Missing:** any view of the inside.
- **Would settle it:** nothing known reaches in. Loud collisions can only test the edge.
- **Next:** watch, with `scan.py --link 7`.

## The misfit

Our fit has space spreading at 67.6 km/s per megaparsec. Measurements close to home come out higher, and [a 2026 review](https://arxiv.org/abs/2606.20434) calls the gap a likely crisis. The fading push makes it slightly worse, because the same data give 68.2 with a constant one.

## The case against

- The fade and the curve are 2 to 3 sigma hints. Physicists usually wait for 5.
- The usual formula, with dark energy growing and then fading, comes out slightly ahead in four of our five fits.
- [A sharper map](https://arxiv.org/abs/2608.31136) brought both hints down to about 2 sigma.
- [One paper](https://arxiv.org/abs/2604.23492) finds the curve disappears in more flexible models.
- [Dark matter and dark energy trading energy](https://arxiv.org/abs/2601.07361) fits as well or better, with no fading leftover at all.
- [The simplest one-push models](https://arxiv.org/abs/2605.00735) are already in trouble.

## What to watch

| When | What | What it could tell us |
| --- | --- | --- |
| 2027 | [DESI's next data release](https://arxiv.org/abs/2607.28918) | Whether the push is fading, and whether space curves |
| June 2027 | [Euclid's full first release](https://arxiv.org/abs/2611.16510) | The same two things, from a separate telescope |
| 2027 to 2035 | [Simons Observatory](https://arxiv.org/abs/2512.15833), at double size | Waves from the burst. Its forecast error is 0.0012, so our best guess of 0.0045 would show at 3 to 4 sigma |
| Now on | [JUNO](https://arxiv.org/abs/2609.37895) and other neutrino experiments | Whether the three weights come in the order this chain needs |
| Now on | LIGO, Virgo and KAGRA | Whether any black hole is lighter than the Sun |
