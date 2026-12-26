# What's still missing

Updated December 25, 2026. This is the list to work from.

- [What would make it worth publishing](#what-would-make-it-worth-publishing)
- [Order of work](#order-of-work)
- [Answers waiting for a test](#answers-waiting-for-a-test): links 1 to 4
- [No answer yet](#no-answer-yet): links 5 to 8
- [The misfit](#the-misfit)
- [The case against](#the-case-against)
- [What to watch](#what-to-watch)

## What would make it worth publishing

The framework as a whole is a map, and most of the results on it belong to other people. One piece could stand as a paper of its own: **a single slope for the push, run from the bubble to today.**

**A first version ran on December 25, 2026.** It's in [slope/](slope/README.md), and it passes with one condition.

Each half was already in print. [Kallosh and co-authors](https://arxiv.org/abs/2608.19781) have one field that drives the burst and then fades into dark energy, and [Jing and co-authors](https://arxiv.org/abs/2605.00735) followed that kind of slope from the burst to today. [Chudaykin and co-authors](https://arxiv.org/abs/2607.28445) say what an open bubble needs, a sharp peak in the slope, and suggest adding one to a slope like this. The December 2026 scan found no paper that puts it all in one model. Renata Kallosh and Andrei Linde are on both papers, and the second lists related work in progress, so check for something new from them first.

The slope has to pass all six of these at once:

| What | Target | Where the target comes from | What our slope gives |
| --- | --- | --- | --- |
| Curve of space | 0.0028 ± 0.0012 | `fits/profiles.json` | 0.0028, set by where the bump sits |
| Today's fade | λ = 0.67, give or take 0.2 | `fits/profiles.json` | 0.67, set by the dial |
| Tilt of the ripples | 0.969 ± 0.004 | [2607.28445](https://arxiv.org/abs/2607.28445) | 0.967 |
| Waves from the burst | Below 0.033 | [2612.16093](https://arxiv.org/abs/2612.16093) | 0.0046. The fade's 1 sigma range gives 0.003 to 0.009, and at 2 sigma anything down to 0.002 |
| Leftover radiation from the jolt | ΔN_eff below about 0.3 | [2608.19781](https://arxiv.org/abs/2608.19781) | 8 to 37 with the published heating. Below 0.3 if the Higgs field feels the bending of space at ξ of about 5.5 or more, against the published 2 |
| Heat when light takes over | Hot enough to make helium afterward | [2608.19781](https://arxiv.org/abs/2608.19781) | 2 × 10⁷ GeV, billions of times more than it takes |

The leftover radiation is the tight one. The jolt shakes loose the push's own ripples, and they come out about 50 times stronger per kind than gravitational waves. The published estimate had them no stronger. [Eröncel and co-authors](https://arxiv.org/abs/2501.17226) found the same excess in 2025, for any free fall like this one. The heating can go up, but [a Higgs field shaken that hard](https://arxiv.org/abs/2402.06000) tips over for good unless the top quark weighs less than about 171.5 GeV.

We also expected a seventh prediction, that the very largest ripples come out weaker. That depends on the bump. With a narrow one they change by less than 2%. With one ten times taller and five times wider, the largest are 45% weaker, so sky maps that already exist can limit its width.

What it still needs to be a paper: the heating done on a lattice, the largest ripples worked out in curved space, and one fit of everything to the full sky maps.

The link between today's fade and the burst's waves isn't ours. [Zhumabek, Denissenya and Linder](https://arxiv.org/abs/2306.03154) worked it out in 2023, and their formula gives 0.005 for our fit, next to our own 0.0046.

## Order of work

1. **Firm up the slope.** The first version is in [slope/](slope/README.md). Its weakest number is the heating, which uses an averaging shortcut. Redo that on a lattice, with the Higgs field's self-coupling changing with energy the way it should. Then work out the largest ripples in curved space, and fit the bump and the dial to the full sky maps together.
2. **A third partner with no helper.** Work out what it would have to weigh for the jolt alone to make all the dark matter. There are two leads under link 4, and if either works, the chain needs one guess less.
3. **Try the one-dimension version.** A hidden dimension about a micron wide might take the place of both unseen parts ([a 2026 review](https://arxiv.org/abs/2610.04909)). Fit [its fading push](https://arxiv.org/abs/2507.03090) to our data with the curve left free, and see if it does as well as ours. It would need a new start, because its energy ceiling is about a million times below our burst. The full case for and against is in [log.md](log.md).
4. **Better fits.** The fits squeeze the oldest light into three numbers. Rerun them with the full sky maps. That is a job for the lab machine.
5. **Rescan every month.** Run `python3 scan/scan.py --since 2026-12-23 --add`, moving the date up to the last scan each time. Read what matters and update [papers.md](papers.md).

## Answers waiting for a test

### 1. Why it comes apart

- **Have:** a stuck state leaks away [by ordinary quantum physics](https://arxiv.org/abs/2205.03140), and [chilled atoms do it in the lab](https://arxiv.org/abs/2305.05225). On paper, [nothing and any closed universe](https://arxiv.org/abs/2602.02682) are almost the same state, so nothing has to push.
- **What that last one can't say:** how likely a universe is. This page had it as odds near 1 until December 25. The authors say no useful predictions come out of it, because every universe is equally close to nothing, and that it clashes with basic quantum experiments until the recipe is changed.
- **What it has to get past:** two proposed rules of quantum gravity. [One](https://arxiv.org/abs/1909.11063) forbids stuck states that last, and [the other](https://arxiv.org/abs/1810.11002) wears them out. For a sky with at least our burst's energy, both run out in under 10⁻²⁴ seconds, so either one would end the fireworks. This page listed them as support until December 24.
- **Missing:** the same result in full gravity. All of it uses simplified models, and [a rival calculation](https://arxiv.org/abs/2509.14327) disagrees with the single starting state.
- **Would settle it:** space curving open at 5 sigma would back the bubble. Space curving closed would end it. Finding any waves from the burst would rule out the first of those rules as it stands, because [it keeps the burst below about 10⁹ GeV](https://arxiv.org/abs/1909.11106).
- **Next:** job 1.

### 2. How stuck energy became particles

- **Have:** the Higgs field can do it if it feels the bending of space, [worked through in 2022](https://arxiv.org/abs/2210.05214). On [our own slope](slope/README.md) it does, with stronger heating than that.
- **A hint from colliders:** energy can knock matching pairs out of empty space. [Brookhaven saw it](https://arxiv.org/abs/2506.05499), and [the LHC didn't](https://arxiv.org/abs/2612.33371).
- **What it has to get past:** leftover radiation. [The published count](https://arxiv.org/abs/2608.19781) was 0.13 to 0.18, inside the limit of 0.3. On the real slope it's 8 to 37 with the same heating, because the push's own ripples are far stronger than that count assumed. The Higgs field has to feel the bending of space at ξ of about 5.5 or more. Depending on how it's counted, that's anywhere from 4.5 to 7.3.
- **The catch:** [shaken that hard, the Higgs field could tip over for good](https://arxiv.org/abs/2402.06000). It takes a top quark lighter than about 171.5 GeV to prevent that. Direct measurements give [172.5 ± 0.3](https://arxiv.org/abs/2402.08713), and a less direct method gives [170.5 ± 0.8](https://arxiv.org/abs/1904.05237).
- **Missing:** a reason for the odd slope.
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

### 5. Why the rules hold

- **Have:** half an answer, from Nick: the rules are a response. A rule says what one thing does to another, so with nothing apart there is nothing for it to say. [The calculation behind the single state](https://arxiv.org/abs/2501.02359) agrees on paper. Quantum rules only have something to work on once there is a witness inside, and they are only as sharp as the witness is big.
- **What it buys:** the last of the first mover. Staying undivided would take a rule, and from outside there isn't one. It also fixes a contradiction. The framework said that not even a rule keeps the nothing empty, and then, in the list of gaps, that the undivided state already follows quantum rules.
- **What it has to get past:** the rules don't look made up as they go. [Light that crossed a gas cloud over 8 billion years ago](https://arxiv.org/abs/2112.05819) shows electromagnetism at the same strength, to a few parts in a million, so any settling was done long before that. Brand-new states don't show it either. Google's quantum computer [made about a thousand in 2019](https://zenodo.org/records/4458289) and kept every try in order. We checked 200, and [the first ten tries](first-tries/README.md) matched the rules 0.98 ± 0.12 times as well as the rest did, about 8 sigma from random. That rules out ten random tries. It doesn't rule out Smolin, who doesn't say how many tries a law needs, and allows for parts with a past. These states were built from gates that had been run many times before.
- **Missing:** why the same push gets the same odds the second time. Also why one outcome turns up and not another, which [records alone may not explain](https://arxiv.org/abs/0906.0315). [Müller](https://arxiv.org/abs/1712.01826) starts from a witness alone and finds a world with simple laws, but it takes one rule about how a witness should bet on what comes next. [Smolin](https://arxiv.org/abs/1205.3707) needs one too: do what was done before.
- **Would settle it:** the same test on states that are known to be on their very first try. Google may have run some of these in practice first. It would also take a version of the idea that says how many tries it needs.
- **Next:** watch for a run that logs every try from the start. Otherwise leave it until there is a new idea.

### 6. Why the receipt is so small

- **Have:** half an answer. The 10¹²⁰ to 10¹²⁴ comes from counting the jitter of empty space, and by our own rule that shouldn't count. Forces come from things being set apart, and the floor has nothing to be apart from. [Volovik](https://arxiv.org/abs/gr-qc/0604062) and [Maggiore](https://arxiv.org/abs/1004.1782) got to much the same rule by other roads, and light's speed follows it too, [on paper](https://arxiv.org/abs/hep-th/9408016).
- **What it buys:** one hidden guess less. In [the one-push models](https://arxiv.org/abs/2608.19781) the floor can sit above zero, at zero or below, and our fit had quietly put it at zero. The rule gives a reason.
- **What it has to get past:** [jitter inside atoms has weight](https://arxiv.org/abs/hep-th/0603249). An atom disturbs the jitter around it, so the rule allows that, but nobody has weighed a disturbance on its own yet. [The Archimedes project](https://arxiv.org/abs/1511.00609) means to.
- **What Volovik's liquids say:** some of it helps and some doesn't. The floor dropped by [about 10⁵⁵ times today's push](https://arxiv.org/abs/1205.3365) when the Higgs field settled. In [his liquids](https://arxiv.org/abs/gr-qc/0604062) the push goes back to zero after a drop like that, which is what we need. They also stop pushing once they settle into a stuck state, and our stuck sky has to keep pushing. Ours can say a stuck state still has a lower one to be apart from, but that is our reading and not his.
- **What the data say:** very little. `fits/floor.py` leaves the floor free for every supernova set. A floor anywhere from far below zero to 75% of today's push fits about as well as none. A push that is all floor does worse, by about 2 sigma with our main set and by 0.3 to 3 with the others.
- **What rides on it:** the ending. With the floor at zero, `fits/future.py` has space growing forever. Below zero, everything falls back together. The best fits have that in 37 billion years at the soonest, and at 2 sigma the data allow it in about 25 billion. This page said 50 at the soonest until Astra found the supernova set that broke it. [A 2025 model](https://arxiv.org/abs/2506.24011) with a different slope gets about 20 billion.
- **Missing:** the size of what's left. Survivor bias [misses by about 500](https://arxiv.org/abs/2411.07301). A near-perfect cancellation [gets the size right](https://arxiv.org/abs/astro-ph/0209274) but [has trouble with the oldest light](https://arxiv.org/abs/2307.13743). In the one-push models it is [still put in by hand](https://arxiv.org/abs/2608.19781), as a number near 125 picked to match what we see.
- **A lead:** let age set it. A push that had fallen steadily since the start, as one over time squared, would now be a little over ten times what we see, with nothing put in by hand ([Klinkhamer and Volovik](https://arxiv.org/abs/1102.3152)). [Maggiore's count](https://arxiv.org/abs/1004.1782) leaves a remainder that falls the same way. The catch is that ours has barely moved in the last 12 billion years. Something stopped the fall early, and nobody knows what.
- **An oddity to settle:** in [a cold-atom model](https://arxiv.org/abs/1103.4841) the stand-in for dark energy comes from the atoms knocked out of the shared state. Ours comes from the part that stayed.
- **Would settle it:** a slope that reaches today's size on its own.
- **Next:** once job 1 has a slope that works, give it a stretch that falls along with everything else, and see where it stops.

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
- [Jitter inside atoms has weight](https://arxiv.org/abs/hep-th/0603249). Leaving it out of empty space is a guess until someone tests it.
- Two proposed rules of quantum gravity forbid a stuck sky that lasts. They're under gap 1.
- A push that only fades [makes the neutrinos' weight harder to fit](https://arxiv.org/abs/2407.18047). In `fits/neutrinos.py` the lab's lowest weight sits 2.7 sigma off in flat space and 1.6 with the curve, so if the curve goes away, this gets worse. Those fits use distances alone. With constant dark energy they give 1.9 and nothing, where [fuller data](https://arxiv.org/abs/2603.13208) give 2.6 and 1.2, so the real gaps are probably wider.
- Volovik's liquids, which back our rule about the floor, don't let a stuck sky push. That's under gap 6.
- Our one slope only works with strong heating and a light top quark. That's under gap 2.

## What to watch

| When | What | What it could tell us |
| --- | --- | --- |
| 2027 | [DESI's next data release](https://arxiv.org/abs/2607.28918) | Whether the push is fading, and whether space curves |
| June 2027 | [Euclid's full first release](https://arxiv.org/abs/2611.16510) | The same two things, from a separate telescope |
| 2027 to 2035 | [Simons Observatory](https://arxiv.org/abs/2512.15833), at double size | Waves from the burst. Its forecast error is 0.0012, so our best guess of 0.0046 would show at 3 to 4 sigma. Finding them would also rule out one of the two rules that forbid the dark sky |
| Now on | [JUNO](https://arxiv.org/abs/2609.37895) and other neutrino experiments | Whether the three weights come in the order this chain needs |
| Now on | The LHC | How much the top quark weighs. If it's firmly above about 171.5 GeV, the Higgs field can't have done the heating on our slope |
| Now on | LIGO, Virgo and KAGRA | Whether any black hole is lighter than the Sun |
| Now on | [X-ray and laser labs](https://arxiv.org/abs/2611.04531) | Whether strong fields make empty space act on light, as they should around a magnetar |
| No date yet | [Sound in chilled atoms](https://arxiv.org/abs/2609.14155) | Whether clearing out some of the jitter speeds things up. In atoms the effect should be about 10²⁸ times bigger than with light |
