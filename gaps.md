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

**The [calculation](slope/README.md) has conditional examples.** It assumes a stuck sky, a chosen bump and an efficient way to turn the Higgs energy into heat. All six tests together remain open.

Each half was already in print. [Kallosh and co-authors](https://arxiv.org/abs/2608.19781) have one field that drives the burst and then fades into dark energy, and [Jing and co-authors](https://arxiv.org/abs/2605.00735) followed that kind of slope from the burst to today. [Chudaykin and co-authors](https://arxiv.org/abs/2607.28445) say what an open bubble needs, a sharp peak in the slope, and suggest adding one to a slope like this. The December 2026 scan found no paper that puts it all in one model. Renata Kallosh and Andrei Linde are on both papers, and the second lists related work in progress, so check for something new from them first.

These are the original benchmarks. The first two use distance fits with standard radiation. The other rows use the field with extra radiation.

| What | Target | Where the target comes from | What our slope gives |
| --- | --- | --- | --- |
| Curve of space | 0.0028 ± 0.0012 | `fits/profiles.json` | 0.0028, set by where the bump sits |
| Today's fade | λ = 0.67, give or take 0.2 | `fits/profiles.json` | 0.67, set by the dial |
| Tilt of the ripples | 0.969 ± 0.004 | [2607.28445](https://arxiv.org/abs/2607.28445) | 0.967 |
| Waves from the burst | Below 0.033 | [2612.16093](https://arxiv.org/abs/2612.16093) | 0.0046. The fade's 1 sigma range gives 0.003 to 0.009, and at 2 sigma anything down to 0.002 |
| Leftover radiation from the jolt | ΔN_eff below about 0.3 | [2608.19781](https://arxiv.org/abs/2608.19781) | 10 to 48 at ξ = 2 in four averaging models. About 0.105 in one grid example at ξ = 8, assuming full conversion to heat |
| Heat when light takes over | Hot enough to make helium afterward | [2608.19781](https://arxiv.org/abs/2608.19781) | 2.35 × 10⁷ GeV when visible radiation equals kinetic energy in the run set to ΔN_eff = 0.3 |

The push’s own ripples carry about 53 times the energy of each kind of gravitational wave in the reference run. [Eröncel and co-authors](https://arxiv.org/abs/2501.17226) explain why such ripples can cut the free fall short. A second problem is that the extra radiation changes the distance fit used to set the slope. See the [test with and without Union3](slope/sound.md).

On the longest [sampled wavelength in open space](slope/open_modes.md), power is 1.6% below a simple extrapolation for the narrow bump and 47% below for a much taller and wider one. The old narrow calculation gave an excess. These are waves before the light travelled to us. The [Planck comparison](slope/sky.md) uses the narrow bump on the updated 171.3 GeV background.

In the four-component grid, all nine couplings tested at 172.5 GeV hit the numerical stop. At 171.3 GeV, three met the energy target for the first seed. One of those three failed with a different seed. The [grid notes](slope/lattice.md) report every case. After updating the background with Union3, only ξ = 5 converged at ΔN_eff = 0.1116. The other two hit the stop on the first update.

With a lighter top input of 171.1 GeV and ξ = 8, the [Union3 iteration](slope/sound.md) with four Higgs components gives ΔN_eff = 0.0258, tilt 0.96711, wave ratio 0.00292 and curvature +0.00267. This assumes full conversion to heat and uses a simplified distance fit. These numbers describe one example.

**The 171.3 GeV example fails the next heating test.** In the [scalar test](slope/stability.md), 96 unselected starts finish the early interval. Four of eight selected for stress testing hit the growth stop. With [weak gauge fields and modeled decays](slope/thermal.md) even seed 73 runs out of range before the heat estimate. The [Planck fit](slope/sky.md) assumes efficient heating. The two refitted backgrounds still hit the gauge stop. Even the [uniform gas test](slope/screening.md) with all decay energy going into hypothetical tops delays the stop by only 0.02 in log expansion.

Relative to flat ΛCDM, Planck alone costs 20.97 points in the original example and 3.27 after adjustment. With DESI and Union3 the combined cost falls from +9.88 to −2.17. Most of the gain in the joint comparison comes from Union3. These are local differences in penalized −2 log likelihood. They give no detection of the proposed field.

The link between today's fade and the burst's waves isn't ours. [Zhumabek, Denissenya and Linder](https://arxiv.org/abs/2306.03154) worked it out in 2023, and their formula gives 0.005 for our fit, next to our own 0.0046.

## Order of work

1. **Test the early instability.** Resolve fermion production, plasma screening and the treatment of short wavelengths on the [gauge background](slope/thermal.md). Check whether any surviving energy actually reaches thermal equilibrium before assigning it a temperature or feeding it back into the sky fit.
2. **A third partner with no helper.** Work out what it would have to weigh for the jolt alone to make all the dark matter. There are two leads under link 4, and if either works, the chain needs one guess less.
3. **Try the one-dimension version.** A hidden dimension about a micron wide might take the place of both unseen parts ([a 2026 review](https://arxiv.org/abs/2610.04909)). Fit [its fading push](https://arxiv.org/abs/2507.03090) to our data with the curve left free, and see if it does as well as ours. It would need a new start, because its energy ceiling is about a million times below our burst. The full case for and against is in [log.md](log.md).
4. **Better fits.** The [Planck calculation](slope/sky.md) covers one candidate and a flat comparison. If the heating works, vary the slope and curvature within that calculation and repeat with the other supernova sets. The five old distance fits still use three numbers from the oldest light.
5. **Rescan every month.** Run `python3 scan/scan.py --since 2026-12-23 --add`, moving the date up to the last scan each time. Read what matters and update [papers.md](papers.md).

## Answers waiting for a test

### 1. Why it comes apart

- **Have:** [a metastable state can decay](https://arxiv.org/abs/2205.03140), and [chilled atoms](https://arxiv.org/abs/2305.05225) give a laboratory analogue. [Abdalla and co-authors](https://arxiv.org/abs/2602.02682) compare closed-universe states with the Hartle–Hawking state.
- **What that last calculation leaves open.** A near-unit overlap is a comparison between assumed states. It gives no probability of existence and no trigger for the bubble.
- **What it has to get past:** two proposed rules of quantum gravity. [One](https://arxiv.org/abs/1909.11063) forbids stuck states that last, and [the other](https://arxiv.org/abs/1810.11002) wears them out. For a sky with at least our burst's energy, both run out in under 10⁻²⁴ seconds, so either one would end the fireworks. This page listed them as support until December 24.
- **Missing:** the same result in full gravity. All of it uses simplified models, and [a rival calculation](https://arxiv.org/abs/2509.14327) disagrees with the single starting state.
- **Would settle it:** space curving open at 5 sigma would back the bubble. Space curving closed would end it. Finding any waves from the burst would rule out the first of those rules as it stands, because [it keeps the burst below about 10⁹ GeV](https://arxiv.org/abs/1909.11106).
- **Next:** job 1.

### 2. How stuck energy became particles

- [Higgs heating](https://arxiv.org/abs/2210.05214) is a candidate. On [our slope](slope/README.md), the simple treatment at ξ = 2 leaves far too much extra radiation.
- **A hint from colliders:** energy can knock matching pairs out of empty space. [Brookhaven saw it](https://arxiv.org/abs/2506.05499), and [the LHC didn't](https://arxiv.org/abs/2612.33371).
- With a fixed self-interaction and an averaging approximation, the estimated crossing of ΔN_eff = 0.3 is at ξ = 5.8 in the reference case. The four estimates range from 4.8 to 7.8. The three-dimensional grid gives different answers.
- [Higgs stability](https://arxiv.org/abs/2402.06000) depends on the masses, the high-energy interaction and the expansion history. Our grid reaches its stop at a top input of 172.5 GeV. [Direct reconstruction](https://arxiv.org/abs/2402.08713) and [a pole mass fit](https://arxiv.org/abs/1904.05237) use different definitions.
- **Missing:** a reason for the odd slope.
- [High-frequency gravitational waves](https://arxiv.org/abs/1905.06823) could test such a jolt. Other sources can also make them.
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

- **Have:** half an answer, from Nick: the rules are a response. A rule says what one thing does to another, so with nothing apart there is nothing for it to say. [The calculation behind the single state](https://arxiv.org/abs/2501.02359) uses quantum rules to model what an observer inside would see. It assumes the rules we want to explain.
- **What it buys:** a way to ask about the first mover without an earlier time. No rule is proposed outside. That alone does not imply separation. It also fixes a contradiction. The framework said that not even a rule keeps the nothing empty, and then, in the list of gaps, that the undivided state already follows quantum rules.
- **What it has to get past.** [Light from a gas cloud](https://arxiv.org/abs/2112.05819) that crossed it over 8 billion years ago constrains changes in electromagnetism. In [Google’s data](https://zenodo.org/records/4458289), the [first ten archived rows](first-tries/README.md) across 200 circuits scored 0.98 ± 0.12 relative to the later reference. Of 49,900 later blocks, 42.9% scored at or below that. The spread describes the later blocks. A test against random bits would need their own distribution.
- **Missing:** why the same push gets the same odds the second time. Also why one outcome turns up and not another, which [records alone may not explain](https://arxiv.org/abs/0906.0315). [Müller](https://arxiv.org/abs/1712.01826) starts from a witness alone and finds a world with simple laws, but it takes one rule about how a witness should bet on what comes next. [Smolin](https://arxiv.org/abs/1205.3707) needs one too: do what was done before.
- **Would settle it:** the same test on states that are known to be on their very first try. Google may have run some of these in practice first. It would also take a version of the idea that says how many tries it needs.
- **Next:** watch for a run that logs every try from the start. Otherwise leave it until there is a new idea.

### 6. Why the receipt is so small

- **Have:** half an answer. The 10¹²⁰ to 10¹²⁴ comes from counting the jitter of empty space, and by our own rule that shouldn't count. Forces come from things being set apart, and the floor has nothing to be apart from. [Volovik](https://arxiv.org/abs/gr-qc/0604062) and [Maggiore](https://arxiv.org/abs/1004.1782) got to much the same rule by other roads, and light's speed follows it too, [on paper](https://arxiv.org/abs/hep-th/9408016).
- **What it buys:** one hidden guess less. In [the one-push models](https://arxiv.org/abs/2608.19781) the floor can sit above zero, at zero or below, and our fit had quietly put it at zero. The rule gives a reason.
- **What it has to get past:** [jitter inside atoms has weight](https://arxiv.org/abs/hep-th/0603249). An atom disturbs the jitter around it, so the rule allows that, but nobody has weighed a disturbance on its own yet. [The Archimedes project](https://arxiv.org/abs/1511.00609) means to.
- **What Volovik's liquids say:** some of it helps and some doesn't. The floor dropped by [about 10⁵⁵ times today's push](https://arxiv.org/abs/1205.3365) when the Higgs field settled. In [his liquids](https://arxiv.org/abs/gr-qc/0604062) the push goes back to zero after a drop like that, which is what we need. They also stop pushing once they settle into a stuck state, and our stuck sky has to keep pushing. Ours can say a stuck state still has a lower one to be apart from, but that is our reading and not his.
- **What the data say:** very little. `fits/floor.py` leaves the floor free for every supernova set. A floor anywhere from far below zero to 75% of today's push fits about as well as none. A push that is all floor does worse, by about 2 sigma with our main set and by 0.3 to 3 with the others.
- **What rides on it:** the ending. With the floor at zero, `fits/future.py` has space growing forever. Below zero, everything falls back together. The earliest optimum in the scan gives 37 billion years. On the deepest floor a rise of 4 in χ² allows about 25 billion. Both depend on the scan. This page said 50 at the soonest until Astra found the supernova set that broke it. [A 2025 model](https://arxiv.org/abs/2506.24011) with a different slope gets about 20 billion.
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

- Our [171.3 GeV candidate](slope/thermal.md) loses its heat estimate when the weak fields are included. Adjusting the cosmology helps the sky fit and leaves that failure in place.

- The fade and the curve are 2 to 3 sigma hints. Physicists usually wait for 5.
- The usual formula, with dark energy growing and then fading, comes out slightly ahead in four of our five fits.
- [A sharper map](https://arxiv.org/abs/2608.31136) brought both hints down to about 2 sigma.
- [One paper](https://arxiv.org/abs/2604.23492) finds the curve disappears in more flexible models.
- [Dark matter and dark energy trading energy](https://arxiv.org/abs/2601.07361) fits as well or better, with no fading leftover at all.
- [The simplest one-push models](https://arxiv.org/abs/2605.00735) are already in trouble.
- [Jitter inside atoms has weight](https://arxiv.org/abs/hep-th/0603249). Leaving it out of empty space is a guess until someone tests it.
- Two proposed rules of quantum gravity forbid a stuck sky that lasts. They're under gap 1.
- A push that only fades [makes the neutrinos' weight harder to fit](https://arxiv.org/abs/2407.18047). In `fits/neutrinos.py` the signed-mass diagnostic puts the lab minimum 2.7 sigma off in flat space and 1.6 with the curve, so if the curve goes away, this gets worse. Those fits use distances alone. With constant dark energy they give 1.9 and nothing, where [fuller data](https://arxiv.org/abs/2603.13208) give 2.6 and 1.2, so those results should be kept separate. The reference allows negative mass and the sound horizon table uses a fixed mass.
- Volovik's liquids, which back our rule about the floor, don't let a stuck sky push. That's under gap 6.
- The reference grid run needs efficient conversion to heat. Raising the top mass can drive the field out of the tested range. Extra radiation can also weaken the case for open space.

## What to watch

| When | What | What it could tell us |
| --- | --- | --- |
| 2027 | [DESI's next data release](https://arxiv.org/abs/2607.28918) | Whether the push is fading, and whether space curves |
| June 2027 | [Euclid's full first release](https://arxiv.org/abs/2611.16510) | The same two things, from a separate telescope |
| 2027 to 2035 | [Simons Observatory](https://arxiv.org/abs/2512.15833), at double size | Waves from the burst. Its forecast error is 0.0012, so the original example of 0.0046 would show at 3 to 4 sigma. Finding them would also rule out one of the two rules that forbid the dark sky |
| Now on | [JUNO](https://arxiv.org/abs/2609.37895) and other neutrino experiments | Whether the three weights come in the order this chain needs |
| Now on | The LHC | Better Higgs and top masses narrow the stability test. The current model gives no sharp top mass cutoff. |
| Now on | LIGO, Virgo and KAGRA | Whether any black hole is lighter than the Sun |
| Now on | [X-ray and laser labs](https://arxiv.org/abs/2611.04531) | Whether strong fields make empty space act on light, as they should around a magnetar |
| No date yet | [Sound in chilled atoms](https://arxiv.org/abs/2609.14155) | Whether clearing out some of the jitter speeds things up. In atoms the effect should be about 10²⁸ times bigger than with light |
