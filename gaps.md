# What's still missing

Updated December 31, 2026. This is the list to work from.

- [What would make it worth publishing](#what-would-make-it-worth-publishing)
- [Order of work](#order-of-work)
- [Answers waiting for a test](#answers-waiting-for-a-test): links 1 to 4
- [No answer yet](#no-answer-yet): links 5 to 8
- [The misfit](#the-misfit)
- [The case against](#the-case-against)
- [What to watch](#what-to-watch)

## What would make it worth publishing

The framework as a whole is a map, and most of the results on it belong to other people. One piece could stand as a paper of its own: **a single slope for the push, run from the bubble to today.**

**One [calculation](slope/README.md) meets all six targets below if the energy turns into heat.** It assumes a stuck sky to start from and a bump shaped to fit. The field makes particles. They have yet to show the energy distribution of a hot gas. And the top quark has to weigh about 171.3 GeV or less.

Each half was already in print. [Kallosh and co-authors](https://arxiv.org/abs/2608.19781) have one field that drives the burst and then fades into dark energy, and [Jing and co-authors](https://arxiv.org/abs/2605.00735) followed that kind of slope from the burst to today. [Chudaykin and co-authors](https://arxiv.org/abs/2607.28445) say what an open bubble needs, a sharp peak in the slope, and suggest adding one to a slope like this. The December 2026 scan found no paper that puts it all in one model. Renata Kallosh and Andrei Linde are on both papers, and the second lists related work in progress, so check for something new from them first.

The last column assumes full conversion to heat. It gives the two histories we ran until the energy and distances agreed, with the weak force in and the Union3 supernovae ([slope/weak.md](slope/weak.md)). The first number is for ξ = 4.5 and the second for ξ = 4, where ξ is how strongly the Higgs field feels the bending of space.

| What | Target | Where the target comes from | What our slope gives |
| --- | --- | --- | --- |
| Curve of space | 0.0028 ± 0.0012 | `fits/profiles.json` | 0.0027 and 0.0024, set by where the bump sits |
| Today's fade | λ = 0.67, give or take 0.2 | `fits/profiles.json` | 0.86 and 0.88, set by the dial. Union3 wants a faster fade than our main set does |
| Tilt of the ripples | 0.969 ± 0.004 | [2607.28445](https://arxiv.org/abs/2607.28445) | 0.967 for both |
| Waves from the burst | Below 0.033 | [2612.16093](https://arxiv.org/abs/2612.16093) | 0.0029 and 0.0027. Our main set gives 0.0046, with a 1 sigma range of 0.003 to 0.009 |
| Leftover radiation from the jolt | ΔN_eff below about 0.3 | [2608.19781](https://arxiv.org/abs/2608.19781) | 0.080 and 0.184, if all the energy turns into heat |
| Heat when light takes over | Hot enough to make helium afterward | [2608.19781](https://arxiv.org/abs/2608.19781) | 7.4 and 4.0 × 10⁷ GeV |

**The heat.** The push’s own ripples carry about 53 times the energy of each kind of gravitational wave, and [Eröncel and co-authors](https://arxiv.org/abs/2501.17226) explain why such ripples can cut the free fall short. Drowning them out takes [27% more heat](slope/README.md#why-the-heating-requirement-changed) than our first estimate said. That was our mistake, and Codex caught it.

**The weak force matters.** Without it the Higgs field looked safe at ξ = 5 with a top quark of 171.3 GeV. [Four starting patterns](slope/stability.md) broke that, and [adding the weak force](slope/thermal.md) broke it from the three starts tried on the original large grid. At ξ = 4 and 4.5 the field [stays put with the weak force in](slope/weak.md), from those four starts and three others, and still holds enough energy. At a top mass of 171.35 GeV none of the settings tested passed both checks. The [earlier scans](slope/lattice.md) leave the weak force out.

**The full sky.** We scored the two original histories using the [Planck likelihoods](slope/sky.md) without retuning them. With the galaxy distances and Union3 added, they come out 2.9 points better and 1.6 points worse than the best flat universe with a constant push. On Planck alone they're 7.3 and 12.3 points worse. That's a pass and nothing more. An [earlier version](slope/sound.md#correction-the-skys-numbers-have-to-move-too) missed Planck by 21 points, because its distance fit held the sky's matter still while adding radiation.

**The largest ripples.** On the longest [sampled wavelength in open space](slope/open_modes.md), power is 1.6% below a simple extrapolation for the narrow bump and 47% below for a much taller and wider one.

The link between today's fade and the burst's waves isn't ours. [Zhumabek, Denissenya and Linder](https://arxiv.org/abs/2306.03154) worked it out in 2023, and their formula gives 0.005 for our fit, next to our own 0.0046.

## Order of work

1. **Follow the particles into a hot gas.** The [current calculation](slope/dissipation.md) breaks down before the gas calculation starts. Follow the direction, energy and local weak charge of the particles while the fields move. Check the local charge constraint, count energy once, and refine the short waves. Then test how often large patches run away and redo the top quark limit with the full running of the forces.
2. **A third partner with no helper.** Work out what it would have to weigh for the jolt alone to make all the dark matter. There are two leads under link 4, and if either works, the chain needs one guess less.
3. **Try the one-dimension version.** A hidden dimension about a micron wide might take the place of both unseen parts ([a 2026 review](https://arxiv.org/abs/2610.04909)). Fit [its fading push](https://arxiv.org/abs/2507.03090) to our data with the curve left free, and see if it does as well as ours. It would need a new start, because its energy ceiling is about a million times below our burst. The full case for and against is in [log.md](log.md).
4. **Better fits.** The full Planck maps have scored a few finished histories, and nothing has been fitted to them with the slope and the curve left free. Do that, and repeat it with the other supernova sets. The push held up by neutrinos, under gap 6, has only been fitted to distances. The five old distance fits still use three numbers from the oldest light.
5. **Rescan every month.** Run `python3 scan/scan.py --since 2026-12-23 --add`, moving the date up to the last scan each time. Read what matters and update [papers.md](papers.md).

## Answers waiting for a test

### 1. Why it comes apart

- **Have:** [a stuck state leaks](https://arxiv.org/abs/2205.03140), and [chilled atoms](https://arxiv.org/abs/2305.05225) do it in the lab. [Abdalla and co-authors](https://arxiv.org/abs/2602.02682) find that math's version of starting from nothing is almost exactly the same state as each simple closed universe.
- **What that last calculation leaves open.** It takes quantum rules as given. It gives no odds for existence and nothing that sets off the bubble.
- **What it has to get past:** two proposed rules of quantum gravity. [One](https://arxiv.org/abs/1909.11063) forbids stuck states that last, and [the other](https://arxiv.org/abs/1810.11002) wears them out. For a sky with at least our burst's energy, both run out in under 10⁻²⁴ seconds, so either one would end the fireworks. This page listed them as support until December 24.
- **Missing:** the same result in full gravity. All of it uses simplified models, and [a rival calculation](https://arxiv.org/abs/2509.14327) disagrees with the single starting state.
- **Would settle it:** space curving open at 5 sigma would back the bubble. Space curving closed would end it. Finding any waves from the burst would rule out the first of those rules as it stands, because [it keeps the burst below about 10⁹ GeV](https://arxiv.org/abs/1909.11106).
- **Next:** job 1.

### 2. How stuck energy became particles

- [Higgs heating](https://arxiv.org/abs/2210.05214) is a candidate. On [our slope](slope/README.md), the simple treatment at ξ = 2 leaves far too much extra radiation.
- **A hint from colliders:** energy can knock matching pairs out of empty space. [Brookhaven saw it](https://arxiv.org/abs/2506.05499), and [the LHC didn't](https://arxiv.org/abs/2612.33371).
- With the weak force in, [ξ = 4 and 4.5](slope/weak.md) passed the original tests at 171.3 GeV. At 171.35 none passed. An averaging shortcut without the weak force had put the least ξ between 4.8 and 7.8.
- **What it has to get past:** the top quark. [The direct measurement](https://arxiv.org/abs/2402.08713) is 172.5 ± 0.3 GeV, and [a less direct one](https://arxiv.org/abs/1904.05237) is 170.5 ± 0.8. The limit itself is [good to about 0.4](https://arxiv.org/abs/1307.3536), so the direct number sits about 2 sigma past it. The two methods don't measure quite the same thing.
- The [particle calculations](slope/fermions.md) find quarks, but the late energy depends on how fine the grid is. Screening leaves both [deliberately amplified patches](slope/rare.md) unstable in these tests.
- At ξ = 4.5 a [gas with collisions](slope/scatter.md) reaches 94.9% in one case. Tightening the cuts on Higgs scattering leaves 81.9%. Delaying the switch from fields to particles can also cost us the margin. The gas can settle at a common temperature with too little energy in it.
- **A problem with the current.** The [calculated hard collisions](slope/dissipation.md) can drain a small current quickly. The [actual grid](slope/current_limits.md) asks more of the light particles than they can carry. This already happens in some places at the earlier switch. We cannot count the discrepancy as heat.
- **Missing.** We need the share that eventually joins the hot gas. On the original two histories, more than 93% of the energy has to make it at ξ = 4.5, and more than 96% at ξ = 4, if the rest stays as unseen radiation.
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
- **What it has to get past:** [one odd hit](https://arxiv.org/abs/2609.02823) in LZ's tank of xenon in June 2023, at 2.6 sigma. Our light third partner would hit tens of trillions of times too softly to do that, and neither of its stand-ins would show up there either. An ordinary hit that hard takes something at least about 70 times as heavy as a proton. If it's confirmed, this link is wrong. The rest of the chain would stand, because the jolt is hot enough to make a particle like that the ordinary way. We'd lose the claim that the lightest neutrino weighs almost nothing. It's still one event, and [a second look](https://arxiv.org/abs/2612.25030) found a problem in how the tank's reach was worked out.
- **First lead:** make the third partner heavy instead. [Boyle, Finn and Turok](https://arxiv.org/abs/1803.08928) showed that one symmetry keeps it stable with no helper, and that the lightest neutrino then weighs nothing, which this chain already says. Their weight, 4.8 × 10⁸ GeV, comes from a mirror universe that we dropped, so it has to be worked out again for our jolt.
- **A second lead:** keep it light, but let gravity's own quantum effects make it right after the burst. [Koutroulis and co-authors](https://arxiv.org/abs/2310.15906) find that this works over a wide range of weights, again with no helper.
- **Would settle it:** an X-ray line would point to the light one. A second hit like LZ's would rule it out. [A black hole lighter than the Sun](https://arxiv.org/abs/2603.25795) would point somewhere else entirely.
- **Next:** job 2.

## No answer yet

### 5. Why the rules hold

- **Have:** half an answer, from Nick: the rules are a response. A rule says what one thing does to another, so with nothing apart there is nothing for it to say. [The calculation behind the single state](https://arxiv.org/abs/2501.02359) uses quantum rules to model what an observer inside would see. It assumes the rules we want to explain.
- **What it buys:** a way to ask about the first mover without an earlier time. No rule is proposed outside. That alone does not imply separation. It also fixes a contradiction. The framework said that not even a rule keeps the nothing empty, and then, in the list of gaps, that the undivided state already follows quantum rules.
- **What it has to get past.** [Light from a gas cloud](https://arxiv.org/abs/2112.05819) that crossed it over 8 billion years ago constrains changes in electromagnetism. In [Google’s data](https://zenodo.org/records/4458289), the [first ten archived rows](first-tries/README.md) across 200 circuits scored 0.98 ± 0.12 relative to the later reference. Of 49,900 later blocks, 42.9% scored at or below that. The spread describes the later blocks. A test against random bits would need their own distribution.
- **Missing:** why the same push gets the same odds the second time. Also why one outcome turns up and not another, which [records alone may not explain](https://arxiv.org/abs/0906.0315). [Müller](https://arxiv.org/abs/1712.01826) starts from a witness alone and finds a world with simple laws, but it takes one rule about how a witness should bet on what comes next. [Smolin](https://arxiv.org/abs/1205.3707) needs one too: do what was done before.
- **A way around part of it:** the inside of a bubble is endless, so every way a hit can land happens in some copy of the same patch, and nothing has to choose. [Aguirre and Tegmark](https://arxiv.org/abs/1008.1066) worked it out, for space that curves open too. It adds no new part. It takes the quantum rules as given, so it doesn't say where they come from. [Page](https://arxiv.org/abs/0903.4888) shows that with copies around the usual rule for odds has to be replaced, and nobody agrees on what replaces it.
- **The same hole in gravity, as a claim.** On December 30 OpenAI [posted a proof](https://github.com/openai/math/blob/main/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/paper.pdf) that gravitational waves in empty space can collapse without making a black hole, and that falling observers then reach a point where Einstein's rules allow endlessly many futures. Every reading agrees at that point, and nothing picks one. Unlike the quantum hole, this one doesn't even come with odds. [OpenAI says](https://github.com/openai/math/blob/main/lean/docs/390.md) a computer has checked the main claims. We read the checked statements and they match the paper, but we didn't rerun the check, and we found no outside expert who has looked at it. It isn't our start, because space, time and the rules are already there. Quantum effects should step in before anything gets endlessly strong, and nobody has shown that nature sends such waves.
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
- **Tried on December 31: neutrinos as the brake.** This is one answer to what stopped the fall. [Amendola, Baldi and Wetterich](https://arxiv.org/abs/0706.3064) have the neutrinos gain weight as the push rolls down, until they hold it. [Wetterich](https://arxiv.org/abs/0706.4427) gets the weight from a heavy, unseen particle that grows lighter. `fits/stopped.py` puts it through our own distance fits.
  - **The score.** With the curve left free it lands 2.3 to 8.7 points behind our fading push when supernovae go in, or 1.5 to 2.9 sigma. Without them the two are level. If space turns out flat, it's within a point of ours on three of the four supernova sets.
  - **For it.** The size of the push comes from the neutrinos' weight and one number near 500, in place of one near 10¹²⁰. The neutrinos would have weighed about an eighth as much when the universe was half its size, so surveys should find them lighter than the lab does, and that's how the data lean. In flat space it beats a plain constant push by about 3 points.
  - **Against it.** The push would stand almost still today (w = −0.998), and the data lean toward one that moves. The neutrinos would pull on each other hundreds of millions of times harder than gravity does, so [they'd clump](https://arxiv.org/abs/0802.1515), though [light ones may clump and scatter again](https://arxiv.org/abs/1608.02358) without much harm. The slope also has to be steep, or the push would hold more of the early energy than [the oldest light allows](https://arxiv.org/abs/1502.01590).
  - **What it's good for.** If dark energy turns out to hold steady, the fading is out, and this is the version of the receipt that's left.
- **An oddity to settle:** in [a cold-atom model](https://arxiv.org/abs/1103.4841) the stand-in for dark energy comes from the atoms knocked out of the shared state. Ours comes from the part that stayed.
- **Would settle it:** a slope that reaches today's size on its own.
- **Next:** once job 1 has a slope that works, give it a stretch that falls along with everything else, let the neutrinos stop it, and score that on the full Planck maps.

### 7. How chemistry became life

- **Have:** many of the steps, shown one at a time in different labs.
- **Missing:** the whole run in one place, and a wall that grows and splits along with the chain.
- **Would settle it:** one lab run from loose letters to a chain that copies itself and improves. Life somewhere else, with its own start, would say how easy it is.
- **Next:** watch, with `scan.py --link 9`.

### 8. What is inside a black hole

- **Have:** calculations that say [the record leaks back out](https://arxiv.org/abs/2006.06872), and [a cold-atom stand-in](https://arxiv.org/abs/1809.00913) that leaks the right way.
- **It may not always be hidden, as a claim.** [The same December 30 papers](https://github.com/openai/math/blob/main/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/paper.pdf) say gravity can run away where the whole sky can see it, and that this can stay true even when a black hole does form.
- **Missing:** any view of the inside.
- **Would settle it:** nothing known reaches in. Loud collisions can only test the edge.
- **Next:** watch, with `scan.py --link 7`.

## The misfit

Our fit has space spreading at 67.6 km/s per megaparsec. Measurements close to home come out higher, and [a 2026 review](https://arxiv.org/abs/2606.20434) calls the gap a likely crisis. The fading push makes it slightly worse, because the same data give 68.2 with a constant one.

## The case against

- The heating only works if the top quark weighs about 171.3 GeV or less. The direct measurement is about 2 sigma past that.
- On the Planck maps alone, our best history is 7 points behind flat space with a constant push.
- [A black hole of 50 million Suns](https://arxiv.org/abs/2508.21748) was there about 750 million years in, with hardly any stars around it. Our chain builds stars first. It needs a second path, with gas falling straight in, and [that path struggles](https://arxiv.org/abs/2505.22567) when the gas is this clean.
- One hit in a tank of xenon would end link 4 as it stands, if it's confirmed. It's under link 4.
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
- The [plasma test](slope/fermions.md) leaves a gas out of equilibrium. The two ordinary starts survive, but stronger patches can still run away. Raising the top mass can drive the field out of the tested range. Extra radiation can also weaken the case for open space.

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
| Now on | [Radio galaxies](https://arxiv.org/abs/2611.31411), in two large surveys | Whether light arrives slightly twisted. The oldest light shows a twist of about 0.28 degrees, unless [the telescopes were off](https://arxiv.org/abs/2612.13768). [A larger sample](https://arxiv.org/abs/2612.11407) sees no clear twist so far. If our push did it, `slope/twist.py` says light that left 5 billion years ago should carry 57% of the full twist, 8 billion 79% and 10 billion 93%. A twist that builds up like that would back a moving push. No twist breaks nothing |
| Now on | LZ and the other xenon tanks | Whether the odd hit repeats. If LZ kept up its pace, it has about 2.7 times as much data that nobody has reported on |
| Now on | [SPHEREx](https://arxiv.org/abs/1412.4872) | Whether the ripples lean one way. It aims for a test ten times sharper than Planck's. A clear lean would rule out one push working alone |
| No date yet | [Sound in chilled atoms](https://arxiv.org/abs/2609.14155) | Whether clearing out some of the jitter speeds things up. In atoms the effect should be about 10²⁸ times bigger than with light |
