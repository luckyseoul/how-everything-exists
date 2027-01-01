# Handoff

Newest first. Add an entry when you stop, saying what changed, what you learned, and what comes next.

## December 31, 2026, night: why a simulator needs its own space and time

**What it is.** Nick asked whether the collapse in OpenAI's gravity paper could do computing where there's no spacetime, and whether we could get the answer out. He had Claude log what came of it.

- **What changed.** Only [log.md](log.md): one addition to the row on simulators, and a new row for his question. The chain is the same, with no guess added or taken away.
- **What we learned.** The first OpenAI paper really does build a computer out of waves, with ones and zeros, error fixing and a universal Turing machine (chapter Vh). Each stage uses it to work out the next one, then clears it. We searched all six papers for a way to give it an outside problem and found none. That was a word search and the passages around the hits, not a full read.
- **Still a claim.** Nobody outside OpenAI has checked the proof, as far as we could find.
- **Documents.** The live document and the Word copy don't carry the log, so neither needed a change.
- **Next.** Job 1 in [gaps.md](gaps.md) is unchanged: follow the particles into a hot gas.

## December 31, 2026: nine changes from a week of links

**What it is.** Nick sent several links between December 28 and 31 and said go to nine changes. The reasons for each are at the end of [log.md](log.md). Claude made them.

**What changed in the text**

- **A mistake fixed.** The framework called a black hole the nearest thing to the undivided state. That holds for the outside only. Inside, it's the opposite.
- **New guess, no new part.** In endless space every outcome happens somewhere, so nothing has to choose one. Page's objection is in with it.
- **Against us.** A black hole of 50 million Suns that was there before most of its stars. One hit in LZ's tank, which would end the dark matter step if it repeats.
- **New rows in the table of what would prove us wrong.** How random the ripples are, and hits in xenon.
- **Two holes widened.** OpenAI claims a proof that gravity's own rules can leave the future open, and that a runaway isn't always hidden. It's marked as a claim everywhere.
- **Noted elsewhere.** A twist in the oldest light, as a test. Dark matter from six quarks, checked and set aside.

**What was tested**

- **[Neutrinos holding the push up](fits/stopped.py).** The full equation, on all five data sets. With the curve left free it's 2.3 to 8.7 points behind our fading push when supernovae go in, and level without them. In flat space it's within a point of ours on three of the four supernova sets. It would explain the size of the push, so it's the fallback if dark energy turns out to hold steady.
- **[The twist](slope/twist.py).** The share that light from each distance should carry, if our push does it.
- **Codex's three commits.** Rerun on a separate copy: the 35.6% and 40.4%, all seven starts, both amplified patches, the runaway at 5, and the 94.9% and 81.9%. All come back the same. The long run behind the 54.9 units comes back at 54.90 against 54.92, so its last digits depend on the machine it runs on. The 19.0 limit and the 64.4% were also worked out a second way and agree. The paragraphs about them in framework.md are in plainer words now, and one phrase in `check.py` moved with them.

**Soft spots**

- The neutrino version has only been fitted to distances. It holds some energy early on, which changes the oldest light in ways the short version of that data can't see.
- Nobody outside OpenAI has checked the gravity proof, as far as we could find on December 31. We read the statements that a computer checked. We didn't rerun it.
- The estimate that LZ has 2.7 times more data waiting assumes it kept up its pace.

**Documents.** The live document and Nick's Word copy match this version, Codex's three commits included. The usual differences remain: the author line, the picture captions and two pointers.

**Next.** Job 1 in [gaps.md](gaps.md) is unchanged: follow the particles into a hot gas.

## December 25, 2026, weak current at ξ = 4.5

**Open.** Nick asked Codex whether collisions can return the missing 64.4% for the 171.3 GeV candidate. [The calculation](slope/dissipation.md) finds a fast hard collision rate for a small current. The large current on the grid is outside the approximation. Keep the sky results conditional.

- **What changed.** [Separating charge from current](slope/moment_grid.md) gives 12.68 and 42.24 energy units on 48³ at 3.4. If charge energy stays fixed the current has to give up 83.7%. At the saved spectrum the initial loss rate of a small current from an electric impulse is 0.000529 per unit of conformal time. It depends on which particles carry the current.
- **Gas test.** With driving removed the [12 gas continuations](slope/recovery.json) pass. Holding charge energy fixed gives 95.45% in the gas at equality in the reference case. The static electric response test gives 99.68%. These are conditional on the starting energy and the gas model.
- **Moving fields.** On 16³, switch collisions on after 3.4 and follow the fields through 4.5. [Paying for the change in screening](slope/screening_cost.json) leaves 17.8% net release. Holding screening fixed gives 32.2%. The fields keep supplying energy. These runs stop before radiation takes over.
- **What fails.** [At fixed isotropic density](slope/current_limits.md) the particles can carry at most 18.97 of the 54.92 units assigned to charge and current. Local violations already occur by 2.8. We cannot call the excess heat.
- **Next.** Replace the response before local failure with transport that evolves both the particle distribution and its weak charge. Enforce exclusion, Gauss’s law and energy exchange. Test the short waves with finer spacing. [Reproduction instructions](slope/dissipation.md#reproduce) include both the field runs and the gas tests.
- **Documents.** The fit and top mass limit are unchanged. The separate live document, graphic and Word file were left unchanged.

## December 25, 2026, scattering at ξ = 4.5

**Still open.** Nick asked Codex to test the 93% requirement for the 171.3 GeV candidate. [The six-group gas](slope/scatter.md) passes in some runs. Keep the sky results conditional. We did not change the fit or the mass limit.

- **What worked.** With seed 73 and the early switch at 2.8, 94.9% enters a common gas in the 48³ case. A [weak reaction](slope/hard_rate.md) separately equilibrates the momenta of four light states. A [Higgs reaction](slope/evaporation.md) can supply energy. The remaining gas rates and the field frequencies are estimates.
- **What failed.** Keeping only harder Higgs scattering leaves 81.9%. All three later starts miss with the weak current energy held back. Its share in the large box grows from 5.1% to 19.7%. At least 64.4% of that later store must come back. The lepton drift rate gives a scale to compare against. The link to current damping remains unknown.
- **Next.** Put collisions into the field evolution and track charge, current and energy locally. Test the dependence on switch time, box size and the Higgs frequency spectrum. [Reproduction instructions](slope/scatter.md#reproduce) cover all 44 gas runs.
- **Documents.** Nick authorized making the repository public. Readers can use the files here. The separate live document, graphic and Word file were left unchanged.

## December 25, 2026, fermion production and plasma screening

**Status.** At Nick’s request Codex started from Claude’s `c1fb03f` and tested the two 171.3 GeV [candidate histories](slope/weak.md). Both remain candidates. Neither has established thermalization or a physical survival probability. Keep the distance and Planck results conditional on the original energy conversion assumption. There is no new sky fit or mass limit.

- **Production.** A [3D quantum doublet](slope/dirac.md) produces particles and holes in the changing fields on both 48³ histories. It takes no energy out of the fields. Halving the spacing in a smaller box changes the late excitation energy by factors of 4.37 and 4.62. Use this as evidence of production in the finite model only.
- **Feedback.** [Combined runs](slope/fermions.md) evolve direct top production at the average Higgs amplitude, a decay model for light fermions, and two moments of the weak plasma response. The particles hold 35.6% of the energy at ξ = 4 and 40.4% at 4.5 over the original averaging interval. The light spectra are far from equilibrium even at the end of the longer small-box runs. The eventual heat requirement concerns all visible species.
- **Stability.** All seven earlier starts survived through at least x = 2.1 at both settings. Only seed 73 was carried to 2.8 in each large box. With [one deliberately enlarged patch](slope/rare.md) per setting the Higgs still ran away, as it did for the original ξ = 5 control. At the first crossing the positive mass term from the produced particles was under 0.2% of the magnitude of the curvature term. This is a comparison of forces in the approximation. The two imposed amplitudes give no failure rate.
- **Checks.** Start at [the reproduction instructions](slope/fermions.md#reproduce). The single-source limits match the independent runs. A sudden mass change, gauge covariance, matrix evolution and a longitudinal screening wave have direct checks. All 144 repository checks passed. The live document and Word file were left at the prior revision.
- **Next.** Test the short-distance subtraction and the spatial fermion force. Include scattering and local feedback before claiming a heat yield. A separate statistical study must determine whether dangerous patches are likely. Keep these questions distinct.

## December 25, 2026, late evening: the heating survives at weaker couplings

**What it is.** Nick had Claude check commits `aab61fb`, `e233062` and `ef3b879`. The numbers in them hold up. Two of the conclusions don't, and both are corrected in the text. This supersedes "the proposed heating history fails" in the entry below. That is true at ξ = 5 only.

**What was rerun, and matched**

- The 27.3% heat correction. Both causes were Claude's mistakes.
- The 3D run at ξ = 5, the SU(2) failure at the same setting, and the control with the weak force almost off.
- The Planck scores of the first ξ = 5 example, +21.19 and +9.98 at the starting accuracy.

**What changed**

- **Weaker couplings survive.** With the weak force in and a top input of 171.3 GeV, [ξ = 4 and 4.5 stay under control](slope/weak.md) and hold enough energy. That includes the four starts that broke ξ = 5, half steps, a finer grid and modeled decays. At 171.35 GeV nothing works, so the top quark is a real test again.
- **Space stays open.** The change of sign in the [distance scan](slope/sound.md) came from holding the three sky numbers fixed while adding radiation. [sky_shift.py](slope/sky_shift.py) works out how they move. `feedback.py` and `repeat.py` still hold them, because later files use their saved output.
- **Two settled histories.** Distances, trajectory and heating were repeated until they agreed. Without retuning, they score −2.95 and +1.62 on Planck, DESI DR2 and Union3 against the best flat ΛCDM, and +7.29 and +12.33 on Planck alone. That's a pass and no more.
- The framework, the list of gaps and the papers list are back in plain words, with Codex's corrections kept. The drawing no longer calls a black hole's leak measured.
- The live document and Nick's Word copy match this version, the drawing included.

**Soft spots**

- Nothing here turns the Higgs energy into hot particles. The grid has no quarks or leptons.
- The top quark limit is only as good as the formula behind it, about 0.4 GeV.
- The four hard starts were picked for breaking ξ = 5. Nobody has searched for the worst ones at ξ = 4 or 4.5.
- How the sky numbers move is a forecast in a straight line, checked by the two Planck scores.

**Next.** Job 1 in [gaps.md](gaps.md): put the quarks on the grid at ξ = 4 and 4.5 and see if the energy becomes heat.

## December 25, 2026, the 171.3 GeV heating and Planck tests

**The proposed heating history fails the new tests. The single-field question remains open.** This supersedes the ξ = 5 assessment below. Codex tested the [saved Union3 example](slope/repeat.json) at Nick’s request. The private Claude document and Word copy remain unsynchronized.

- [Higgs stability](slope/stability.md). The first 96 draws finish the early interval. Four of eight selected stress cases stop even with refinement. The selection cannot give a decay probability.
- [Heating](slope/thermal.md). Weak SU(2) fields drive the original seed to four times the first quartic zero scale by about 1.68 log units of expansion. The heat window began at 2.5. Modeled losses and [uniform fermion screening](slope/screening.md) do not restore the trajectory. The nearly uncoupled control recovers the old scalar result. There is no measured thermal yield here or proof of physical vacuum decay.
- [Full Planck likelihood](slope/sky.md). Relative to flat ΛCDM the original point costs +20.97 on Planck and +9.88 with DESI DR2 and Union3. Reconstructing the two local fits gives +3.27 and −2.17 respectively. All assume complete visible thermalization of the scalar energy. Both reconstructions stop with gauge fields. Do not use the joint score as evidence for successful heating.
- [Reproduction](slope/README.md#reproduce-from-the-repository-root). Follow the separate [Planck steps](slope/sky.md#reproduce) for the release data. The five original distance fits remain unchanged.

**Next.** Test the growth with a matched short-wavelength prescription and actual production of fermions, including the mass cost and their effect on the Higgs. A surviving trajectory needs an energy spectrum and an equilibration test before inferring extra radiation. No mass cutoff follows from this calculation.

## December 25, 2026, single-field audit and three-dimensional heating

**Status is open.** This entry supersedes the six-target and top-mass claims in the earlier night entry. Codex reproduced Claude’s original nine trajectories before changing them. Run the [updated sequence](slope/README.md) to regenerate the saved outputs. The private Claude document and Word copy have not been synchronized.

- All nine revised bubbles have a regular crossing and one negative mode in the radial reduction tested. The narrow bump gives a 1.6% deficit on the longest sample in open space. It gave an excess in the earlier approximation. These samples are primordial powers.
- The wider mode band and consistent entropy count raise the reference heat needed for ΔN_eff = 0.30 from 60.66 to 77.23. The reference is set to the boundary. The grid examples estimate the heat separately.
- A [three-dimensional scan](slope/lattice.md) with running Higgs interaction found no completed trajectory at a top input of 172.5 GeV among nine couplings. The stop detects excessive growth. It does not prove vacuum decay.
- At 171.1 GeV and ξ = 8 the [Union3 iteration](slope/sound.md) with four components gives ΔN_eff = 0.0258, Ω_k = +0.00267 and r = 0.00292. It assumes complete conversion to heat. The iteration uses the original three-number sky prior with a rescaled sound horizon and fixed recombination and drag redshifts at each pair of matter densities. DES-Dovekie enters through the original saved fit.
- At 171.3 GeV, three initial candidates met the energy test on the original background with seed 73. Only ξ = 5 converged in the Union3 retest. On that solution ΔN_eff = 0.1116, Ω_k = +0.00153 and r = 0.00261. Two other seeds and a finer grid also finish on that background. Both stronger couplings hit the stop on the first update.

**Next test.** Track particle production, energy transfer and stability including gauge and fermion interactions. Then recompute recombination, propagate the open spectra and fit the sky and distances together. Compare the top inputs with measurements in a consistent mass convention. The old standard-radiation fit alone cannot establish agreement.

## December 25, 2026, follow-up review of a7d67cf

Claude had already corrected the force ratio, expanded the floor scan and widened the tensor range. Codex retained those changes. The no-boundary comparison concerns assumed states. The first ten archived rows are ordinary relative to later blocks. The old 8 sigma comparison used the wrong reference scatter for random bits. Neither that null nor strict file ordering was tested.

The future solver now checks its exit status and switches clocks during contraction. It runs to a millionth of today's scale. Union3 at a floor share of −10 gives 39.49 billion years with the revised fit. The 37 and 25 billion year examples depend on the finite scan. A last scattering time is a distribution for a single electron. The private Claude document and its Word export have not been synchronized.

**Next.** Audit the radiation calculation and solve the single-field model with a consistent entropy conversion. The six-target claim remains provisional.

## December 25, 2026, night: one slope, from the bubble to today

**What it is.** Job 1, first version. `slope/slope.py` takes the slope from [2608.19781](https://arxiv.org/abs/2608.19781), adds a narrow bump, and follows one field through the tunneling, the burst, the jolt, the free fall, the long wait and today's fade. The score is in [gaps.md](gaps.md) and the details are in [slope/README.md](slope/README.md).

**What was learned**

- It passes all six targets, with a condition. The published heating leaves 25 to 125 times too much leftover radiation, because the push's own ripples are about 50 times stronger per kind than gravitational waves. The Higgs field has to feel the bending of space at ξ of about 5.5, against the published 2.
- That much shaking tips the Higgs field over for good unless the top quark weighs less than about 171.5 GeV. Direct measurements say 172.5 ± 0.3, so this is a real threat. It's now a row in the table of things that would break the framework.
- The bump can be 1% high. It has to be narrow and have no long skirts, or the tilt comes out wrong.
- The largest ripples don't have to be weaker. We had listed that as a prediction. It only holds for a wide bump.

**Soft spots**

- The Higgs heating uses an averaging shortcut, good to a factor of a few. That moves the 5.5 to somewhere between 4.5 and 7.3.
- The top quark limit is read off figure 6 of [2402.06000](https://arxiv.org/abs/2402.06000), for the expansion rate our slope has when the free fall starts.
- The ripples are worked out as if space were flat. For anything we can see, that's good to about 1%.
- Nobody else has checked any of this.

**Next.** Job 1 is now to firm the slope up: the heating on a lattice, the largest ripples in curved space, and one fit to the full sky maps. Check for a new paper from Kallosh or Linde first.

## December 25, 2026, evening: Astra's review

**What set it off.** Nick had Astra 6.3 review commit `ad84003`. It ran `check.py`, reran 12 of the fits and got our numbers, and found one counterexample. Every criticism was checked at the source.

**What held up, and what changed**

- **The soonest crunch.** We said a floor below zero needs at least 50 billion years. That came from one supernova set. With Union3 and a floor at -10 times today's push, everything falls back together in about 40. We pushed it further. Deeper floors level off at 37 for the best fit, and at 2 sigma the data allow about 25. `fits/floor.py` now covers every set, and `fits/future.py` works out the soonest crunch for each.
- **Push and pull.** Light and dark energy are an exact match only when dark energy sits still. Ours is rolling, so it pushes 90% as hard today.
- **The odds near 1.** The paper compares states and doesn't give odds. Its authors say no useful predictions come out.
- **The burst's waves.** 0.003 to 0.009 was the 1 sigma range, and we had called anything outside it a failure. At 2 sigma the fit allows anything from 0.002 up. Only waves weaker than about 0.001 would break the one-dial version. `fits/profiles.py` now works this out for every set.
- **The last record.** There can't be one for a space with no end. The ending is now patch by patch.
- **The first tries.** 8 sigma rules out ten random tries. It doesn't rule out Smolin, who never says how many tries a law needs. The framework had said "the settling was over long ago".

**What it missed**

- Its own counterexample wasn't the worst case. See the 25 above.
- The floor's range was also from one set. With DESY5, 90% of today's push fits 1.6 sigma worse, so the text now says 75%.
- Our solver could lose its footing with a floor below zero, which left a few of those fits short of their best. `background.c` now starts from a safe point. Nothing with the floor at zero changed.
- In our own fit the universe is 13.7 billion years old and not 13.8, because of the curve. The text now says so.

**Next.** Job 1, which Astra also picked as the one part that could stand as a paper.

## December 25, 2026: where the quantum part fits

**What set it off.** Nick pointed out that the quantum part of the universe doesn't seem to follow the same rules. The framework never said how it fits.

**What changed.** A short section after the one on light. Getting hit is what switches the rules, not size, so one set covers both. It's the split between outside and inside again, only small, and it adds no new part. The first open hole now says "the same odds" and not "the same answer", because quantum rules don't give the same answer twice. It also names a missing piece: why one outcome turns up and not another.

**Later the same day.** Nick suggested calling the nothing the 0th dimension. The framework never mentioned dimensions at all. It now says the nothing has zero, because a dimension is one way to be apart. It also says why there may be four.

**Then a thought experiment.** Nick wondered what other dimensions could exist. Following his logic turned up a published idea that might replace both unseen parts with one hidden dimension about a micron wide. It has a serious catch, so it's in the log and in the order of work as job 3, and not in the framework.

**Then the ending.** Nick wanted to know about major gaps, and said we have the math to predict the end. The framework had no ending, and he was right about the math. `fits/future.py` runs the fits forward:

- The push is down to half in about 37 billion years, and space keeps spreading faster.
- A stray electron gets its last hit from the oldest light in about 160 billion years.
- The nearest galaxies outside our group are out of reach in about 560 billion.
- By the witness rule, it's over when the last record gets made.
- A floor below zero would end it in a crunch, and the data fit that about as well. The floor is now a row in the table of things that would break the framework.

The run was checked with a second clock and against the C code. Both agree.

**Nick works from a Word file.** It's an export of both tabs of the live document, sent to him in the chat. Send a new one when the framework changes.

**Next.** Still job 1.

## December 24, 2026: Gemini's review

**What set it off.** Nick had Gemini review the live document. [Its review](https://share.gemini.google/JklRluBZucRT) recalculated more than a dozen of our numbers and agreed with all but one. Every criticism was then checked at the source.

**What held up**

- The two rules of quantum gravity we leaned on for letting go would also end the dark sky. It's worse than the review said: with our burst's energy, that sky would be gone in under 10⁻²⁴ seconds, and we want hundreds of billions of years. Both rules moved from support to "cuts against". Ordinary leaking does the job, and it has a stand-in in the lab.
- The energy books were written for flat space, one section after we argue for a curve. The curve makes up the difference, so the sum is still zero.
- A push that only fades squeezes the neutrinos. A new fit, `fits/neutrinos.py`, puts the lab's lowest weight 2.7 sigma off in flat space and 1.6 with the curve. The other supernova sets give 2.5 to 2.9 and 1.4 to 1.9. The review left the curve out.
- "Only two parts are new" hid three smaller guesses. The summary now lists them.
- 10¹²⁴ was one way of counting. It's now 10¹²⁰ to 10¹²⁴.
- The study about life starting twice had no link, and two RNA results had lost their conditions.

**What didn't**

- It said the "one dial" is never explained. It is, in the section on the receipt.
- It called [the paper](https://arxiv.org/abs/1012.3667) behind "our first moment is a surface of light" the wrong one. That paper says so in its introduction. The link now goes to [a plainer source](https://arxiv.org/abs/0712.0571) all the same.
- It wanted a section on evolution. Nick set the first cell as the stopping point, and one line now says the stop is on purpose.

**What it missed.** The quantum liquids that back our rule about the floor also say that a settled stuck state doesn't push. That's against our dark sky, and it's now in the section on the receipt and in gap 6.

**Next.** Still job 1. When a slope passes, run the neutrinos with it.

## December 23, 2026, late: a bubble inside our own universe

**What changed.** Nick sent [a video about false vacuum decay](https://www.youtube.com/watch?v=UPRpsqS7XkU), and it showed two holes. The step where a region lets go had no lab evidence beside it. Now it has a stand-in: chilled atoms that let go by growing bubbles. And nothing said whether a bubble could go off inside ours. The part on survivor bias in `framework.md` now does. `papers.md` has three new entries, and the live document matches.

**Next.** Still job 1.

## December 23, 2026, night: the rules are a response

**What was learned.** Nick's idea: the rules are a response, and may not have been known before the action took place. It holds up. A rule says what one thing does to another, so with nothing apart it has nothing to say. Staying undivided would take a rule, so nothing had to set it off. That was the last of the first mover.

It also caught the framework contradicting itself. The Outside section said that not even a rule keeps the nothing empty, and the list of gaps said the undivided state already follows quantum rules. The first one stands.

**What changed.** The Outside section of `framework.md` has two new paragraphs. Gap 5 is now "why the rules hold", meaning why the same push gets the same answer twice. `papers.md` has four new entries, two of them against. The live document matches.

**What was tested.** Gap 5 had no known test. Lee Smolin suggested one in 2012, and Google's 2019 quantum computer data can run it: does a state that has never existed follow the rules on its first few tries? In 200 of them it does, as far back as the record goes. The code and the numbers are in [first-tries](first-tries/README.md). It takes 2.2 GB and a couple of minutes.

**Keep in mind.** This rules out settling that is still going on. It says nothing about the start.

**Next.** Still job 1.

## December 23, 2026, later that evening: no "before"

**What was learned.** Nick said the start still needs a first mover. It can't have one that came first, because moving something takes separation and time, and those are the things being started. By his own witness rule, a nothing that never came apart never existed. So nothing isn't what came before. It's what the whole looks like from outside. Nick agreed.

**What changed.** The first section of `framework.md` is now called Outside, with two new paragraphs and a note that our own universe can still have had a before. The first mover is under "Considered and left out", and what's left of it is in gap 5. The graphic's first panel says "From outside". `papers.md` credits John Wheeler, who had a cousin of the idea in 1977. The live document and the graphic match.

**Keep in mind.** "Before" is fine for our own universe and wrong for the whole.

**Also raised.** A maker or simulator, a loop where the end makes the start, a visitor that sets universes off along its path or is the bubble's own edge, and a string wound so tight that time can't start until it loosens. They are in [log.md](log.md) under "Possible, but not in the framework".

**Next.** Still job 1.

## December 23, 2026, evening: empty space

**What set it off.** Nick sent a screenshot of three 2026 results on empty space: X-rays from a magnetar, jitter photographed in cold atoms, and matched pairs of particles at Brookhaven.

**What was learned**

- All three trace back to real papers, but two are contested. A second team read the same magnetar's X-rays and says they can't settle it. The LHC posted its own search on December 20 and didn't find the matched pairs.
- The jitter is real, and it doesn't push. Our own rule says why: forces come from things being set apart, and the floor has nothing to be apart from. That is now in the receipt section and in gap 6. Volovik (2006) and Maggiore (2010) argued much the same, so the rule isn't ours alone.
- Our fits had the floor at zero without saying so. `fits/floor.py` leaves it free, and the data can't tell yet. Only a push that is all floor does worse, by about 2 sigma.
- Light follows the same rule on paper. Clear out some of the jitter and it should go faster, by one part in 10³².

**What changed**

- `framework.md` and the live document: five new paragraphs, a longer line about the ripples, and a new wording for the gap about the receipt.
- `papers.md` and the Papers tab: 14 papers, and a section on whether empty space's jitter pushes.
- `gaps.md` (gap 6, two things to watch), `log.md`, and `check.py`, which now checks a few numbers in `gaps.md` too.
- `fits/background.c` has a floor in it, set to zero unless `floor.py` says otherwise. The older fits come out the same.
- `scan/` has nine more searches, because the first scan had none on empty space. It now lists 14,757 papers.

**Next.** The same order as below, starting with job 1.

## December 23, 2026: repo created

**Where it stands.** The framework is complete as a first full pass. It needs two unseen parts: one push that fades, and three neutrino partners. Four links have an untested answer and four have none. See [gaps.md](gaps.md).

**What was done today**

- 272 searches of INSPIRE, arXiv and Europe PMC found 14,404 papers. About 200 abstracts were read, and about a dozen papers were opened in full.
- Fits of six kinds of universe to DESI distances, the oldest light and four supernova sets. The expansion code agrees with CAMB, the standard one, to 2 parts per million. Without supernovae, the usual formula comes out 8.1 better in chi-squared than a constant push, against 8.0 in DESI's own paper.
- Every number the framework calls its own is recomputed by `check.py`.

**Next, in order**

1. **One slope from the bubble to today.** This is the piece that could stand as a paper. Start from the potential in section 3 of [2608.19781](https://arxiv.org/abs/2608.19781), add a sharp peak like equation 4.3 of [2607.28445](https://arxiv.org/abs/2607.28445), and integrate the field from just after the bubble forms until now. Score it against the six targets in [gaps.md](gaps.md). `fits/background.c` already handles the last stretch, for a plain exponential slope.
2. **A third partner that needs no helper.** Two leads are under link 4 in [gaps.md](gaps.md).
3. **Rescan** on or after January 23, 2027, with `python3 scan/scan.py --since 2026-12-23 --add`.

**Known soft spots**

- The oldest light goes into the fits as three numbers, not the full sky maps.
- The range for the burst's waves, 0.003 to 0.009, holds for the simplest one-dial models only.

**Where the live versions are**

- Private document, tabs Framework and Papers. `framework.md` and `papers.md` match it as of today.
- Private graphic. `graphic/build.py` rebuilds its two boards exactly.
