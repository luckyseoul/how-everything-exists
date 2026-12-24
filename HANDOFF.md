# Handoff

Newest first. Add an entry when you stop, saying what changed, what you learned, and what comes next.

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

- [Document](https://claude.ai/artifact/722iy8jHivVK3Vc1Gi2poE), tabs Framework and Papers. `framework.md` and `papers.md` match it as of today.
- [Graphic](https://claude.ai/artifact/7vVhipaJUU14TndU6jVZz4). `graphic/build.py` rebuilds its two boards exactly.
