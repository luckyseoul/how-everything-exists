# Handoff

Newest first. Add an entry when you stop, saying what changed, what you learned, and what comes next.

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
- The dates for ideas marked "by Dec 19" in [log.md](log.md) are the latest they could be.

**Where the live versions are**

- [Document](https://claude.ai/artifact/722iy8jHivVK3Vc1Gi2poE), tabs Framework and Papers. `framework.md` and `papers.md` match it as of today.
- [Graphic](https://claude.ai/artifact/7vVhipaJUU14TndU6jVZz4). `graphic/build.py` rebuilds its two boards exactly.
