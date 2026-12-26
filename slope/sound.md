# Extra radiation shifts the fit, and space stays open

The old distance fits assume 3.044 effective neutrino species. The single field adds radiation. Holding all five DES-Dovekie fit parameters fixed, adding ΔN_eff = 0.30 shortens the sound horizon at last scattering from 144.70 to 143.25 Mpc. The angular size drops by 0.986%. The old fit cannot simply be carried over.

We let expansion, both matter densities, curvature and the exponential slope move together. The table shows the minima with either sign of curvature allowed. Both use DESI DR2 galaxy distances and the same three numbers from the microwave sky as [the original fits](../fits/like.py).

| ΔN_eff | Ω_k without supernovae | Ω_k with Union3 | λ with Union3 | χ² with Union3 | Ω_k with Union3, sky numbers held |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | +0.00266 | +0.00302 | 0.843 | 34.34 | +0.00302 |
| 0.05 | +0.00250 | +0.00285 | 0.853 | 34.07 | +0.00235 |
| 0.10 | +0.00235 | +0.00268 | 0.864 | 33.82 | +0.00168 |
| 0.20 | +0.00205 | +0.00235 | 0.884 | 33.34 | +0.00036 |
| 0.30 | +0.00175 | +0.00203 | 0.904 | 32.91 | −0.00093 |

## Correction: the sky's numbers have to move too

The first version of this test, in the last column, held the three sky numbers where standard radiation had put them. It found the curve changing sign near ΔN_eff = 0.23. **That sign change came from holding them.** The three numbers are what is left of a fit to the whole sky, and that fit moves when the radiation does. What the ripples pin down best is matter against radiation, so more of one calls for more of the other.

[sky_shift.py](sky_shift.py) works out the move with CAMB and a Planck-like map. Per extra neutrino kind, all matter goes up by 0.0145, ordinary matter by 0.00099, and the sound angle down by 0.000014. As a test, the same forecast gives an error of 0.18 on the number of kinds, about what Planck itself reports. At ΔN_eff = 0.30, holding the numbers leaves matter 3.6 error bars off. With the smaller ground-based maps added, the matter moves a little further.

The full maps say the same. With the numbers held, the [ξ = 5 example](sky.md) costs +20.97 on Planck. The [later histories](weak.md), fitted with the numbers free to move, cost much less with nothing tuned.

## Limits of this check

- We varied ΔN_eff independently of the slope and the heating. Each row in the scan tests the late exponential approximation. The iteration below recomputes the radiation on the resulting trajectories.
- At each trial pair of matter densities we kept the standard recombination and drag redshifts fixed as ΔN_eff changed. We inferred the drag redshift from the stored CAMB ratio of the two sound horizons. We scaled each ruler by the ratio of sound integrals with and without extra radiation and evolved the field with the same extra radiation.
- The three sky numbers move in a straight line with ΔN_eff, by a forecast rather than a fit to the real maps. Their error bars stay fixed. The [full Planck score](weak.md) is the test of that. The χ² shifts are a sensitivity check. For the ξ = 5 candidate, the [later Planck fit](sky.md) recomputes these quantities and replaces the compression.

## Reproduce

After `fits/get_data.sh`, run `python3 slope/sound.py --verify > slope/sound.json`. This uses the DESI DR2 and Union3 files. DES-Dovekie enters only through its saved parameters. The check recovers the original χ² values within 0.0005 at zero extra radiation, triples the integration order and repeats the fits in reverse. It covers both versions, with the sky numbers moving and with them held. See [the saved rows](sound.json).

## Feeding the radiation back into the fit

**These runs held the sky numbers fixed, and they leave out the weak force.** They're kept because later files use them as input. [The newer histories](weak.md) correct both.

[feedback.py](feedback.py) starts with trial heat and extra radiation. At each step it fits the distances at that radiation level, uses the resulting slope and open curvature to solve the bubble model, integrates the scalar and tensor radiation and evolves the Higgs grid again. It repeats until both the heat and the radiation agree within 0.1%. The final trajectory also has to pass the radial and open-mode checks.

[These runs](feedback.json) use ξ = 8, a Higgs mass of 125.2 GeV, top input 171.1 GeV and seed 73. The component count refers only to the spectator Higgs model.

| Supernovae | Components | ΔN_eff | Ω_k | λ | n_s | r | w today |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Union3 | 1 | 0.0733 | +0.00203 | 0.881 | 0.96724 | 0.00274 | −0.884 |
| None | 1 | 0.1155 | +0.00121 | 0.636 | 0.96731 | 0.00513 | −0.939 |
| Union3 | 4 | 0.0258 | +0.00267 | 0.857 | 0.96711 | 0.00292 | −0.891 |

These are fixed points of alternating calculations. Each distance fit holds extra radiation fixed while it varies the five other parameters. Minimizing a likelihood in which the radiation varies at every trial point is a different calculation. The [full Planck test](sky.md) concerns the 171.3 GeV case below. No significance or preference for the complete model follows from these examples.

## Retest of the three 171.3 GeV candidates

On the [original fixed background](lattice.md), three couplings at a top input of 171.3 GeV and Higgs mass 125.2 GeV finished below 0.30 with four components and seed 73. [repeat.py](repeat.py) starts each Union3 iteration with the heat and radiation from that row. The [saved results](repeat.json) include all three attempts.

- **ξ = 5.** Four iterations give ΔN_eff = 0.1116, Ω_k = +0.00153, λ = 0.9004, n_s = 0.96729, r = 0.00261 and w today = −0.8783. At the final background two more seeds give 0.1067 and 0.1097. Refining the grid from 48 to 64 cells per side gives 0.1120.
- **ξ = 5.5 and 6.** Both hit the field stop on the first updated background. Two additional seeds and a finer mesh also stop for each coupling. The stored trajectory for each failure uses trial heat and has no valid heating prediction. These tests do not exclude another solution elsewhere.
- Changing only the top input to 172.5 GeV on each of these three backgrounds also triggers the stop.

The repeats change the grid calculation at a fixed background. Only the main seed enters the iteration. The combined effect of changing supernova set, refitting and including extra radiation cannot be assigned to any one of those changes.
