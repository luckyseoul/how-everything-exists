# One slope, from the bubble to today

**Speculative.** We followed one field from a bubble through inflation to a fading push today. [Two settings](weak.md) meet the energy target for ordinary starts at a top input of 171.3 GeV. Their sky fits assume the energy becomes heat. [The particle tests](fermions.md) find fermions but leave that assumption open. A [gas with collisions](scatter.md) can pass at ξ = 4.5, but the [weak current check](dissipation.md) shows that the assumed gas cannot carry the inferred current. Large starting patches can still run away.

**One field** means the same scalar drives both periods of fast expansion. The Higgs is a spectator during the burst. The amounts of ordinary matter and dark matter are inputs later on.

## What goes in

We use the Exp II potential in [Kallosh and co-authors](https://arxiv.org/abs/2608.19781), equation 5.1, with a barrier near the top. [Linde](https://arxiv.org/abs/hep-ph/9807493) used a barrier in a simpler model. [Chudaykin and co-authors](https://arxiv.org/abs/2607.28445) discuss a sharp peak, and [Jing and co-authors](https://arxiv.org/abs/2605.00735) follow related slopes from inflation to today. In reduced Planck units our narrow version is

$$
 V(\phi)=M^2 e^{-2g}\left[\exp\left(g[1+\tanh(\phi/\sqrt{6\alpha})]\right)-1\right]
 \left[1+A\exp\left(-\frac{(\phi-\phi_b)^2}{2b^2}\right)\right].
$$

We set the tail rate $\lambda=\sqrt{2/(3\alpha)}$ from a distance fit. We adjust $M^2$, $g$ and $\phi_b$ to match the scalar power $2.1\times10^{-9}$ at $0.05$ per Mpc, the present expansion rate and the curvature. The shape, height $A=0.01$ and width $b=0.02$ are choices. The initial false vacuum and the quantum state are assumed. This says nothing about how the first state came to exist.

## Tests

1. **A reference calculation.** Keep the original DES-Dovekie distance parameters. Choose exactly enough heat to reach the illustrative extra radiation limit of 0.30. This is the row called `just enough heating` in [slope.json](slope.json).
2. **A heating estimate.** Evolve a classical Higgs field in three dimensions. Feed the energy back into the trajectory and repeat the field calculation. This still uses the original distance parameters. See [the grid tests](lattice.md).
3. **A distance check.** Change the sound horizon with the extra radiation, refit the distances, and repeat the trajectory and grid calculation. See [the coupled examples](sound.md). The original fit used standard radiation. These tests use compressed sky information and an approximate sound horizon. Of the three initial 171.3 GeV cases that met the energy target for seed 73, only ξ = 5 converged in the [Union3 retest](sound.md#retest-of-the-three-1713-gev-candidates). The first version held the sky numbers fixed, which is [corrected here](sound.md#correction-the-skys-numbers-have-to-move-too).
4. **Stability and heating.** At 171.3 GeV and ξ = 5, [selected initial fluctuations](stability.md) upset the scalar result. With [weak gauge fields](thermal.md) even the original seed hits the stop well before the heat measurement. Even [strong screening in a uniform gas](screening.md) leaves the stop in place. This example fails to establish a hot bath.
5. **The oldest light.** Propagate the [continuum modes](primordial.md) through recombination and fit [Planck temperature, polarization and lensing](sky.md), alone and with the distances. The combined fit becomes competitive after adjustment. Rebuilding both fitted histories leaves the same heating problem.
6. **Turning the coupling down.** With the weak gauge fields in, [ξ = 4 and 4.5 survive](weak.md) at 171.3 GeV and hold enough energy. Both were repeated until the distances, the trajectory and the heating agreed, then scored on the Planck maps without retuning.
7. **Particles and screening.** In the [combined calculation](fermions.md), the plasma responds too late to protect the [large patches](rare.md). A separate [3D calculation](dirac.md) resolves particle production, with a strong dependence on grid spacing.
8. **Scattering and heat.** We saved the [initial distributions](handoff_gas.md), calculated a [weak scattering rate](hard_rate.md) and a [Higgs conversion rate](evaporation.md), then [evolved six groups of particles](scatter.md). A thermal shape can appear before enough energy gets into the gas. The outcome changes with the time we switch models and with the scattering cuts. See [how to repeat it](scatter.md#reproduce).
9. **Weak current.** We [calculated a collision rate](dissipation.md), put it into the field simulation and checked [what the particles could carry](current_limits.md). The current grows too large for our approximation. The radiation budget remains open.

10. **A twist in light.** If our push is what turns the oldest light by about 0.28 degrees, [twist.py](twist.py) gives the share that light from nearer galaxies should carry: 57% from redshift 0.5, 79% from 1 and 93% from 2, at both settings. It needs a coupling to light that nothing in this model supplies, about 40 million times below [the X-ray limit](https://arxiv.org/abs/2109.03261).

The table below compares two earlier runs on the original distance background.

| Quantity | Reference at the radiation limit | One real Higgs component, ξ = 8 |
| --- | ---: | ---: |
| Curvature Ω_k, matched | 0.00282 | 0.00282 |
| Tail rate λ, chosen | 0.6721 | 0.6721 |
| Pressure over density today, w | −0.93241 | −0.93241 |
| Remaining e-folds at pivot | 61.77 | 61.50 |
| Tilt, n_s | 0.96745 | 0.96731 |
| Tensor to scalar ratio, r | 0.004575 | 0.004614 |
| Extra radiation, ΔN_eff | 0.300 by construction | 0.105 conditional |
| Temperature at visible and kinetic equality | 2.35 × 10⁷ GeV | 5.23 × 10⁷ GeV |

The tail rate is its asymptotic value. The local rate at the slow end of the fade scan differs from it by about 0.18%.

The right column assumes that all the grid energy becomes visible heat. The temperature refers to the later crossing of two energy densities. The time needed to reach thermal equilibrium is unknown. The underlying [targets](../gaps.md) come from different analyses.

## What survived the review

**Bubble.** [The solver](bounce.py) starts at both regular poles and matches the two sides at maximum radius. All nine cases cross the barrier once and pass the constraint and two action checks. The reference action difference is $B=4.625\times10^9$, below the homogeneous Hawking–Moss value $1.423\times10^{10}$. The saved key `leak` is $B$. A decay rate needs a prefactor and a check of other branches.

[The radial test](radial.py) finds one negative eigenvalue in each of the nine cases using the Hamiltonian reduction of [Koehn, Lavrelashvili and Lehners](https://arxiv.org/abs/1504.04334), equations 27–34. The lowest pair for the reference is −1.023 and +4.948 in units of $M^2$. The kinetic factor stays positive. Three grid sizes, a node count and an analytic four-sphere test check this result. The count covers the rotationally symmetric sector of this reduction only. [Other branches can occur](https://arxiv.org/abs/1707.09175).

**Largest ripples.** The [open-space calculation](open_modes.md) finds a small deficit on the longest sampled scale for the narrow bump. The earlier flat approximation gave an excess. The broad, tall bump gives a much larger deficit. The saved `largest` entries in slope.json are the earlier approximation for comparison. Use [open_modes.json](open_modes.json) for the curved calculation. The [sky calculation](sky.md) projects the spectra of the later ξ = 5 candidate.

**Small ripples.** [The radiation calculation](radiation.py) follows the canonical scalar and two gravitational wave polarizations through the smooth transition. The scalar feels $z''/z$ with $z=a\,d\phi/d\ln a$, and the tensors feel $a''/a$. We start and finish each mode well inside the horizon, project on an adiabatic basis and integrate $k^4|\beta_k|^2/(2\pi^2)$ per logarithmic interval. Near the end of inflation these wavelengths are tiny compared with the curvature radius.

In units of $H_{\rm end}^4(a_{\rm end}/a)^4$, the scalar gives 7.81348 and the two tensors together give 0.29347. The scalar carries 53 times as much as one tensor polarization. [Eröncel and co-authors](https://arxiv.org/abs/2501.17226) describe why this source matters. Their Figure 2 shows the dependence on small-scale power. Our clock starts at the end of acceleration, before pure kinetic domination. We evolve the short modes instead of extending the observed tilt unchanged to those scales.

| Band in units of the end horizon wavenumber | Sum D |
| --- | ---: |
| 0.005 to 20 | 7.72165 |
| 0.0001 to 40 | 8.08976 |
| 0.000001 to 40 | 8.10695 |
| 0.0000001 to 40, finer grid | 8.10725 |

[A second solver](oscillator_test.py) evolves eight momenta in conformal time on the same background and evaluates the final oscillator energy. The largest differences from the fixed-step calculation, scaled by the larger of the spectrum and $10^{-6}$, are below $10^{-5}$ for both species. It also checks zero production for a free mode.

The old band missed about 5% relative to its own estimate. This finite-band convergence test leaves the tails unbounded. We neglect interactions of these modes and their effect on the background during production. Each saved trajectory rechecks its own radiation energy to five parts per million.

## Why the heating requirement changed

Let $E$ be the visible heat in the same units as $D$. Assume all the known species share it while hot, their entropy is conserved afterward, and the other waves remain free. The temperature scales as $a^{-1}g_s^{-1/3}$, where $g_s$ counts entropy. Dividing the free radiation by the energy in one neutrino species gives

$$
 \Delta N_{\rm eff}=C\frac{D}{E},\qquad C=\frac47(11/4)^{4/3}(3.909)^{4/3}(106.75)^{-1/3}=2.85783.
$$

This uses the same entropy count as the late evolution. The previous conversion used 3.38, an energy count, in that spot. With both corrections the heat needed at 0.30 rises from **60.66 to 77.23**, a 27.3% increase. The former amount would give about 0.382. The threshold is an illustrative comparison and changes with the radiation limit.

The Hartree approximation replaces local interactions by an average. At ξ = 2 it gives ΔN_eff from 10.47 to 47.68 on this background. The legacy row name `published heating` means our four-component ξ = 2 run, with quartic 0.01. It uses a different expansion history from [Fujikura, Hashiba and Yokoyama](https://arxiv.org/abs/2210.05214). Interpolating the bracketed heat grid gives ξ of 5.82, 4.75, 7.82 and 6.17 for four then one component, each at quartic 0.01 then 0.001. These values depend on the approximation. The thousand-fold run is a sensitivity test. We dropped the billion-fold extrapolation because it invalidates the assumption of negligible initial radiation.

## Reproduce from the repository root

Use Python, NumPy, SciPy and gcc. The first block reads the saved distance results. No previous field output is needed.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 slope/slope.py
python3 slope/bounce.py
python3 slope/radial.py
python3 slope/radiation.py
python3 slope/oscillator_test.py
python3 slope/open_modes.py
python3 slope/lattice.py
python3 slope/window.py
~~~

For the distance tests, fetch the data using `./fits/get_data.sh` if missing. These runs need the DESI DR2 and Union3 files and the stored CAMB table. DES-Dovekie enters through its saved parameters.

~~~sh
python3 slope/sky_shift.py
python3 slope/sound.py --verify > slope/sound.json
python3 slope/feedback.py
python3 slope/repeat.py
python3 slope/stability.py
python3 slope/thermal.py
python3 slope/screening.py
python3 slope/weak.py
# The following tests use the saved weak.json and repeat.json.
python3 slope/rare.py
python3 slope/kinetic.py
python3 slope/yukawa.py
python3 slope/plasma.py
python3 slope/starts.py
python3 slope/later_pairs.py
python3 slope/fermions.py    # also needs g++ with C++17
python3 slope/fermion_checks.py
~~~

Follow [the Planck instructions](sky.md#reproduce) for the separate sky fit, then run `python3 slope/weak_sky.py`. Run `python3 check.py` to check the saved runs, consistency between files and claims in the text. It does not rerun the solvers.
