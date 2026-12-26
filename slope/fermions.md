# Do the particles save the 171.3 GeV example?

**Speculative.** The two weaker settings remain candidates. The Higgs makes particles, but we still have no demonstration that they form a hot bath. The particles do too little, too late to rescue the stronger setting or two deliberately enlarged patches. These are calculations on [the two saved histories](weak.md). We did not refit the sky.

We asked two separate questions.

- **Are fermions produced without assuming a decay rate?** Yes. A [quantum doublet on the full three-dimensional grid](dirac.md) responds to the changing Higgs and weak fields. It has no effect on those fields. Its late excitation energy changes more than fourfold when the grid spacing is halved in a smaller box. We cannot use that result as a physical yield.
- **What happens when the particles act back?** We combined [direct production of top quarks](yukawa.md) using the average Higgs amplitude, [modeled weak decays](kinetic.md) into light fermions and a dynamical response of weak charge and current. These approximations let us follow both energy transfer and screening in one run. The percentages below come from this calculation.

**All seven earlier starts survive the early test at both settings.** On each revised background, [six additional runs](starts.json) reach $x=2.1$ and the reference seed 73 reaches $x=2.8$. The largest Higgs scales across these starts reach 51% and 77% of the first zero of the self-interaction at ξ = 4 and 4.5, respectively. This is a selected sample. It gives no failure rate.

## Where the energy went

Seed 73, 48³ cells. The first four rows are energy densities in units of $H_{\rm end}^4(a_{\rm end}/a)^4$, averaged in conformal time over $2.5<x\le2.8$, where $x=\ln(a/a_{\rm end})$.

| Quantity | ξ = 4 | ξ = 4.5 |
| --- | ---: | ---: |
| Total $E$, including the fields | 119.81 | 276.31 |
| Light quarks and leptons | 34.14 | 85.98 |
| Top pairs | 8.47 | 25.75 |
| Collective motion of weak charges | 3.27 | 7.63 |
| **Energy in the two fermion populations** | **35.6%** | **40.4%** |
| Same share with the induced weak current turned off | 35.2% | 39.9% |
| Largest Higgs scale / first zero | 0.427 | 0.592 |
| Eventual minimum visible share if the rest stays unseen | 96.3% | 93.0% |
| Extra radiation if all $E$ becomes heat | 0.182 | 0.079 |

The remaining energy is mainly in the Higgs and weak fields. Collective motion is tracked separately from particle energy. The on/off difference in the fermion share is small enough that uncertainties in the model matter more.

**The particle share and the visible share answer different questions.** A hot bath would include bosons too. Energy still in fields can become heat later. Some energy in heavy pairs can also go back into the fields. If a fraction $f$ of $E$ eventually heats the visible sector and the rest stays as decoupled radiation, the old estimate is

$$
 \Delta N_{\rm eff}=C\,\frac{D+(1-f)E}{f E},\qquad
 f_{\min}=\frac{1+D/E}{1+0.30/C}.
$$

Here $D$ is the previously calculated energy in unseen ripples and $C$ is the [entropy conversion factor](slope.py) called LEFTOVER. This assumes radiation-like redshifting and the same entropy history. The last two rows are conditional. Neither is a new cosmological fit. Visible radiation takes over around $x=12$ in the original histories, much later than these tests.

**The light particles are out of equilibrium.** At the last step, compare their energy in each momentum shell with the Fermi–Dirac distribution at the same total energy and mass and zero chemical potential. Half the sum of absolute differences divided by light-particle energy is 0.646 and 0.599. Matching those thermal spectra would require redistributing about 65% and 60% of that energy. The spectrum alone cannot tell us how long equilibration will take.

We extended [four smaller runs](later_pairs.json) to $x=3.4$ at fixed side $32/3$. The fermion share moved as follows. Each column averages over the previous 0.3 in $x$ with equal conformal time weights.

| Setting and cells | 2.8 | 3.1 | 3.4 |
| --- | ---: | ---: | ---: |
| 4, 16³ | 37.0% | 37.5% | 35.9% |
| 4, 24³ | 37.4% | 39.0% | 39.5% |
| 4.5, 16³ | 42.5% | 41.8% | 40.1% |
| 4.5, 24³ | 42.3% | 42.8% | 41.4% |

At 3.4 the light spectra still need 59–65% redistribution. The collective energy has grown to 10–19% of the total in the last interval. The approximation for that motion has no collisions to dissipate it. Extending a collisionless calculation cannot settle whether the real gas will thermalize.

## Why screening did not save a large patch

Screening means the new particles change the forces driving the fields. There are two effects. A population of fermions adds a restoring force on the Higgs. Moving weak charges also reduce long-range electric fields. The second effect changes how the weak fields evolve. Adding the electric screening mass directly to the Higgs mass would count the wrong force.

Use $x=\ln(a/a_{\rm end})$. A stop is the first time any cell reaches four times the scale where the running Higgs self-interaction vanishes. This tracks a large excursion in the model. It cannot establish the fate of a physical bubble. The enlarged patches fix one combination of the original Gaussian draws in seed 73 to the indicated number of standard deviations. They were chosen to stress the model. See [the construction and mesh tests](rare.md).

| Start | First zero with feedback | Stop with feedback | Positive Higgs mass² from particles at first zero | Mass² from curvature then |
| --- | ---: | ---: | ---: | ---: |
| ξ = 4, imposed +14 | 1.4681 | 1.6141 | 0.000490 | −0.319 |
| ξ = 4.5, imposed +8 | 1.6343 | 1.7343 | 0.000259 | −0.192 |
| ξ = 5, original seed 73 | 1.5979 | 1.6886 | 0.000289 | −0.233 |

At the first crossing the positive correction is less than 0.2% of the magnitude of the curvature term. The signed contribution from the quantum phase of the tops is also small at that time. In each case the squared electric screening scale is below 1% of the squared W mass estimated from the mean Higgs amplitude. **The response is too weak when it matters.** With no fermions the two imposed patches stopped at 1.6026 and 1.7106. Both stops move slightly later. This comparison is about the force in these approximations. Neither particle density follows an individual peak through space.

## How we let the particles push back

Use the [classical Higgs and weak gauge fields](thermal.md) and the two final backgrounds in [weak.json](weak.json). For the old ξ = 5 control use [repeat.json](repeat.json). Keep the mass inputs at 171.3 and 125.2 GeV, weak coupling $g=0.55$ and initial cutoff 3.6. The reference grid has 48³ cells in a box of side 32. Use a maximum conformal step of 0.02 for the ordinary starts and 0.01 for the three runs that stop. The expansion history is fixed.

- **Top quarks.** [Solve the Dirac modes](yukawa.md) with the changing root mean square Higgs amplitude. Rotate the quantum state and apply its impulse back to the Higgs at each half step. Include the force from both the occupation and the phase. We use a fixed coupling 0.5, momentum spacing 0.02 and cutoff 24. The initial state is the instantaneous vacuum.
- **Light quarks and leptons.** [Evolve a momentum distribution](kinetic.md) from nine modeled weak decays. Account for occupied final states and the part of the inverse rate proportional to the parent occupation. Remove only the energy accepted by the pairs. Their changing masses give an additional Higgs force. The common light coupling 0.01 and parent momentum 1 are estimates. This is a decay model, with no collision integral to bring the species into equilibrium.
- **Together.** Both updates act on the same fields. The top impulse is radial and the decay acts on angular motion and the electric field. The sector energies can change in both directions. The resulting particle share differs from the sum of two independent runs.

For an estimate of the electric response, take the light distribution to be isotropic and relativistic. In the static long-wavelength limit, the charge susceptibility per state is $-g^2 q^2\int d^3p\, f'(p)/(2\pi)^3$. Integrating by parts and using $q^2=1/4$ for either weak charge gives

$$
 m_D^2=\frac{g^2}{2}\sum_i\frac{n_i}{p_i}.
$$

Here $n_i$ counts particles and antiparticles in shell $i$ across 36 light states. This is the light-fermion contribution only. We exclude the tops, which can be heavy, and do not count the classical gauge fields again. For equilibrium massless fermions the integral gives $3g^2T^2/4$ for these states. See [Dumitru, Guo and Strickland](https://arxiv.org/pdf/0903.4703#page=7) for the isotropic integral with different charge factors.

We approximate the response by keeping the charge and current moments of the collisionless transport equation. [Bödeker, Moore and Rummukainen](https://arxiv.org/abs/hep-ph/9907545) developed lattice methods with auxiliary fields for a hot, weakly coupled gauge theory. Our much shorter angular expansion with a changing coefficient is a sensitivity test. It omits higher angular moments and Landau damping. The long-wavelength approximation can fail for the short waves on this grid.

For fixed $m_D$, let $X$ be induced charge divided by $m_D$ and $Y$ be induced current times $\sqrt{3}/m_D$. In electric-field units the additional evolution is

$$
 \dot E_i=-m_D Y_i/\sqrt3,\qquad
 \dot X=-D_i Y_i/\sqrt3,\qquad
 \dot Y_i=(m_D E_i-D_i X)/\sqrt3 .
$$

The factor $1/3$ in the original current equation comes from averaging two velocity components over directions. The site divergence and link gradient use the same weak parallel transport and are negative adjoints. Thus this step preserves the Gauss constraint and, in continuous time, the sum of electric and collective energy. The latter is $\langle X^2+Y^2\rangle/2$. In [the code](current.h) all three variables carry the same scale as the link velocity. When decays scale the electric and Higgs angular velocities, we scale the induced charge too and include its energy change in the transfer.

**Changing the screening scale does work.** After updating the gas, keep the induced charge and current fixed while changing $m_D$. This rescales both auxiliary variables by $m_{\rm old}/m_{\rm new}$. We measure the resulting energy change explicitly and subtract it, along with the expansion work, when testing the integrator. This prescription leaves an unmodeled exchange with the particles. Its size is a separate systematic error. We never credit it as heat. The response control multiplies $m_D$ by zero or two. The saved $\texttt{debye2}$ is always the unscaled value.

The [wave test](fermion_checks.py) starts with an electric wave and fixed external charge. For lattice wave number $k=2\sin(\pi/16)$ the mean field over one period should be $k^2/(k^2+m_D^2)$ times the initial field. At $m_D=0.6$ we get 0.297210 against 0.297206. Halving the time step twice reduces the largest error fourfold each time.

## Sensitivity and limits

For seed 73 at ξ = 4 and 4.5, switching on the current changes the share in fermions by 0.35 and 0.54 percentage points. The work from changing $m_D$ is −0.54% and −0.52% of the corresponding mean total energy. The sums of absolute work increments are 0.59% and 0.55%. After accounting for work, the largest energy discrepancies are 0.10% or less at 4 and 0.17% or less at 4.5. Charge constraints hold to better than $10^{-9}$ in the normalization of the gauge solver.

At ξ = 4.5, test one change at a time in a smaller box of side 16 on 24³ cells.

| Change | Share in fermions |
| --- | ---: |
| Reference | 40.54% |
| Half the time step | 40.62% |
| Cut top momenta off at 12 | 40.79% |
| No induced weak current | 40.54% |
| Double the electric screening mass | 39.53% |
| Weak bosons at rest | 39.14% |
| Weak boson momentum 3 | 45.27% |

The assumed parent motion matters more here than switching on the induced current. Removing each source in turn, with the current off or unsourced, recovers the corresponding single-source calculation. The long run in the small box has a different side length from this table.

What would change the conclusion? Resolve the short waves of the [spatial fermions](dirac.md), include the local fermion force and charge in that calculation with consistent vacuum subtraction, and model scattering and number-changing reactions. Measure the visible share before feeding a new value back into the distances and sky. A rate for dangerous patches also needs an ensemble and a physical criterion for irreversible decay.

## Reproduce

Start at the repository root with Python, NumPy, SciPy, GCC and G++ on Linux. The saved histories suffice. No Planck or distance files are needed for these tests. Run the following commands separately. Several use multiple processes.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 slope/fermion_checks.py
python3 slope/rare.py
python3 slope/yukawa.py
python3 slope/kinetic.py
python3 slope/plasma.py
python3 slope/starts.py
python3 slope/later_pairs.py
python3 slope/fermions.py
python3 check.py
~~~

[Combined solver](plasma.py) · [16 combined tests](plasma.json) · [other starts](starts.json) · [extended runs](later_pairs.json) · [3D probe](fermions.json) · [exact controls](fermion_checks.json). The code builds temporary variants of the [same gauge solver](thermal_su2.c) and checks the insertion points. The repository checker reads the saved results.
