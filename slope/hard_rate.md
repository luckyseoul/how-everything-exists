# Can the light particles scatter in time?

**Speculative. Yes for four light states in a closed test.** At a top input of 171.3 GeV and ξ = 4.5, a single weak reaction can bring their energy spectrum close to kinetic equilibrium before radiation takes over. It does this even when we leave out collisions through small angles.

We started from the [saved particle distribution](handoff_gas.md) on the 48³ grid, seed 73. We took just the left-handed electron, muon and their two neutrinos. A muon neutrino and an electron can turn into a muon and an electron neutrino by exchanging a W. Run that reaction both ways.

$$
\nu_\mu + e^-_L \;\rightleftarrows\; \mu^-_L+\nu_e .
$$

These four states start with about **3.5%** of the total energy, $4\times 2.4455$ out of 277.28. The reaction conserves their comoving energy and particle count. It cannot draw more energy out of the Higgs or weak fields, create missing species, or establish chemical equilibrium.

## What changed

Use $x=\ln(a/a_{\rm end})$. Compare the gas with the Fermi–Dirac distribution that has the **same number and energy**. The distance $D$ is half the absolute difference of the two spectra summed over momentum bins, divided by the gas energy. It tells us how much energy would have to change bins. We use 1% as a marker. The [earlier distance](fermions.md) of 60% used zero chemical potential, allowing the number to change. These four states have no way to do that here. Their comparison distribution instead has $\mu/T=3.30$.

| Step in the reference calculation | $x$ | Collisions per particle | $D$ |
| --- | ---: | ---: | ---: |
| Last field sample | 2.80 | 0 | 21.05% |
| Near the first collision | 6.73 | 0.92 | 5.80% |
| First reaches 1% | 7.19 | 2.21 | 1.00% |
| Later check | 7.88 | 8.44 | 0.10% |

At the 1% marker the temperature of the matching four-state gas is about $3.2\times10^9$ GeV. For comparison, if the full heat budget used in the [saved expansion history](weak.md) were already shared over 106.75 effective degrees of freedom, it would correspond to $6.4\times10^9$ GeV then. The calculations give no common temperature for all matter. The reference history places visible and kinetic equality at $x=11.65$.

## What slows the collisions

The Higgs gives the exchanged W a mass. In expanding coordinates we set $M_W^2=g^2 S/4$, with $S$ the mean squared rescaled Higgs field. We tried several fixed masses. The reference takes the mean **squared** W mass over $2.5<x\le 2.8$ from [the field run](plasma.json). This is a choice for the subsequent gas evolution. The gas always starts from the same final particle spectrum. The mass at the last sample and the value at the earlier peak of the Higgs scale give two tests of this choice.

We keep only large deflections and also require both momentum transfers to clear a multiple of the initial [weak screening scale](fermions.md). The table gives the initial collision rate per unit conformal time, the time when the accumulated count averages one per particle and the first time $D$ falls below 1%. The collision rates evolve with the spectrum.

| W mass squared | Minimum transfer | Initial rate | One collision, $x$ | 1% marker, $x$ |
| ---: | ---: | ---: | ---: | ---: |
| 18.03, reference | $2m_D$ | $6.49\times10^{-6}$ | 6.77 | 7.19 |
| 0.785, last step | $2m_D$ | $3.21\times10^{-5}$ | 6.00 | 6.49 |
| 0 | $2m_D$ | $3.69\times10^{-5}$ | 5.94 | 6.44 |
| 100.89, earlier peak | $2m_D$ | $6.09\times10^{-7}$ | 7.92 | 8.36 |
| 18.03 | $m_D$ | $7.18\times10^{-6}$ | 6.73 | 7.16 |
| 18.03 | $3m_D$ | $4.06\times10^{-6}$ | 6.98 | 8.03 |
| 100.89 | $3m_D$ | $4.44\times10^{-7}$ | 8.07 | 9.29 |

At the start of the reference run, the rate is only 0.00078 times the expansion rate. The expansion slows much faster than this scattering rate. Pauli exclusion matters too. Removing the two final-state blocking factors raises the initial rate from $6.49\times10^{-6}$ to $1.47\times10^{-5}$.

The high-mass and tight-cut cases test sensitivity. They cannot bound the real time to equilibrium. The cut can isolate very soft particles entirely. The calculation leaves out changes in the W mass during a collision, the medium's full response, all other reactions and the subsequent evolution of the fields.

## Cross section and expansion

Use the [inverse muon decay cross section of Gandhi and co-authors, Eq. 17](https://arxiv.org/pdf/hep-ph/9512364#page=19). Keep the W propagator and neglect the light external masses. For one left-handed electron state the rate per target is twice the spin average. With $z=-t/s$ for the transfer from the incoming muon neutrino to the outgoing muon and $g=0.55$, the tree amplitude and cross section are

$$
|\mathcal M|^2=\frac{g^4s^2}{(M_W^2+sz)^2}, \qquad
\frac{d\sigma}{dz}=\frac{g^4s}{16\pi(M_W^2+sz)^2}.
$$

For incoming momenta $p,k$ and relative angle $\psi$, the flux factor is $v=1-\cos\psi$ and $s=2pkv$. Keep $1/4<z<3/4$ and require both $\sqrt{sz}$ and $\sqrt{s(1-z)}$ above the stated cut. We take $m_D^2=1.27$ from the initial light distribution with the same 36 states as in the field calculation. The cut excludes soft exchange. It does not model a screened propagator. All energies and momenta are in units of $H_{\rm end}/a$, setting $a_{\rm end}=1$.

Each incoming species has one helicity and density $n=\int p^2 f(p)\,dp/(2\pi^2)$. Average $n v\,d\sigma$ over both normalized distributions and the angles, multiplying by $(1-f_3)(1-f_4)$ for the outgoing states. The reverse reaction gives the gain. We use the [fermion gain and loss factors in Dolgov and co-authors, Eq. 5](https://arxiv.org/pdf/hep-ph/9703315#page=4). The four input distributions are equal by construction in [the weak-decay model](kinetic.md). Interchanging the two incoming and the two outgoing labels together or reversing the reaction leaves this kernel unchanged. The four distributions therefore remain equal.

Convert conformal time $\eta$ to $x$ with the same kinetic and radiation approximation as in [the earlier timing estimate](thermal.py). For $a=e^x$, $h=H_{\rm end}/M_{\rm Pl,red}$ and the saved $E=272.235$, $D_{\rm dark}=7.645$ and $x_{\rm eq}=11.647$,

$$
\frac{dx}{d\eta}=\sqrt{A/a^4+B/a^2},\qquad
A=h^2 E e^{2x_{\rm eq}}/3,\qquad B=h^2(E+D_{\rm dark})/3.
$$

The assumed radiation budget sets the clock. We do not refit the expansion or infer a new visible fraction from these collisions.

## Numerical checks

- **Independent starting rate.** Eight scrambled Sobol samples of $2^{17}$ points each integrate over both incoming energies, the angle between them and both scattering angles. Sampling a shell with weight $p^2 dp$ and integrating the massless energy inside each shell changes the light energy by less than 0.01% from the [saved distribution](handoff_gas.json). The small mass correction stays outside the gas. With zero W mass, no blocking and only the angular cut, the integral gives $n g^4\langle 1/p\rangle^2 (8/3)/(32\pi)$. The numerical check agrees to 0.03%.
- **Evolution.** Group the original 0.05 bins into bins of width 0.2 up to 16. For each incoming pair, integrate over the two polar angles by Gaussian quadrature. The outgoing energy is linear in the cosine of the azimuth, so the weight landing in each shell follows from an arccosine. Pair shell centers with equal total energy and average the weights over exchanges of labels and reversal. Use these same weights for gain and loss. The resulting initial rate agrees with the independent integral to 0.1%, and the initial slope of $D$ to 0.5%.
- **Accuracy.** Halving the bin width, doubling the angular order from 10 to 20, or raising the upper limit to 24 changes the reference 1% crossing by less than 0.001 in $x$. The runs conserve number and energy to better than $10^{-10}$ after binning. The code checks exclusion, nondecreasing entropy and cancellation of gain and loss at equilibrium.

Run `OPENBLAS_NUM_THREADS=1 python3 slope/hard_rate.py` from the repository root to regenerate [hard_rate.json](hard_rate.json). The entries under `grids` give starting rates and times with those rates held fixed. The table above uses `evolution`, where the collision terms change as the gas scatters.
