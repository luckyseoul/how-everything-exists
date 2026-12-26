# Can the decay products slow the Higgs enough?

**Speculative.** We let the decay products push back on the Higgs in the [nine-channel test](thermal.md). Even a gas made entirely of hypothetical tops delays the large excursion by only about 0.02 in $x=\ln(a/a_{\rm end})$. No run supplies a heat estimate. This tests sensitivity to one source of screening, the positive Higgs mass correction from a gas of fermions.

## Results

The first crossing is when any cell reaches the zero of the fitted quartic, $\mu_0=8.414\times10^{13}$ GeV. The stop is at $4\mu_0$. The mass column is the squared gas contribution in conformal units at the first crossing.

| Gas, states | $y$ | Maximum step | Crossing in $x$ | Stop in $x$ | $M_{\rm gas}^2$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| No response, 90 | 0.0 | 0.01 | 1.5818 | 1.6759 | 0.0000 |
| Light, 90 | 0.03 | 0.01 | 1.5836 | 1.6775 | 0.0042 |
| Light, 90 | 0.03 | 0.005 | 1.5832 | 1.6771 | 0.0042 |
| All tops, 12 | 0.5 | 0.01 | 1.6053 | 1.6962 | 0.0253 |
| All tops, 12 | 0.5 | 0.005 | 1.6053 | 1.6963 | 0.0253 |

In the all-top case at step 0.01 the negative curvature term at crossing is $-0.226$. A bound that neglects the top mass would allow a gas correction as large as 0.792. The actual response in this model is only 0.0253. The large Higgs field makes the fermions heavy. The gas energy at crossing is 66.11 in comoving units, with 39.13 from damping and 26.98 from reversible work. The latter is unavailable as a separate source of heat.

The zero-coupling control reproduces the earlier nine-channel crossing, stop and transferred energy. Halving the step changes the stop by less than 0.0004 in both gases and reduces the work discrepancy. Independent numerical quadrature checks the analytic energy and its derivative. The largest discrepancy in the energy deposited per step is below $10^{-12}$ relative to the larger of one and the target gas density.

## The deliberately extreme gas

Use the original [171.3 GeV trajectory](repeat.json), $\xi=5$, seed 73, $48^3$ cells and $g_2=0.55$. As before, damp the gauge and Higgs angular momenta with a nine-channel width. Start with an empty gas. At each damping step, put all the removed energy into a uniform gas of fermions. Fill all states in order of increasing comoving momentum up to $P$. For fixed field amplitude and gas energy, filling in this order gives the largest possible mass response among free distributions with occupation at most one. The response per unit energy decreases as $1/E_p^2$.

Let $S=\langle |\chi|^2\rangle$, $E_p^2=p^2+y^2 S/2$ for Yukawa coupling $y$ and $d$ available states. The comoving gas energy density and its contribution to the squared Higgs mass are

$$
 R(P,S)=\frac{d}{2\pi^2}\int_0^P p^2 E_p\,dp,
 \qquad
 M_{\rm gas}^2=2\left.\frac{\partial R}{\partial S}\right|_P
 =\frac{d y^2}{4\pi^2}\int_0^P\frac{p^2}{E_p}\,dp .
$$

We add $-M_{\rm gas}^2\chi$ to the field acceleration. Between damping steps the upper momentum $P$ stays fixed and the changing particle mass permits reversible energy exchange with the field. At each damping step we hold $S$ fixed and solve $R(P_{\rm new},S)=R(P_{\rm old},S)+\Delta K$ for the positive root. Here $\Delta K$ is the kinetic energy density removed. The full Hamiltonian includes $R$ once. We check its change against the explicit work by the background as in the gauge test.

## Limits of this check

The mass response is maximal **at a given gas energy and field amplitude**. It cannot bound an evolving system with different production, scattering, spatial structure or energy transfer. Assigning all daughters to top states ignores the decay thresholds. Even the light gas uses the same large coupling for every state. We do not enforce blocking at production or solve the quantum dynamics, and use a zero-temperature distribution by construction. Neither a thermal bath nor physical vacuum decay follows from these tests.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 python3 slope/screening.py` from the repository root. The [script](screening.py) compiles the [lattice solver](thermal_su2.c) with a separate [gas extension](screening.h) and regenerates [the records](screening.json). The ordinary gauge solver excludes this extension.
