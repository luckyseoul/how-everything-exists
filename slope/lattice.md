# Can the jolt make enough heat?

**Speculative.** It can put enough energy into a simplified Higgs field for some choices of masses and coupling. We have no calculation of how much reaches a thermal bath. A light top input helps in these tests. A precise critical mass would be unjustified. For the 171.3 GeV case see the later [stability](stability.md), [gauge](thermal.md) and [gas](screening.md) tests. These runs leave out the weak force. [The ones that include it](weak.md) are the ones to use.

## What we tried

We ran [25 tests](lattice.json) on the reference trajectory in [slope.json](slope.json), then repeated the reference grid calculation after adjusting the slope to the inferred heating. Masses in the tables are inputs to a fit for the self-interaction. Direct top reconstruction and a pole mass extraction need a common definition before either can be used as a probability distribution here.

| Example with one real component | E | Conditional ΔN_eff |
| --- | ---: | ---: |
| ξ = 2, top 171.1, Higgs 125.2 GeV | 0.53 | 43.49 |
| ξ = 6.5, same masses | 86.09 | 0.269 |
| ξ = 8, same masses | 221.18 | 0.105 |
| ξ = 8, fixed quartic 0.01 | 93.78 | 0.247 |
| ξ = 8, top 171.3, Higgs 125.2 GeV | stop | — |
| ξ = 8, top 171.3, Higgs 125.5 GeV | 242.53 | 0.096 |

Here $E$ is comoving energy in the [units of the radiation calculation](README.md). We assumed it all becomes visible radiation. If a fraction $f$ becomes heat and the rest stays in freely redshifting invisible waves, the result would be $C(D/E+1-f)/f$. With ξ = 8 and the first pair of masses, more than 93.8% must convert under that assumption to get below 0.30. Other fates for the energy change this test.

The five seeds at ξ = 8 give 221.18 to 235.70, or ΔN_eff from 0.098 to 0.105. Four interacting real components with the same masses and seed 73 give 641.59, or 0.036. The component count matters more than the numerical spread. These are simplified scalar models. Neither evolves the gauge bosons or fermions.

## Four components with higher top inputs

[The scan](window.json) changes the top input and coupling at Higgs mass 125.2 GeV. Entries are conditional ΔN_eff, with a target below 0.30. All rows in this table use the same expansion history and seed 73. The small margin at 0.301 is below the precision justified by the model.

| ξ | 171.2 GeV | 171.3 GeV | 172.5 GeV |
| ---: | ---: | ---: | ---: |
| 2 | 11.63 | 11.36 | stop |
| 3.5 | 1.202 | 1.055 | stop |
| 4 | 0.661 | 0.549 | stop |
| 4.5 | 0.386 | 0.301 | stop |
| 5 | 0.238 | 0.171 | stop |
| 5.5 | 0.153 | 0.099 | stop |
| 6 | 0.102 | 0.057 | stop |
| 6.5 | 0.070 | stop | stop |
| 8 | 0.027 | stop | stop |

On this fixed background at 171.3 GeV, ξ = 5 and 5.5 finish below the target for all three seeds. At ξ = 6 one of three runs stops, and at 6.5 all three stop. The middle example at 5.5 gives 0.0997 on a finer grid and 0.0973 in a later time window. At 172.5 GeV the finer test also stops. See the [retest with the distances refitted](sound.md) before using any of these cases. This is a finite scan. The stop records excessive field growth and the breakdown of the approximation. It cannot establish vacuum decay or exclude every coupling.

## Equations and limitations

[The Python driver](lattice.py) uses the smooth background from [radiation.py](radiation.py). Take $a_{\rm end}=1$, time in conformal units of $1/H_{\rm end}$, $q=aH/H_{\rm end}$, $\chi=a h/H_{\rm end}$ for the Higgs amplitude and $s=\chi\cdot\chi$. The force in [the kernel](lattice.c) is the gradient of

$$
 U=\tfrac12(6\xi-1)\frac{a''}{a}s+\tfrac14\lambda(\mu)s^2,\quad
 \mu^2=H^2+h^2,\quad \lambda=\lambda_0+b\log^2(\mu/(q_0 M_{\rm Pl})).
$$

The parameters follow [Laverda and Rubio](https://arxiv.org/abs/2402.06000), equations 5.1–5.4. This running quartic is an approximation near the instability scale. We extrapolate it over the simulated range and keep ξ fixed. The kernel differentiates the quartic as well as the explicit fourth power. We do not extrapolate the heating fit of [their earlier work](https://arxiv.org/abs/2307.03774) into this parameter range.

- Start linear Gaussian modes seven e-folds before the end of inflation. Evolve them to the end with the adiabatic initial condition, keeping the field and velocity correlations. Initialize a classical ensemble in a periodic cube. Omit the zero mode. Seed modes up to comoving wavenumber 3.6. The reference instability reaches about 3.09 in the linear equation.
- Evolve in three dimensions with a fourth-order spatial stencil and second-order leapfrog. Stop if the rescaled field magnitude reaches 1,000 or goes nonfinite. We do not evolve through that event.
- Average the conformal kinetic, gradient and quartic energies in the interval $2.5<\ln a\le 2.8$. Subtract the free energy of the same finite set of random modes. Track the Hamiltonian including the changing curvature term against the integral of its explicit time derivative. The maximum error is 0.021% of the reference energy.
- The reported heat proxy omits a nonminimal stress contribution. Its estimated late average, $(6\xi-1)(q\langle s\rangle'-q^2\langle s\rangle)/2$, is −0.74 in the reference run, compared with 221.18. It was −1.80 in the preceding window. This correction is stored separately.
- The default cube has 48 cells per side, length 32 and time step at most 0.04. With identical draws, 64 and 80 cells give 220.38 and 220.16. Halving the step gives 222.25. Doubling the box at fixed spacing gives 229.16. Changing the seed cutoff to 3.5 or 4.2 also changes the draws. The free conformal control returns less than 0.00001 in absolute energy.

The finite cutoff, classical initial fluctuations, omitted interactions and missing effect of the Higgs on expansion are physical uncertainties. Subtracting the initial free energy does not renormalize the interacting theory. A finite run cannot establish long-term stability. [Distance feedback](sound.md) tests another source of uncertainty.
