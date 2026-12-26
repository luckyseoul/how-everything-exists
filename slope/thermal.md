# What happens before the proposed 171.3 GeV bath?

**Speculative. The original heating estimate fails this test at ξ = 5.** Weaker couplings pass it. See [weak.md](weak.md). On the [saved Union3 trajectory](repeat.json) at ξ = 5, seed 73 finished in the [scalar model](lattice.md). Adding the weak SU(2) gauge fields sends the Higgs into the negative part of its fitted self-interaction well before the interval used to estimate the heat. The excursion persists when energy can pass to a model of decay products. This calculation cannot establish physical vacuum decay or rule out a rescue by other interactions.

## Following the field

Use $x=\ln(a/a_{\rm end})$. We fix the original background, Higgs mass 125.2 GeV and top input 171.3 GeV. In this approximation the running quartic first vanishes at $\mu_0=8.414\times10^{13}$ GeV, where $\mu=\sqrt{H^2+h^2}$. We record the first sample where **any** cell crosses this scale. The standard runs stop 10% above it. No stopped run supplies a heat estimate.

| Test | First crossing in x | Stop in x |
| --- | ---: | ---: |
| 48³ cells, seed 73 | 1.5846 | 1.6062 |
| Half step | 1.5846 | 1.6062 |
| 64³ cells, same box | 1.5864 | 1.6079 |
| Seed 11 | 1.5562 | 1.5771 |
| Seed 19 | 1.5542 | 1.5734 |
| Nine decay channels | 1.5827 | 1.6044 |
| Nine channels, half step | 1.5818 | 1.6035 |

Changing the initial high-frequency cutoff from 3.6 to 3.2 or 4.2 also gives crossings. This changes the random draws. Varying the weak coupling from 0.50 to 0.60 moves the first crossing from 1.603 to 1.572.

A [scalar control](stability.md) shows that a transient crossing need not be fatal. We therefore ran the gauge calculation farther. With 48³ cells, seed 73 reaches **four times** the first zero scale by $x=1.6782$ with no decays and $x=1.6759$ with the nine-channel loss model below. A smaller box with 24³ cells reaches that threshold at 1.7050 and 1.7047 on successive time grids. The old heat estimate uses $2.5<x\le 2.8$. We have no verified state for that interval once the weak fields are included.

The nearly uncoupled control at $g_2=10^{-5}$ reaches $x=2.8$ with comoving energy 196.02, close to the scalar result 196.04. Near $x=1.402$ the gradient energy is 74.51 in that control and 47.23 with $g_2=0.55$. The root mean square of the rescaled Higgs field $\chi=ah/H_{\rm end}$ rises from 15.10 to 22.72 across the same comparison. The new fields change the Higgs growth while it is happening.

For seed 1083, selected in the [scalar stress test](stability.md), the nearly uncoupled control reaches twice the zero scale at $x=1.6828$. The weak gauge fields at $g_2=0.55$ bring that forward to $1.5809$, or $1.5799$ at half step. The first crossings with those fields occur at $1.4896$ and $1.4885$. We cannot use a selected seed to estimate the frequency of such events.

## Gauge and energy checks

[The solver](thermal_su2.c) evolves the four real components as a complex doublet. It also evolves three interacting gauge fields on compact SU(2) links in temporal gauge. See [Enqvist, Nurmi, Rusak and Weir](https://arxiv.org/abs/1506.06895), Appendix A, for the lattice formulation. We use our own transition, initial state, time integrator, scalar stencil and running interaction.

- Use the [scalar initialization](lattice.py), subtract the global angular velocity required to make the total charge zero, start the links at the identity and solve the periodic Poisson equation for longitudinal electric fields. There are no initial transverse gauge waves. The charges and currents of the inhomogeneous Higgs source the gauge fields.
- If the link $U$ evolves as $U'=wU$ in quaternion notation, the electric term per link is $2|w|^2/(g_2^2 d^2)$ at spacing $d$. The magnetic term per square is $4(1-\operatorname{Re}U_{\square})/(g_2^2 d^4)$. The scalar gradient combines one-link and two-link transported differences with coefficients $4/3$ and $-1/12$ at the same denominator $2d^2$. Differentiating the same terms gives the scalar force and gauge current. Link updates exponentiate the angular velocity.
- At each step we check Gauss's law and the change of the total conformal Hamiltonian against the explicit work from the background and running quartic. Energy removed by damping goes into a separate reservoir. In the reference run the largest work discrepancy divided by peak absolute comoving energy is 0.104%, falling to 0.026% at half step.
- We choose $g_2=0.55$. A one-loop estimate from [Buttazzo et al.](https://arxiv.org/abs/1307.3536), equation 58 and Appendix B, gives about 0.546 at the end-of-inflation Hubble scale. We keep this coupling fixed. The default time step is at most 0.02 in conformal units. The box has comoving side 32 in inverse end-horizon units.

## Can decays intervene?

The gauge evolution above is classical. For a separate stress test, take the [tree-level decay width](https://arxiv.org/abs/hep-ph/9309307) per light charged-current channel, $g_2^2 m_W/(48\pi)$. With $a m_W/H_{\rm end}=g_2\sqrt{\langle |\chi|^2\rangle}/2$, use the dimensionless damping rate

$$
 \gamma=N\,g_2^3\sqrt{\langle|\chi|^2\rangle}/(96\pi).
$$

We damp electric momenta and the angular part of the Higgs velocity by the same factor $e^{-\gamma\Delta\eta}$, preserving the Gauss constraint. We credit exactly the lost kinetic energy to free, relativistic daughters. This is a model for loss from the gauge sector. The width applies to on-shell particles at rest, while the lattice fields can be coherent and far from equilibrium. We try zero, half the nominal nine-channel rate, nine channels and twelve channels. The last opens even the heavy channels as a stress test. All reach the first stop. None computes the actual fermion spectrum.

The nine-channel run accumulates $\int\gamma\,d\eta=0.422$ by the first crossing. It deposits 40.62 in comoving energy density units $H_{\rm end}^4$ by the standard stop. Even crediting that final density throughout the run, the usual order-of-magnitude scattering estimate $\Gamma\sim\alpha_2^2 T$, $\alpha_2=g_2^2/(4\pi)$, gives only 0.0034 integrated collision times. We used $aT/H_{\rm end}=[30R/(106.75\pi^2)]^{1/4}$ for reservoir energy $R$. [Figueroa and Byrnes](https://arxiv.org/abs/1604.03905) discuss this estimate. This estimate assumes a bath. It cannot bound the earliest collective response or nonthermal scattering.

A separate Pauli check asks how large the direct Higgs mass correction could be in a spatially uniform gas of free daughters. For $d_f$ states with occupation at most one and Yukawa coupling at most $y$, the kinetic estimate obeys

$$
 \delta m_{\chi}^2=\frac{y^2}{2}\int\frac{d^3p}{(2\pi)^3}\frac{\sum f}{E_p}
 \le \frac{y^2}{2}\sqrt{\frac{d_f R}{2\pi^2}} .
$$

Use $E_p\ge p$ and fill the lowest momenta first. The maximizing massless sphere has $p_F^4=8\pi^2 R/d_f$. Even allowing 90 light states at $y=0.03$ gives at most 0.0062 in conformal mass squared at the nine-channel stop. The negative curvature term has magnitude 0.227 there. Giving the entire reservoir to 12 top states at $y=0.5$ would instead give a loose ceiling of 0.62. These are deliberately different hypothetical allocations. The latter does not establish that tops were produced. [Laverda and Rubio](https://arxiv.org/abs/2402.06000), Appendix A, discuss blocked perturbative channels. We omit direct quantum fermion production, inverse reactions, actual occupation factors in the widths and induced plasma masses. Those effects could change the result.

A separate [gas response test](screening.md) includes the cost of giving those fermions mass and lets them push back on the Higgs. Even filling only hypothetical top states delays the fourfold excursion by about 0.02 in $x$ on this trajectory.

## What if the scalar energy survived?

Only in that counterfactual, with all unconverted energy remaining invisible radiation, the original budget requires more than 94.03% visible conversion by the time the ratio is fixed. For exponential relaxation this takes 2.819 integrated decay times. We also estimate the available time from $x=2.8$ to the original equality time using a kinetic component scaling as $a^{-6}$ and both radiation components scaling as $a^{-4}$. The integrated $\alpha_2^2 T$ scale would then be about 2.9 million. The shortage is in the demonstrated early history, before that long interval.

## Scope and reproduction

The running quartic is an effective fit. Coupling it to classical gauge modes without quantum matching, changing the finite band, seeding the transverse modes differently, including hypercharge or treating fermions and screening dynamically can change the outcome. We do not infer a decay probability, a new top-mass limit or a new ΔN_eff from a stopped trajectory. Run `OPENBLAS_NUM_THREADS=1 python3 slope/thermal.py` from the repository root with GCC, NumPy and SciPy to regenerate [all records](thermal.json).
