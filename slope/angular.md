# How quickly does weak charge stop flowing?

**Speculative.** In a nearly thermal gas, hard weak collisions reduce a small weak charge current quickly at first. A slower part survives. In the reference case, $T=1.50$ and $M_W^2=18.03$, the current falls to half in about 84,000 units of conformal time. After ten times the initial relaxation time, **0.52% of the current and 0.15% of its initial disturbance energy remain**. A single exponential would leave only 0.0045% of the current.

This is a test of the current carried by the particles. It assumes a homogeneous bath, a small disturbance and fixed masses. It does not say how fast a large charge fluctuation in [the grid calculation](fermions.md) becomes heat. The field can drive the current again. A collision that moves weak charge around must still conserve the charge.

## Which current?

Choose one direction of weak isospin and one direction in space. In [the plasma equations](current.h), $X$ measures charge and $Y$ measures its flow. For massless particles the flow depends on velocity. The [earlier drift calculation](drift.py) tracked a momentum difference and so gave more weight to higher momenta. All these particles move at the same speed.

Take a Fermi–Dirac gas $f(p)=1/(e^{p/T}+1)$. A brief weak electric field changes the distribution by a quantity proportional to

$$
\delta f_i=s_i f_i(1-f_i)\,\psi(p_i)\,\hat v_{iz},\qquad \psi(p)=1.
$$

Here $s_i$ is twice the weak charge $T^3_i$, and $\hat v_{iz}$ is the component of the unit velocity along the field. The constant radial profile follows from $-T f'=f(1-f)$. The directional dependence is the dipole, or $\ell=1$, of the distribution. [Bödeker, Eqs. 6–8](https://arxiv.org/pdf/hep-ph/9801430#page=5) describes the angular current, its source and its energy for soft gauge fields. We compute just a subset of the collisions.

## How many reactions?

Start with [the same W exchange](hard_rate.md) in both directions. We use one helicity per state, two massless quark generations, three colors, three lepton families and their antiparticles. We neglect mixing, strong interactions and differences of flavor masses. One choice of **disjoint** reactions uses the 36 light states exactly once.

- The direct reaction $\nu_\mu e^-\leftrightarrow\mu^-\nu_e$ and the charge conjugate of $\nu_\tau e^-\leftrightarrow\tau^-\nu_e$ use eight states.
- For each color, $u+s\leftrightarrow d+c$ and its charge conjugate use eight states. The three colors give 24.
- The remaining four form $\nu_\tau+\bar\nu_\mu\leftrightarrow\tau^-+\mu^+$. This crossed reaction has a different angular weight.

Each direct reaction uses a different pair of weak doublets. With $z=-t/s$ and the usual scattering invariants $s,t,u$, use

$$
\frac{d\sigma_{\rm direct}}{dz}=\frac{g^4 s}{16\pi (M_W^2+s z)^2},
\qquad
\frac{d\sigma_{\rm crossed}}{dz}=(1-z)^2\frac{d\sigma_{\rm direct}}{dz}.
$$

The first formula is the massless left-handed target result from [Gandhi and co-authors, Eq. 17](https://arxiv.org/pdf/hep-ph/9512364#page=19). Crossing exchanges $s^2$ for $u^2$ in the squared amplitude. The integral without cuts agrees with [Barenboim and co-authors, Eq. 22](https://arxiv.org/pdf/hep-ph/0412122#page=7). The mixed flavors exclude a neutral annihilation diagram.

There are eight direct groups and one crossed group, each with four states. For equal initial currents per state, both the initial rate and the time response get weights $8/9$ and $1/9$. This differs from letting **each** state scatter off eight partners. Counting every distinct pair among nine matter doublets, and separately every pair among nine antimatter doublets, gives eight direct partners per state in a weak-only model. Keeping just pairs from different groups among the three lepton doublets, three first-generation quark doublets and three second-generation quark doublets gives six partners each. With $d$ equivalent direct partners and no crossed reactions the common direct collision operator is multiplied by $d$. Use its response at $d$ times the elapsed time. Do not multiply the disjoint result by eight.

## How much current survives?

We use the conformal units of [the hard scattering test](hard_rate.md), with energies in $H_{\rm end}/a$ and $g=0.55$. Keep $1/4<z<3/4$ and both $\sqrt{-t}$ and $\sqrt{-u}$ above $2m_D$, taking $m_D^2=1.27036$ from the last particle sample. The W mass squared is 18.03 for the mean, 0.785 for the last sample and 100.89 for the heavy case. The tight case uses the heavy W and a $3m_D$ cut. These fixed scales allow a comparison with [the older drift test](drift.json). An extra test uses the screening from just the 36 thermal states, $m_D^2=3g^2T^2/4$, with the mean W mass squared.

All rates below are in **millionths per unit conformal time**. The 36-state column gives the initial fractional loss rate $\Gamma$ for the disjoint choice above. The last two columns give the fractions remaining at time $10/\Gamma$, a different elapsed time for each row.

| $T$ | Case | Direct | Crossed | 36 states | Current | Disturbance energy |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1.30 | Mean | 5.79 | 2.05 | 5.37 | 0.92% | 0.36% |
| 1.30 | Tight | 0.537 | 0.176 | 0.497 | 6.27% | 3.50% |
| 1.50 | Mean | 9.14 | 3.28 | 8.49 | 0.52% | 0.15% |
| 1.50 | Last | 36.2 | 13.9 | 33.7 | 0.48% | 0.084% |
| 1.50 | Heavy | 1.16 | 0.390 | 1.08 | 1.40% | 0.46% |
| 1.50 | Tight | 1.04 | 0.347 | 0.963 | 3.82% | 1.92% |
| 1.50 | Thermal screening | 9.59 | 3.44 | 8.91 | 0.28% | 0.024% |
| 1.65 | Mean | 12.1 | 4.38 | 11.3 | 0.38% | 0.086% |
| 1.65 | Tight | 1.57 | 0.528 | 1.45 | 2.71% | 1.26% |

For example, the direct rate in the reference case would be $7.31\times10^{-5}$ with eight partners per state. Those direct reactions leave 0.24% of the current after ten of their own initial relaxation times.

## The collision calculation

In reaction order the isospin signs are $(+,-,-,+)$ up to overall reversal. Reversing the sign of the outgoing legs gives the velocity change in the linearized collision form,

$$
\boldsymbol\Delta=\psi_1\hat v_1-\psi_2\hat v_2+\psi_3\hat v_3-\psi_4\hat v_4.
$$

Write $dP=d^3p/(2\pi)^3$. For one reaction the initial rate for a common radial profile is

$$
\Gamma[\psi]=\frac{\int dP_1 dP_2\,(1-\hat v_1\cdot\hat v_2)\,d\sigma\,
 f_1 f_2(1-f_3)(1-f_4)\,|\boldsymbol\Delta|^2}
 {4\int dP\, f(1-f)\psi^2}.
$$

Linearizing gain and loss at detailed balance gives one copy of $\Delta_z$. Taking the moment of the change on all four legs gives the second. This counts each distinct reaction once, including its inverse. See [Arnold, Moore and Yaffe, Eq. 2.24](https://arxiv.org/pdf/hep-ph/0010177#page=20). The common directional factor $1/3$ cancels. For $\psi=1$ the denominator is $T^3/3$.

[The code](angular.py) builds the radial collision matrix for the whole dipole sector excited by this disturbance. Exchanging both initial and both final labels together, or reversing the reaction, leaves the collision measure unchanged. The charge signs then either stay fixed or all reverse. This closes the equations on one radial profile per four-state group. In each sample we accumulate every product of two radial bin indicators weighted by the corresponding signed velocity dot product. The thermal norm in the denominator supplies the metric. Diagonalizing gives rates $\lambda_i$ and weights $w_i$ equal to the squared overlaps with the initial constant profile after normalization.

With no applied field or spatial gradients, the normalized current is $R(t)=\sum_i w_i e^{-\lambda_i t}$. The quadratic free energy of the disturbance is proportional to the squared norm of the evolving profile. Its remaining fraction is $R(2t)$. It includes energy in distortions that no longer contribute much to the measured current. In general $R(2t)\ge R(t)^2$. The initial loss rate of this free energy is $2\Gamma$.

For a spatially uniform sinusoidal force, the real part of the current response after removing the source normalization and multiplying by $\omega^2$ is $\sum_i w_i\lambda_i\omega^2/(\omega^2+\lambda_i^2)$. At the test frequency $\omega=m_D/\sqrt3$ using the saved screening scale, it agrees with $\Gamma$ to better than one part in a million. This is a comparison for a prescribed drive. It does not give the damping time of a coupled field and plasma mode.

**There is no positive lower bound on all relaxation rates in this model.** If both transfers must exceed $q_{\min}$, then $s\ge2q_{\min}^2$. For a very soft particle of momentum $p$, its partner must have $k\ge q_{\min}^2/(2p)$ because $s\le4pk$. Such partners become exponentially rare. To see this in the rate formula, take a profile supported below $\epsilon$. Bound $|\Delta|^2$ by $4\sum_i\psi_i^2$ and use detailed balance to put the soft leg first. Its collision rate then vanishes as $\epsilon$ goes to zero. The continuum spectrum reaches zero. Slow modes can carry little of the original current, and the smallest computed eigenvalue depends on the grid.

## Checks and limits

The calculation uses eight scrambled Sobol samples of $2^{18}$ points each and 169 radial bins. A coarser run with 85 bins and a quarter as many points per sample changes the initial rate by less than 0.004%, the half-time by less than 0.03% and the current fraction at $10/\Gamma$ by less than 0.0005. The very late tail is less well resolved. The code checks that a common momentum boost leaves the collision term zero. It also checks detailed balance, the crossed cross section and positivity of the collision matrix. Keeping just the first leg in the moment and using reaction symmetry reproduces the direct projection to 0.001%. Returning to $\psi=p/T$ reproduces the five matching [drift rates](drift.json) within 0.2%.

We have computed a linear response for one weak charge direction. The gas at the end of the field run is far from equilibrium. Soft interactions, gluons, other charges, spatial transport and the continuing growth or decay of the gauge fields can change the response. The missing soft processes in particular could change the slow tail. No fraction of the original field energy going into heat follows from this test.

Run `OPENBLAS_NUM_THREADS=1 python3 slope/angular.py` from the repository root to regenerate [angular.json](angular.json).
