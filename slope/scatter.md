# Can collisions get 93% of the energy into a hot gas?

**Speculative. Yes in some runs. We cannot yet say that the universe in this model gets there.** At ξ = 4.5 and a top input of 171.3 GeV, the gas can share energy long before enough energy has left the fields. The main uncertainty is how the Higgs, weak fields and plasma currents give up their energy.

In the first 48³ test the gas passes 93% at $x=10.12$, before radiation takes over at $x=11.62$. Here $x$ counts factors of $e$ in the expansion since the end of inflation. Two changes can reverse the answer. One is to keep only harder collisions that can drain the Higgs. The other is to run the field calculation longer before switching to the gas.

**Later check.** [Splitting the charge and current](dissipation.md) revealed a problem with both switch times. The simulated particles cannot carry the inferred response under the assumptions used here. The percentages below are conditional gas calculations. Do not take them as a prediction of the heat yield.

## What would count?

Use the [previous budget](fermions.md) for extra radiation. Let $E$ be the energy in fields and particles at the switch, $D=7.645$ the separate wave energy and $f$ the fraction of $E$ that becomes ordinary heat. All are comoving. Assume that whatever stays out of the gas redshifts like radiation and never shares the heat. With the entropy factor $C$ from [slope.py](slope.py),

$$
\Delta N_{\rm eff}=C\frac{D/E+1-f}{f},\qquad
f_{\min}=\frac{1+D/E}{1+0.30/C}.
$$

The 0.30 limit is the working cut used in this repo. It gives **92.995%** at the first 48³ snapshot. This includes visible bosons. Some of the energy in the fields could be radiation already. If it heats the gas later, it need not stay in the numerator. If it redshifts differently, redo the budget. Equality is a useful deadline for this test, not a fundamental cutoff on later heating.

Start with the [two simulated spectra](handoff_gas.md) for seed 73. At $x=2.8$ fermions carry 37.9% at the last step and 40.4% over the last interval. Use the last step throughout. Give the mass energy of 1.058 back to the Higgs when changing to massless particles. The gas starts at 37.47%, the Higgs at 47.25%, the weak fields at 10.18% and the collective charge and current at 5.10%. Holding just the current energy back leaves room for 94.90%. Holding the weak fields back as well puts the ceiling at 84.72%.

We evolve the spectra, including the inverse reactions. At each time we also compute the ideal gas with the same energy, one common temperature and zero chemical potentials. We look for agreement in both the energies and the numbers of particles. Let $y_{ai}$ and $q_{ai}$ count gas and ideal particles in group $a$ and momentum bin $i$. Compare

$$
D_E=\frac{\sum p_i|y_{ai}-q_{ai}|}{2 E_{\rm gas}},\qquad
D_N=\frac{\sum |y_{ai}-q_{ai}|}{2\sum q_{ai}}.
$$

Require both below 1% and the energy in each group within 2% of its ideal value. Also require the energy that overlaps the ideal spectrum, $f_{\rm gas}(1-D_E)$, to reach $f_{\min}$. This is a shape test. It cannot tag individual particles as thermal. The stricter test divides all three tolerances by ten. The solver finds the last sampled failure and refines the crossing that follows it. An excursion between samples can escape this test.

## Results

Three calculations ask different questions.

- **Can particles exchange momentum?** A [specific weak reaction](hard_rate.md) brings four lepton states within 1% of their fixed-number equilibrium by $x=7.19$, after 2.21 collisions per particle. Even the heavy W with tighter cuts gets there at 9.29. This is only 3.5% of the energy. The particle count stays fixed and the chemical potential remains large.
- **Can the gas take energy from the Higgs?** [Two tree diagrams](evaporation.md) give the rate for a Higgs quantum struck by a gluon to become a bottom quark pair. We first tested this separately in an already hot gas. Its rate depends strongly on the Higgs frequency and the gluon energies we can use.
- **Can the two happen together?** We put that Higgs reaction and weak decays into a model with six groups of particles. Its other scattering and splitting rates are estimates. The gluons start empty. They have to be made before this Higgs reaction can operate. We keep the weak current energy separate.

| 48³, switch at 2.8 | Gas at equality | First sustained pass in samples, $x$ |
| --- | ---: | ---: |
| Only collisions and splitting inside the gas | 37.47% | Fails |
| Allow weak decays too | 47.65% | Fails |
| Allow Higgs scattering instead of weak decays | 84.72% | Fails |
| Both, transfer cut $K=3$ | 94.90% | 10.123 |
| Both, $K=5$ | 94.90% | 10.577 |
| Both, $K=8$ | 81.92% | Fails |
| $K=3$, half the momentum spacing | 94.90% | 10.122 |
| $K=3$, half the field frequency | 94.90% | 10.979 |
| $K=3$, gas scattering and splitting 100 times slower | 94.90% | 10.799 |
| $K=3$, splitting alone 1,000 times slower | 94.90% | 10.177 |

At $x=8$ the reference gas already has $D_E=0.40\%$ but holds only 48.7% of the energy. At the pass $D_E=0.018\%$. The stricter test also passes at 10.123. At equality this case would give $\Delta N_{\rm eff}=0.237$ if the remaining energy stayed invisible. For $K=8$ the gas has an excellent thermal shape and too little energy, giving 0.727 on the same assumption. The cuts remove parts of the calculation. They do not tell us which rate nature uses.

## The cost of waiting

We [ran each box to both times](match_time.py) before starting the collisions. The late 48³ run follows the **same** seed, volume and spacing. The [share in charge and current](match_48.json) grows from 5.10% at 2.8 to 7.46% at 2.9 and 19.70% at 3.4. It already exceeds the allowed remainder at 2.9. The earlier 16³ and 24³ results alone would have mixed the effect of time with that of the volume. Those two share the smaller volume.

| Grid | Gas from 2.8, current held | Gas from 3.4, current held | Required release of late current energy | Gas from 3.4, slow release |
| --- | ---: | ---: | ---: | ---: |
| 16³ | 93.51% | 79.40% | 66.68% | 94.81% |
| 24³ | 96.13% | 83.25% | 58.65% | 95.64% |
| 48³ | 94.90% | 80.30% | 64.38% | 94.62% |

All gas shares here are at equality for $K=3$. The required release is a lower bound independent of the gas reaction rates. If a fraction $c$ of all energy is in the current at the switch, even complete conversion of everything else needs release of at least $\max(0,1-(1-f_{\min})/c)$ of that current energy. On the late 48³ run that is 35.36 of 54.92 energy units. There is a **second** assumption in the last column. We let collisions drain that energy from $x=9$ at one ten-thousandth of the lepton drift rate computed below. This fraction is a trial value.

For constant release rate $\gamma$ in conformal time, the required integrated rate is at least $\ln[c/(1-f_{\min})]$ when positive. The late 48³ run gives 1.032 over $2.263\times10^9$ time units, so $\gamma\ge4.56\times10^{-10}$. The [integration](scatter_channels.json) brackets the boundary. Setting the rate to 0.000078 times the lepton value leaves 92.845%, just below the local 92.982% target. A factor of 0.000080 gives 93.029% and passes just before equality. This fine distinction checks the arithmetic. The field calculation itself has larger uncertainties.

| 48³, switch and Higgs cut | No release | 0.0001 × lepton rate | 0.001 × lepton rate |
| --- | ---: | ---: | ---: |
| Early, $K=8$ | 81.92% | 87.29% | 90.48% |
| Late, $K=8$ | 75.97% | 91.84% | 98.38% |
| Late, $K=3$ | 80.30% | 94.62% | >99.99% |

In the late 48³ case less energy is still in the Higgs, 18.64% instead of 47.25%. Releasing the current can then matter more than opening the Higgs channel wider. Even using the heaviest W and the tighter cuts for the drift calculation, 0.001 times that reduced rate gives 96.25% in the late $K=3$ test. The early hard-cut failure survives rapid current release. We have no basis to pick the most favorable switch time.

## How we estimated the scale for current loss

[drift.py](drift.py) uses exactly the [four-state weak reaction](hard_rate.md), in a separate nearly thermal gas. Give the incoming neutrino and outgoing neutrino small drifts in one direction, the charged leptons the opposite drift. Use $\delta f_i=f_i(1-f_i)s_i u p_z/T$, with signs $(+,-,-,+)$ in reaction order. Linearize the initial loss of the signed momentum $\sum_i s_i\int p_z f_i\,d^3p/(2\pi)^3$. The forward minus reverse term brings down the signed momentum change a second time. After averaging directions,

$$
\nu=\frac{\int \frac{d^3p\,d^3k}{(2\pi)^6}
 f_p f_k(1-f_a)(1-f_r)\,v\,d\sigma\,|\boldsymbol\Delta|^2}
 {4\int\frac{d^3p}{(2\pi)^3}p^2 f_p(1-f_p)} .
$$

The outgoing energies are $a,r$. With $z=-t/s$, momentum conservation gives $\boldsymbol\Delta=2(\mathbf p_1-\mathbf p_4)$ and $|\boldsymbol\Delta|^2=4[(p-r)^2+s(1-z)]$. Each term in the denominator is $7\pi^2T^5/60$. At comoving temperature 1.3 use the mean squared W mass 18.03 from the first field run. Keep $1/4<z<3/4$ and both squared transfers above $4m_D^2$, where $m_D^2=1.27$. Eight scrambled Sobol samples of $2^{17}$ points give [a rate](drift.json) of $5.738\times10^{-6}$. Using the largest squared W mass and $9m_D^2$ gives $7.330\times10^{-7}$.

This is an initial slope of a momentum perturbation in four states. **We do not know the decay rate of the lattice current.** It includes charge, spatial structure and gauge fields coupled to that charge. We use $\gamma=\epsilon\nu$ for the loss of collective energy, with unknown $\epsilon$ including the conversion from momentum to energy relaxation. To test the consequence, move particles in the light group up one bin, with weights $y_i(1-f_{i+1})$ normalized to conserve energy, leaving their number unchanged. This prescription does not solve local charge transport. Holding the energy fixed and varying $\epsilon$ are sensitivity tests. We do not add the four-state collision rate on top of the other gas collisions.

## The collision model

[scatter.py](scatter.py) runs [the reaction kernel](scatter.cpp). All momenta and rates are in units of $H_{\rm end}/a$ and comoving energies in units of $H_{\rm end}^4$. Use six massless groups, pooling particles and antiparticles.

| Label | Contents | States |
| --- | --- | ---: |
| L | Light fermions from weak decays | 36 |
| T | Top and antitop | 12 |
| R | Remaining fermions, including bottom | 42 |
| H | Higgs | 4 |
| W | Weak gauge particles | 6 |
| V | Gluons and hypercharge | 18 |

This gives $g_*=106.75$. Only L and T are populated initially. Split each source bin between neighboring momenta $p_i=i\,\delta$, then correct the two moments with a bounded linear weight to preserve both number and massless energy. The lowest bin is at $\delta$, usually 0.5. The highest is at 32. Occupation $f_i$ is number divided by $d\,\delta p_i^2/(2\pi^2)$ for $d$ states. Use $b_i=1-f_i$ for fermions and $1+f_i$ for bosons.

**Gas collisions.** For $i+j=k+l$ the two-body rate for an ordered quartet of bins is

$$
\frac{m g^4\delta^4}{128\pi^5}\min(i,j,k,l)
(f_i f_j b_k b_l-b_i b_j f_k f_l).
$$

Here $g=0.55$. The common range of total momentum of the two pairs has length $2\delta\min(i,j,k,l)$. Summing the minimum over all allowed outgoing bins without an upper cutoff gives $ij$, recovering $\sigma v=g^4/(32\pi p_i p_j)$ for distinguishable particles with constant squared amplitude $g^4$. We set the effective multiplicity $m$ to the smallest state count in the reaction. Divide by two for each identical pair and again for elastic channels whose reverse is separately enumerated. The 12 choices in the code allow elastic collisions, pair conversion and exchanges between groups.

**Changing the particle count.** Let a parent of momentum $p_i$ split into a lower momentum particle of its group and a V, or a W for the H and W groups. Choose a rate $\alpha^2\sqrt{n_{\rm gas}/(118p_i)}$, with $\alpha=g^2/(4\pi)$ and 118 the sum of state counts. Share it uniformly among the $i-1$ partitions. Include joining with the same weight, using $f_i b_j b_k-b_i f_j f_k$. The plasma is assumed to enable these processes. [Arnold, Moore and Yaffe](https://arxiv.org/abs/hep-ph/0209353) describe why both types of process matter. [Kurkela and Mazeliauskas](https://arxiv.org/abs/1811.03068) distinguish equilibration of momenta and of species. Our multiplicities, amplitudes and splitting rates are simplified choices. We do not compute the full screened gauge collision kernel or the interference of repeated emissions.

**Energy from fields.** Replace each field pool by highly occupied rest quanta with trial energy $M=1$, kept fixed in comoving units. This discards the distribution of frequencies, directions and phases. The inverse term includes stimulated return to that mode. Spontaneous creation of a single coherent mode is neglected.

- The [Higgs reaction](evaporation.md) uses the gluon share $16/18$ of V and the bottom occupation of R. Use its differential cross section with $g_s=0.6872$ and $y_b=0.00844$. Integrate the angular factor $1/(1-\cos^2\theta)$ across each outgoing bin. Multiply by the number of Higgs quanta and $f_g(1-f_b)(1-f_{\bar b})-(1+f_g)f_b f_{\bar b}$. Keep $p_g>4T_*$, $|\cos\theta|<0.5$ and $\min(-t,-u)>K g_s^2 T_*^2$. The fixed scale $T_*=[30E/(\pi^2g_*)]^{1/4}$ includes all stored energy. It can suppress early reactions more strongly than a scale set by the gas alone.
- For the weak fields use the [same tree width](kinetic.md) $9g^2 M/(48\pi)$ with daughters in L at $M/2$. The loss factor including inverse decays is $1-2f_L(M/2)$. This assumes that the modes can decay. Effective masses in the medium could block them.
- In a separate [contact model](scatter_contact.json), each rest mode collides with a fermion. Use $H_0+T\leftrightarrow T+V$ and $W_0$ or a collective quantum plus L going to L and W, with the inverse included. Use $\sigma=g^4/(32\pi Mp)$ and a uniform daughter energy on $[M/2,M/2+p]$. These choices make transfer fast. The gas passes at 6.75, or 6.72 with finer bins. Holding 10% of all initial field energy back still allows 93.75%. Holding 15% leaves only 90.62%. Without gas two-body exchange almost all energy transfers but $D_E=39\%$.

There is an exact failure in the contact model **without splitting or joining**. Every reaction then conserves the total number including the three rest modes. Reaching the target would put at least $29.969+(f_{\min}-0.374735)E/M=183.92$ particles per unit volume into the gas. Even at the full energy the ideal gas on this grid has only 54.73. Thus $D_N\ge1.18$. This argument does not apply to a gas with number-changing reactions.

**Time and checks.** Take the kinetic normalization from the [original trajectory](weak.json). For $h=H_{\rm end}/M_{\rm Pl,red}$ use $A=h^2 E_{\rm old} e^{2x_{\rm old}}/3$, $B=h^2(E+D)/3$ and $d\eta=a\,da/\sqrt{A+B a^2}$. Stop at $a^2=A/B$ when kinetic energy equals all radiation. For the 48³ tests that is slightly earlier than the old visible-only deadline. This assumes all the energy pools dilute as radiation after the switch.

Use an implicit variable-step BDF solver with an analytic Jacobian. Sample 501 logarithmically spaced times plus the endpoints and any onset of current release. [Checks](scatter_checks.json) compare the optimized sum with direct enumeration, the derivatives with finite differences, and the thermal Higgs rate with an independent integral. The last agrees within 0.04%. Halving the bin size, lowering the cutoff to 24 or changing relative tolerance from $10^{-7}$ to $3\times10^{-7}$ moves the early reference crossing by less than 0.002. These checks concern the numerical scheme. They cannot remove uncertainty about the input fields or the collision model.

## Reproduce

From the repo root with NumPy, SciPy, gcc and g++ supporting C++17, run the following. The first two lines of Python repeat the field simulations. Skip them to use the saved spectra.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 slope/handoff_gas.py
python3 slope/match_time.py
python3 slope/hard_rate.py
python3 slope/evaporation.py
python3 slope/drift.py
python3 slope/scatter.py
python3 slope/scatter_checks.py
python3 check.py
~~~

The next test is to let the particles collide while the spatial fields still evolve. Resolve the current and charge separately, conserve local charge and track the same energy into the spectra. Check whether the answer loses its dependence on the switch time. No new sky fit, stability limit or survival probability follows from these runs.
