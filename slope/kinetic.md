# How much do W decays transfer?

**Speculative.** On the two [saved backgrounds](weak.md) at a top input of 171.3 GeV, this model puts about a third of the energy in light quarks and leptons by the end of the run. Even if all of that counted as heat, it would fall well short of what the history needs. It leaves time for other processes to act. The calculation ends at $x=\ln(a/a_{\rm end})=2.8$, long before radiation is meant to take over.

## Where the energy goes

Seed 73 on $48^3$ cells, box side 32. Energy densities are comoving, in units of $H_{\rm end}^4$. Take the same mean over $2.5<x\le 2.8$ as in [weak.md](weak.md).

| Curvature coupling ξ | All fields and particles | In fermions | Share in fermions | Share needed as heat | Largest field scale / first zero |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 124.29 | 36.32 | 29.2% | 96.1% | 0.434 |
| 4.5 | 292.80 | 96.89 | 33.1% | 92.9% | 0.606 |

The last column compares the highest scale reached in any cell with the first zero of the Higgs self-interaction. The ordinary start stays below it. The old ξ = 5 control crosses at 1.583 and reaches four times the zero at 1.677.

The minimum assumes the unconverted share remains as extra unseen radiation. For total energy $E$ and the saved density $D$ of other unseen radiation, it is $(1+D/E)/(1+0.3/\mathrm{LEFTOVER})$ with the [same entropy factor](slope.py). It changes slightly from 96.3% and 93.0% because the fields evolve differently during production. We held the expansion history fixed and did not refit the sky.

At ξ = 4 the empty-state rate would offer 135.44 units over the same trajectory. Blocking and the reverse process leave a net transfer of 36.55. At ξ = 4.5 those figures are 282.69 and 99.83. This compares the rates along the actual history. Removing blocking would change the history too. As particle masses fall, some energy flows back. The gas ends with 36.53 and 99.70, slightly above the interval means.

The pressure divided by density ends close to one third in both gases. Fast particles can do that without sharing energy like a hot bath. In fact the most crowded momentum states reach occupations above 0.9. A gas of free fermions in thermal equilibrium at zero chemical potential has occupations at most one half.

## What the calculation assumes

1. **A source.** Use the [SU(2) gauge lattice](thermal.md) with weak coupling $g=0.55$. Let $S$ be the mean squared rescaled Higgs field. Treat the electric and Higgs angular motion as a source of on-shell, unpolarized W decays. Use the [tree width](https://arxiv.org/abs/hep-ph/9309307) $9g^2 M/(48\pi)$ for three lepton and six color-counted quark channels, with $M=g\sqrt S/2$. We apply this charged-current rate to all three gauge directions. The actual lattice fields can be coherent and have a range of frequencies.
2. **Momentum.** Assign a common comoving parent momentum $P=1$ in end-horizon units and reduce the rate by $M/\sqrt{M^2+P^2}$. This is a trial value. For the two daughters use equal squared masses $m^2=y^2 S/2$, with a common trial Yukawa coupling $y=0.01$ measuring their interaction with the Higgs. Neglect mass corrections to the light-channel width. Boost opposite rest-frame momenta of magnitude $\sqrt{M^2/4-m^2}$, using 64 equally spaced midpoints in the absolute cosine of the emission angle. Put each particle in its momentum shell of width 0.05 and use the two shell energies to calculate the energy transferred per pair.
3. **Available states.** Start empty. With nine channels, both charges and two daughters, share the occupation among 36 light states, ignoring flavor mixing. Use the statistical factors of a [boson decaying into two fermions and the reverse process](https://arxiv.org/pdf/hep-ph/9810393#page=13), section V. For parent occupation $F$ and daughters $f_i,f_j$, the balance is $F(1-f_i)(1-f_j)-(1+F)f_i f_j$. Keep the term proportional to $F$, as for a highly occupied source. This gives $1-f_i-f_j$ times the empty-state rate. The part of the inverse rate independent of $F$ is omitted. The code integrates each pair update exactly at fixed source strength, reversing the angular order on alternate half steps.
4. **Energy and screening.** Scale the angular velocity and electric field together to remove only the energy the pairs accepted. The weak charge constraint then stays satisfied. At fixed occupations, use the [gas response](screening.md) for the actual distribution in the model. Each shell of number density $n_i$ and energy per particle $E_i=\sqrt{p_i^2+m^2}$ contributes $n_i E_i$ to the energy and $y^2 n_i/(2 E_i)$ to the positive squared Higgs mass. Feed that mass into the scalar force at every step. The peak corrections are 0.000279 and 0.000453. Changes in particle mass can return energy to the fields. Counting this gas energy and the energy lost by the fields separately would count the same transfer twice.

This is a kinetic test with a prescribed source. It evolves a distribution in momentum, averaged over space. It leaves out direct pair creation by an evolving Higgs, local charge currents, the collective gauge response of the plasma, collisions, and subsequent thermalization. The source and the common light mass are approximations. Adding the fractions from independent production calculations would ignore their effects on one another.

## Can the gas stop a large excursion?

We also ran the [deliberately enlarged starting patches](rare.md) on both final backgrounds, with the maximum time step halved to 0.01. The result barely moved. The light fermions give far too small a restoring force in this test.

| ξ | Imposed patch size | First crossing | Four times the zero | Same stop without decays |
| ---: | ---: | ---: | ---: | ---: |
| 4 | +14 | 1.4562 | 1.6026 | 1.6026 |
| 4.5 | +8 | 1.6088 | 1.7091 | 1.7106 |

Near $x=1.4$ the positive mass corrections are 0.000038 and 0.000048, against curvature terms of −0.419 and −0.487. Those are spatial averages or uniform terms. They cannot tell us how much plasma a single growing patch makes nearby. These imposed patches give no estimate of the probability of failure.

## How to check the calculation

For shell weight $w_i=36\int_i p^2\,dp/(2\pi^2)$ the number density is $w_i f_i$. A trial pair energy density $B$ gives a trial pair number $A=B/(E_i+E_j)$. Integrating the statistical factor as both states fill gives

$$
 \Delta n=(1-f_i-f_j)\frac{1-\exp(-r A)}{r},
 \qquad r=1/w_i+1/w_j .
$$

If both particles land in one shell, the occupation rises twice as fast and both blocking factors respond. Use $r=4/w_i$ there and add both particles. These updates count pairs exactly on the chosen energy grid. The code tests the one-shell and two-shell solutions, including backward flow, and checks the per-step gas transfer, the Gauss constraint, total energy against the background work, and $R-3p_{\rm gas}=S M_{\rm gas}^2$. Here $R$ is gas energy density and $p_{\rm gas}$ is gas pressure.

At ξ = 4.5 in a smaller box of side 16 on $24^3$ cells, the share in fermions was 32.924%. Halving the shell width and doubling the number of angles gave 32.923%. The peak occupation still moved from 0.912 to 0.998, so individual bins are less reliable. Halving the time step instead gave 32.970% and reduced the largest energy discrepancy from 0.170% to 0.042% of peak energy. Across the twelve tests the discrepancy stayed below 0.29%, the Gauss residual below $4\times10^{-12}$ and the transfer discrepancy below $4\times10^{-15}$ relative to the larger of one and the gas energy.

The bigger uncertainty is what motion to assign to the decaying W. In the small box, parents at rest gave 31.3% and $P=3$ gave 38.0%. At $P=1$, taking $y$ to zero gave 33.0%, and tripling it to 0.03 gave 32.2%. For the default small box, compare the final energy in each shell with that of a free Fermi–Dirac gas at the same mass and total energy, with zero chemical potential. Half the sum of absolute differences divided by the gas energy is 0.621. Matching that equilibrium spectrum would require redistributing about 62% of the energy.

Run `OPENBLAS_NUM_THREADS=1 python3 slope/kinetic.py` from the repository root. The [script](kinetic.py) adds the [pair updates](kinetic.h) to the [gauge solver](thermal_su2.c) in memory and writes [the records](kinetic.json). The small-box and stress records include binned energies and selected times. The lattice momentum cutoff and box size are separate issues from how finely we bin the daughters.
