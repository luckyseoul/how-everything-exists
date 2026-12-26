# Can weak collisions return the missing 64.4%?

**Speculative. The simplified gas clears the target. The expanding field calculation leaves it open.** At ξ = 4.5, a top input of 171.3 GeV and seed 73, the [late 48³ grid](moment_grid.md) assigns 54.92 units of energy to weak charge and current. With the particle distribution it uses, [the limit is 18.97](current_limits.md). The calculation has already left the range in which we can interpret that energy as motion of those particles.

We derived the part of the current loss due to hard collisions that exchange weak charge. At the late snapshot the initial loss rate for a small current driven by an electric impulse is **0.21 times the expansion rate**, or 0.000529 per unit of conformal time. The [integral](weak_rate.json) uses the actual particle spectrum. With the field driving switched off, the gas reaches 95.45% in the test that holds charge energy fixed. With the fields moving and the cost of screening included, a smaller grid releases **17.8%** of the charge and current energy by $x=4.5$. The grid lacks the information needed to assign a unique rate to the physical current.

## What has to come back?

Here $x=\ln(a/a_{\rm end})$ measures expansion since inflation ended. Keep the [radiation budget and tests for a hot gas](scatter.md) unchanged. At $x=3.4$ the large box has 278.77 energy units in particles and fields. The separate gravitational waves use up part of the allowance for extra radiation. At most 19.57 of the 278.77 can stay out of the hot gas.

| Quantity at the switch | Energy |
| --- | ---: |
| Weak charge | 12.68 |
| Weak current | 42.24 |
| Minimum needed from the two together if everything else converts | 35.36 |

This requires **64.4% of their sum**, or **83.7% of the current alone** if the charge energy stays put. Local collisions conserve charge. The [electric field can move it](active_modes.json).

The 35.96 units above the particle limit are close to the 35.36 we need. **We cannot credit those 35.96 as heat.** A realistic current would change how much energy the fields give up in the first place. The discrepancy appears on all three grids. Even at the earlier switch at 2.8, parts of the box already require too many carriers. The [spatial test](moment_grid.md) also finds that the current varies about as rapidly in space as the particle waves. The response assumes much slower variations.

## With the fields moving

We added collisions to the [expanding grid](live_current.py). The [48³ run](live_current.json) through $x=3.4$ transfers 3.59 units by collisions. The energy in charge and current is still 53.67, compared with 54.92 without collisions. This exceeds even the looser limit of a quarter of the light gas energy, $91.92/4$. On the small box the transfer is 4.23 on 16³ and 2.74 on 24³. On 16³, quadrupling the collision samples gives 4.23 and halving the time step gives 4.18. Grid dependence matters more than those numerical changes.

An [extended 16³ run](current_long.json) with collisions from the start transfers 66.61 units by $x=4.5$, or 66.30 with half the time step. That sounds like more than enough. But the fields keep feeding the current. There is another problem. As the gas heats up, its screening mass falls. Holding the physical charge and current unchanged then increases the energy assigned to them. The original solver tracks this as work. Unless something pays for it, counting all the transfer as new heat overstates the gain.

### Starting from identical fields

We [switched on collisions](current_pair.py) just after $x=3.4$ in the smaller 16³ box. All cases start at the same step, $x=3.39996$, with 53.97 in charge and current. We compare the change in this sum with the cumulative transfer into particles. A negative release means the sum grew. The tighter cut requires both momentum transfers to exceed $3m_D$ in magnitude, up from $2m_D$.

| Screening and collisions | Into the gas from current damping | Charge and current left at 4.5 | Net release |
| --- | ---: | ---: | ---: |
| Fixed, collisions off | 0.00 | 60.45 | -12.0% |
| Fixed, standard cut | 58.01 | 36.61 | 32.2% |
| Fixed, tighter cut | 48.13 | 40.82 | 24.4% |
| Changing, collisions off | 0.00 | 60.85 | -12.7% |
| Changing, external work | 63.86 | 44.04 | 18.4% |
| Changing, work paid, collisions off | 0.00 | 60.73 | -12.5% |
| Changing, work paid, standard cut | 39.14 | 44.38 | 17.8% |
| Changing, work paid, tighter cut | 30.05 | 47.64 | 11.7% |

The [matched controls](current_pair.json) keep the response mass fixed or allow it to follow the gas. Even with the response fixed, the scattering cut follows the gas. In the fixed case collisions transfer 58.01 units to particles while the store falls by 17.36. The remaining 40.65 comes from exchange with the evolving fields, including the effect of pair production and small numerical errors. With changing screening the original method adds 23.33 units of external work. We exclude that run from any claim about heat.

This box would need about 66.6% of its initial store back under the same radiation budget. The 64.4% target belongs to the larger box. The time interval is also short. For example, using the fixed case's measured $\int\nu\,d\eta=0.841$ with charge held fixed and the drive removed would return 62.5% of the initial sum. The actual fixed case returns 32.2%. Even the simplified large-box calculation below reaches the target only after $x=4.5$. These field runs end well before radiation takes over. We do not extrapolate them to equality.

### Paying for changes in screening

In a [separate test](screening_cost.py), require each transfer after the switch to cover its own change in the energy of charge and current. This is an energy accounting choice. The simulation still uses a uniform gas.

Let $C=E_X+E_Y$ before a collision step, $G$ the gross energy removed from the current and $U$ the amount delivered to the gas. For the fixed bin weights in that step, heating lowers $m_D^2$ by the fraction $\alpha U$. For bin counts $n_i$, occupancies $f_i$, momenta $p_i$, single particle energies $e_i$ and weights $w_i=n_i(1-f_{i+1})$, the coefficient is

$$
\alpha=\frac{\sum_i w_i(1/p_i-1/p_{i+1})}
{(\sum_i n_i/p_i)\sum_i w_i(e_{i+1}-e_i)} .
$$

Hold the remaining physical charge and current fixed during this change. Conservation requires

$$
U+\frac{C-G}{1-\alpha U}=C,\qquad
U=\frac{2G}{1+\alpha C+\sqrt{(1+\alpha C)^2-4\alpha G}} .
$$

Use the smaller root, continuous at $G=0$. The normalization change costs $G-U$. It is already paid, so we subtract it from the external work counter.

Pair production also changes screening. After each pair update we measure the signed change $W$ in collective energy due solely to resizing. We debit $W$ from the same kinetic energy $K$ used for weak decay. Multiplying the electric field, angular Higgs momentum and charge variable together by $\sqrt{1-W/K}$ preserves the local Gauss constraint. A negative $W$ credits this energy back to those degrees of freedom. This is one prescription for where the work goes. It does not derive that partition from a microscopic collision.

In the [standard run with those costs paid](screening_cost.json), collisions remove 67.05 units before the screening change. That change costs 27.91, leaving 39.14 for the gas. The separate signed work from pair production is -12.25. The charge and current store falls by 9.59 units, or **17.8%**. The difference between the 39.14 delivered to particles and the 9.59 net drop is 29.55 units. This includes the pair adjustments and all other exchanges. With current damping off the same store grows by 6.76. The two final stores therefore differ by 16.35 units. These runs leave less than 0.000001 unit of external screening work after the switch. The total energy in the standard run changes by 0.0021 out of 262.43 over this interval. Earlier work remains in the starting state.

## Deriving a rate for the current

We can calculate the contribution of a set of weak collisions to a small current. Two pieces of information are missing for a unique physical rate. The simulation saves a distribution averaged over directions and only two moments of its dependence on weak charge. Many ways of distributing the current over particle energies give those same moments. Also, the computed fields vary too quickly in space and are too large for the expansion used to derive the moments.

Use the [charged-current reaction](hard_rate.md) between two different weak doublets, including the reverse reaction. In each of the matter and antimatter sectors pair all nine doublets with one another. There are three lepton families and two quark families in three colors. In this approximation each doublet has eight partners. We neglect flavor mixing and other interactions. We use the same coefficient for each weak direction by symmetry in the model with equal weak masses and equal spectra in the doublet. The [angular calculation](angular.md) also tests disjoint sets of reactions.

A brief electric impulse on an isotropic gas changes the distribution in proportion to the momentum derivative. This is the profile used to derive the [charge susceptibility](fermions.md). Write a perturbation in one spatial direction as

$$
\delta f_i=s_i u\,h(p_i)\hat v_{iz},\qquad h=-df/dp,\qquad
(s_1,s_2,s_3,s_4)=(+,-,-,+).
$$

For example, the legs are $\nu_\mu,e^-,\mu^-,\nu_e$ in that order. We measure the current by weighting each particle by its velocity. The signed velocity change of a collision is $\boldsymbol\Delta=\hat v_1-\hat v_2+\hat v_3-\hat v_4$. With $b_i=1-f_i$ the net forward rate contains $f_1 f_2 b_3 b_4-b_1 b_2 f_3 f_4$. Its derivative on leg 1 is $A=f_2 b_3 b_4+b_2 f_3 f_4$. Reversing the reaction and exchanging both pairs of labels makes each of the four terms in the projected derivative equal. Their factor of four cancels the four populations in the current. The orientation average contributes a factor of $1/3$ to both numerator and denominator. Detailed balance is unnecessary for this initial slope.

Take $p,k$ incoming, $a,r$ outgoing, $v=1-\hat v_1\cdot\hat v_2$, $s=2pkv$ and $z=-t/s$. Then

$$
a=p(1-z)+kz+\sqrt{2pk(2-v)z(1-z)}\cos\phi,\qquad r=p+k-a,
$$

$$
\hat v_1\cdot\boldsymbol\Delta=v\left(1-\frac{kz}{a}+\frac{k(1-z)}r\right).
$$

The positive sign convention for damping is $\dot J|_{\rm coll}=-\nu J$. With $d$ partners the projection is

$$
\nu[h]=
\frac{d\int p^2 dp\,h(p)
 \int\frac{k^2 dk}{2\pi^2}\frac{dv}{2}\frac{d\phi}{2\pi}\,dz
 \ v\frac{g^4s}{16\pi(M_W^2+sz)^2}\ A\ (\hat v_1\cdot\boldsymbol\Delta)}
 {\int p^2 dp\,h(p)} .
$$

Use $g=0.55$, $1/4<z<3/4$ and $\min(sz,s(1-z))\ge4m_D^2$. This selects hard collisions. It omits soft collisions, whose calculation needs the response of the medium. Neither the omitted channels nor the spatial transport are bounded by this rate. Rates are per unit of $\eta=H_{\rm end}\int dt/a$, momenta in units of $H_{\rm end}/a$ and energies per comoving volume in units of $H_{\rm end}^4$.

**Compared with expansion.** With eight partners, $\nu=5.28676\times10^{-4}$. On the [field history](weak.json) at $x=3.4$, $dx/d\eta=aH/H_{\rm end}=0.002513$. So the [proper-time rate](active_modes.py) is $\nu H_{\rm end}/a=8.91\times10^7$ GeV in natural units, or **0.210 times the expansion rate**. This is the instantaneous loss rate for the current amplitude. The available conformal time grows rapidly as the expansion slows.

**Results for one partner.** At 3.4 in the original 48³ run, $m_D^2=1.26984$ and $M_W^2=g^2\langle h_{\rm Higgs}^2\rangle/4=0.57792$. [The integral](weak_rate.json) gives $6.608\times10^{-5}$. Using the late time average of the Higgs rms amplitude to set the W mass gives $5.537\times10^{-5}$. Inserting the earlier extreme $M_W^2=100.895$ and demanding transfers above $9m_D^2$ gives $1.368\times10^{-6}$. These comparisons hold the spectrum fixed.

**Why there is no single measured rate.** At the same small total current, choosing $h=f(1-f)$ gives $8.085\times10^{-5}$ per partner. There is even a zero-rate example for these cuts. The last occupied shell ends at $P=5.75$. In $A$ either $k\le P$ or both daughters lie below $P$, hence $k\le2P$. The smaller transfer squared is at most $2pk\le4pP$. A small dipole supported only at $p<4m_D^2/(4P)=0.221$ can have nonzero current and zero initial loss from the retained reactions. Its amplitude can be chosen small enough to respect exclusion. This example works only for small currents. In a [thermal bath](angular.md) the impulse and $f(1-f)$ shapes coincide up to a constant, yet even there the full collision matrix gives several relaxation times.

**Numerical checks.** For a piecewise constant spectrum the derivative is a sum of signed jumps at shell edges. [The kernel](dissipate.h) samples edges with weight $p^2|\Delta f|$ and restores the sign. [A separate integration](weak_rate.py) samples partner phase space and the allowed angle directly. Averaging eight scrambled Sobol sets of $2^{18}$ points per method, the two reference rates agree within 0.1%. For a thermal gas at 1.5 the shell method agrees within 0.03% with the independently integrated four-leg result at $M_W^2=18.03$. The thermal test and the [lattice calculation](live_current.py) use different distributions.

## Where the energy goes

In electric field units write $X$ for charge divided by $m_D$ and $Y$ for current times $\sqrt3/m_D$. Add $-\nu Y$ to the [equations for these moments](current.h). At fixed screening the collision step preserves $X$ and the local Gauss constraint. It changes $Y$ by $\exp(-\nu\Delta\eta)$ and returns precisely

$$
\Delta E_{\rm gas}=E_Y[1-\exp(-2\nu\Delta\eta)] .
$$

With driving and at fixed susceptibility the derivative of the combined energy is

$$
\frac{d(E_X+E_Y)}{d\eta}
=\frac{m_D}{\sqrt3}\langle \mathbf E\cdot Y\rangle-2\nu E_Y .
$$

Here we show just the electric response and current relaxation. The charge and current gradient terms cancel by summation by parts. A measured decline of $E_Y$ alone could also be a transfer to $X$ or to the electric field. Conversely, collisions can dissipate more than the initial store if the field keeps driving the current.

During the field run we evaluate the integral with the evolving light spectrum and W mass every step. We use 32 repeating scrambled sets of 4,096 points and disregard outer tails with occupation below $10^{-18}$ when selecting the integration range. The loss in each link is calculated locally. We pool its energy and move light particles up one momentum bin with weights $n_i(1-f_{i+1})$, normalizing with their actual energy increments. This preserves number, exclusion and total energy in that step. This deposit is a model. It does not reconstruct the full directional collision products. The moment approximation continually resets the radial shape of the perturbation. We still omit angular moments beyond charge and current, scattering in the isotropic part of the field code and spatial transport of the heat.

## If the driving stops

The earlier [gas test](scatter.md) switched off field evolution and used an arbitrary fraction of a momentum drift rate. Here we can remove that fraction. We test two different assumptions about what continues to exchange energy after $x=3.4$.

1. **Hold the charge energy fixed.** Let the current energy decay at $2\nu[f]$. All the original weak gauge energy remains assigned to the earlier decay channel. This isolates the collision term and discards subsequent field driving.
2. **Keep the electric response.** Freeze the links, external charge and screening mass. Use the exact static projection below. Let the mobile part of the electric field, charge and current exchange energy. Assign only the remaining magnetic energy, less the previous vacuum offset, to the weak decay channel. This prevents counting the electric energy twice.

For the second test let $G$ be the actual covariant gradient, $m=m_D$, $Z=(\mathbf E,X)$, and $B=(mI,-G)$. At fixed links the response obeys

$$
\dot Y=B Z/\sqrt3-\nu Y,\qquad \dot Z=-B^\dagger Y/\sqrt3.
$$

The invariant $\rho=G^\dagger\mathbf E+mX$ equals the external charge with the lattice sign convention. Solve $(G^\dagger G+m^2)q=\rho$. Then $(Gq,mq)$ is the unique least-energy configuration with that charge and the orthogonal projection onto $\ker B$. [The solve](active_modes.py) uses the measured links and verifies the charge independently from the Higgs momentum. On the 48³ grid, 0.894 of the 87.321 units in this sector must stay static. The mobile 86.427 includes electric energy.

Every nonzero oscillator frequency is at least $m/\sqrt3$ since $BB^\dagger=m^2I+GG^\dagger$. For amplitudes $\dot y=\omega z-\nu y$, $\dot z=-\omega y$, the quadratic form $(y^2+z^2)/2-\nu yz/(2\omega)$ decays exactly as $e^{-\nu\eta}$ at constant $\nu$. With $r=\sqrt3\nu/(2m)<1$ the total mobile energy is thus bounded above by its initial value times $e^{-\nu\eta}(1+r)/(1-r)$. At the endpoint rate this puts the mobile plus static energy below 19.565 by $x=4.774$, **if** the background stays frozen. Other energy still has to reach the gas.

In [the continuation](recovery.py) we average the fast oscillations, using $\nu[f]$ as the energy rate for mobile modes. The constant-rate bound does not prove this time-dependent approximation. The W mass and transfer cut stay fixed, but the angular rate follows the changing particle occupations. For each incoming bin edge, integrate the Pauli polynomial $f_k-f_k f_a-f_k f_r+f_a f_r$ once into linear and quadratic coefficients. Use them and their derivatives in the [six-group solver](scatter.py). The gas interaction and splitting estimates, rest-mode approximations and heat tests are the same as before. The Higgs transfer cut $K$ is separate from the weak cut. This calculation uses the **original** field snapshots. Adding the heat from a separate run with moving fields to it would count energy twice.

### Conditional gas results

All 12 [gas continuations](recovery.json) pass the budget and the stricter spectral test before radiation takes over in their assumed histories. The table shows six 48³ cases. Release marks the time when the sector being drained plus the locked energy falls below 19.565. The gas can still be far from thermal then. The last two columns are evaluated at $x=11.621$.

| Assumption | Release $x$ | Strict heat test $x$ | Gas share | $\Delta N_{\rm eff}$ |
| --- | ---: | ---: | ---: | ---: |
| Charge held fixed | 4.520 | 9.822 | 95.45% | 0.218 |
| Electric response included | 4.795 | 9.479 | 99.68% | 0.088 |
| Charge held fixed, harder Higgs cut $K=8$ | 4.520 | 11.560 | 93.55% | 0.281 |
| Electric response, $K=8$ | 4.795 | 11.171 | 98.19% | 0.132 |
| Electric response, heavy W and tighter weak cut | 6.707 | 9.479 | 99.68% | 0.088 |
| Electric response, delay current loss to $x=9$ | 9.0003 | 9.555 | 99.68% | 0.088 |

Halving the gas bin width moves the second row's release to 4.803 and its strict heat test to 9.478. Quadrupling the angular samples gives 4.795 and 9.479. These checks concern the gas equations. They cannot validate the assumed starting energy or measure how long the fields keep supplying the current.

## What would settle it?

Start before the first local failure. Evolve the particles' momentum directions, energies and weak charges with the fields. Conserve local charge and total energy as particles are produced and scattered. Resolve the short waves on successively finer grids. Only then can we apply the radiation budget to the resulting gas. The 171.3 GeV candidate stays open. This test changes neither the sky fit nor the mass limit.

## Reproduce

Run from the repository root with NumPy, SciPy and the C and C++ compilers used by the field code. The scripts read the previous particle snapshots. Use a temporary directory for the full grids.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
snapshots=$(mktemp -d)
python3 slope/moment_grid.py --cache-dir "$snapshots"
python3 slope/current_limits.py --read-cache "$snapshots"
python3 slope/angular.py
python3 slope/weak_rate.py
python3 slope/active_modes.py --read-cache "$snapshots"
python3 slope/live_current.py
python3 slope/current_long.py
python3 slope/current_pair.py
python3 slope/screening_cost.py
python3 slope/recovery.py
python3 check.py
```
