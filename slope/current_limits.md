# Can the light particles carry that much weak current?

**Speculative. The late response is too large for the gas used to calculate it.** At $x=\ln(a/a_{\rm end})=3.4$ the [48³ calculation](match_48.json) puts 54.92 energy units in weak charge and current. The same particles at their prescribed density, with directions distributed evenly, can account for at most 18.97 in that formula. Even allowing every particle to carry the largest weak charge gives essentially the same limit.

That matters for the [scattering calculation](scatter.md). The late run would need at least 35.36 of the 54.92 units back to meet the radiation budget. The excess above our limit is 35.96. **No energy has been recovered by finding this discrepancy.** A different response would change the energy drawn from the weak fields in the first place. The calculation does not tell us how much would end up as heat.

## The test

We tested the [collisionless response](current.h) at ξ = 4.5, top input 171.3 GeV, seed 73. The model treats 36 light states, including antiparticles, as 18 weak doublets. It evolves their common momentum spectrum and tracks their response to the fields separately. It never checks how many particles would have to point one way in weak charge space. Here we ask if any assignment of weak charge to those same particles can give the reported response.

| Grid | Charge and current energy at 2.8 | Limit at 2.8 | Energy at 3.4 | Limit at 3.4 |
| --- | ---: | ---: | ---: | ---: |
| 48³ | 14.13 | 18.91 | 54.92 | 18.97 |
| 24³ | 10.37 | 17.40 | 44.99 | 17.46 |
| 16³ | 17.01 | 17.28 | 54.06 | 17.30 |

These are individual time steps, in the comoving units of [the energy breakdown](handoff_gas.md). The 48³ box has side 32. The other two have side $32/3$. We compare [both times](match_time.py) at each spacing and volume.

## Why there is a limit

In a doublet the occupation matrix at one momentum has the form $f I+\mathbf a\cdot\boldsymbol\sigma$, with Pauli matrices $\boldsymbol\sigma$. Its two occupation numbers $f\pm|\mathbf a|$ must lie between zero and one. The weak generators are $\boldsymbol\sigma/2$, so this pair can contribute at most $g\min(f,1-f)$ in weak charge magnitude. The coupling here is $g=0.55$. Let $dN$ count all 36 available states per unit volume in each momentum shell, including empty ones. For a fixed isotropic spectrum the charge per direction $\mathbf P(\mathbf v)$, normalized to the angular average, satisfies

$$
 |\mathbf P(\mathbf v)|\le Q=\frac{g}{2}\int \min(f,1-f)\,dN
 \le\frac{gn}{2},\qquad n=\int f\,dN .
$$

Use the same massless velocities as the response calculation. The weak charge density is $\rho=\langle\mathbf P\rangle$ and the three current vectors are $J_i=\langle v_i\mathbf P\rangle$. Here the brackets average over the unit sphere. The functions $1,\sqrt3 v_1,\sqrt3 v_2,\sqrt3 v_3$ are orthonormal. Projecting onto them cannot increase the squared norm. It follows that

$$
 M^2=|\rho|^2+3\sum_i|J_i|^2\le \langle|\mathbf P|^2\rangle\le Q^2 .
$$

The [solver](plasma.py) assigns $M^2/(2m_D^2)$ to this response. Its screening scale obeys $m_D^2=(g^2/2)\int f\,dN/p$. Cauchy–Schwarz gives $n^2\le(\int pf\,dN)(\int f\,dN/p)$. So even without the full spectrum, this response energy cannot exceed **one quarter of the light-particle energy** at fixed isotropic density. In the large box at 3.4 this weaker limit is 22.01. The stricter 18.97 uses the measured spectrum. Almost all the occupied volume in momentum space has $f<1/2$, so the main restriction is finite particle density.

## How to interpret a failure

[Bödeker, Moore and Rummukainen, equations 2.1–2.8](https://arxiv.org/abs/hep-ph/9907545) derive a weak-field response around a prescribed particle distribution. At first order they keep the disturbance in gauge charge and drop the change in the charge-independent distribution. The auxiliary fields in such an expansion have a quadratic energy and no built-in upper bound. Our test concerns their interpretation as the response of real particles. The bounds here are our own. We allow arbitrary polarizations within those bounds, more freedom than the linearized transport law.

A nonthermal spectrum by itself need not invalidate this method. [Mrówczyński, Rebhan and Strickland](https://arxiv.org/abs/hep-ph/0403256) treat a homogeneous nonequilibrium distribution. [Rebhan, Strickland and Attems, section II](https://arxiv.org/abs/0802.1714) discuss the separation between short particle wavelengths and longer field variations. A large redistribution of the particles would require a new calculation of their response and forces. Additional carriers, microscopic quantum currents and collisions can change the result.

In the large box at 3.4 the distance from a thermal spectrum at the same energy is 0.599 by [the energy test](fermions.md). The screening mass $m_D=1.127$ is already 37% of the mean momentum $p_D=3.006$ weighted by $f\,dN/p$. Some 62% of the screening integral comes from $p<3m_D$. The retained angular modes of the auxiliary field $W$ correspond to a nominal rms momentum shift $(g/2)\sqrt{2(E_X+E_Y)}/m_D=0.85p_D$ for a maximally charged state. The ratio to $p_D$ equals the rms value of $M$ divided by $gn$. This restates the finite-density warning in terms of the size of the disturbance. We did not measure individual particle trajectories.

## Local checks

The [grid measurements](moment_grid.md) give the charge $\rho=m_D X/s$ at a site and the current $J_i=m_D Y_i/(\sqrt3 s)$ on a link, with $s=g\,\Delta x/2$. These are three-component vectors in weak charge space. Applying the combined bound to the spatial average assumes each grid faithfully samples its own mean square. It also holds if a link value is the covariant average of two adjacent site currents, since averaging decreases the squared norm. For short waves these assumptions matter. We can check each variable separately with no interpolation. Every site must have $|\rho|\le Q$ and every link $|J_i|\le Q/2$ because $\langle |v_i|\rangle=1/2$.

| Grid at 3.4 | Sites above limit | Links above limit | Energy after centering currents | Current rms wave number |
| --- | ---: | ---: | ---: | ---: |
| 48³ | 21.5% | 38.6% | 33.94 | 3.66 |
| 24³ | 18.5% | 32.5% | 29.33 | 5.28 |
| 16³ | 24.9% | 42.1% | 33.41 | 3.68 |

Centering averages the incoming and outgoing currents in each direction after transport to the site's weak basis. Even this smoothing leaves too much response energy. The current varies on scales comparable to or shorter than the particle wavelengths. The smaller boxes show strong sensitivity to grid spacing.

For earlier steps we can use the weaker quarter-energy bound without saving every particle spectrum. Write $E_L$ for the energy of the light particles. At every site the charge energy must be at most $E_L/4$. The sum of the three outgoing current energies must be at most $9E_L/16$, since each link current is limited to $Q/2$. The [records](current_limits.json) give the first violation and the first time after which all later steps violate each bound. The location of the largest signal can change at every step.

**The earlier handoff at 2.8 already fails locally.** In the 48³ rerun, the weaker bounds fail persistently from 2.466 for at least one link, 2.486 for at least one site and 2.923 for the spatial average. At the first step past 2.8 the largest charge exceeds its limit by a factor of 2.27 and the largest current by at least 2.13. This step is slightly later than the exact endpoint used in the first table.

## Could a different distribution carry the current?

Allow the density and directions to vary arbitrarily. Keep only the 36 states and the massless kinematics of the response. We derive two more necessary conditions. Neither uses the quadratic auxiliary energy as a physical law.

1. **Number.** Stack $\sqrt q\,\rho$ and $\sqrt{1-q}\,J_i$ as rows of a matrix. Each particle contributes a rank-one matrix whose sum of singular values is at most $g/2$. By the triangle inequality the sum for the measured matrix times $2/g$ bounds the local particle density from below. We take the strongest of $q=0,1/4,1/2,3/4,1$ at each site, then average. We test currents centered as above and, separately, all outgoing currents treated as site values.
2. **Energy.** In each direction, set $A=2|\mathbf P|/g$. The cheapest way to carry this charge fills one aligned state per doublet up to $p_F$, with $A=18p_F^3/(6\pi^2)$. Occupying the opposite state cannot help. Integrating the massless energy gives a minimum $C A^{4/3}$, where $C=(3/4)(6\pi^2/18)^{1/3}$. This uses continuum phase space, allowing all momenta.

| Grid | Number available | Required with centered currents | Required with outgoing currents | Light energy | Minimum energy from separate spatial averages |
| --- | ---: | ---: | ---: | ---: | ---: |
| 48³ | 25.24 | 26.96 | 33.71 | 88.03 | 119.22 |
| 24³ | 23.61 | 24.44 | 29.77 | 81.44 | 100.91 |
| 16³ | 23.44 | 26.03 | 32.58 | 80.59 | 113.66 |

The last column assumes the spatial averages of each component's $4/3$ power are resolved. For $a=\rho/M$, $b_i=\sqrt3 J_i/M$, the angular fourth moment of $a+\sqrt3\sum_i v_i b_i$ is at most $|a|^4+6|a|^2 B^2+9 B^4/5\le9/4$ with $B^2=\sum_i|b_i|^2=1-|a|^2$. Pair this test vector with $\mathbf P$ to obtain $M$. Hölder's inequality and the norm inequality for four rows then give

$$
 E_{\rm carriers}\ \ge\ \frac{C(2/g)^{4/3}}{9^{1/3}}
 \left\langle |\rho|^{4/3}+3^{2/3}\sum_i|J_i|^{4/3}\right\rangle_{\rm space}.
$$

The [records](current_limits.json) include two more energy checks. For arbitrary test vectors $a,b_i$, let $L=\langle a\cdot\rho+\sum_i b_i\cdot J_i\rangle_{\rm space}$. Hölder gives a lower bound $C(2L/g)^{4/3}/\langle|a+\sum_i v_i b_i|^4\rangle_{\rm space,angles}^{1/3}$. We use $(a,b_i)=(\rho,3J_i)/M^{2/3}$, zero at $M=0$. One check uses the centered currents. A stronger assumption treats the measured links as exact averages of neighboring site currents. Then we use the links directly in $L$ and move the averaging onto $b_i$ in the denominator. The result depends strongly on that assumption. The large box needs at least 106.17 units of carrier energy under the centered interpretation and 196.80 under the exact link-average interpretation. Only the latter exceeds even the sum of 88.03 in particles and 54.92 in collective motion. The solver does not require links to be exact averages.

These particle tests compare with the recorded light gas alone. A nonlinear response could change the gas energy and density, including energy now booked separately as collective motion. Even passing a bound would not show how to produce the particles or how quickly they would thermalize. A more reliable test of the radiation budget needs particle transport coupled back to the fields, with the local gauge constraint and energy exchange checked throughout.

## Reproduce

Run `python3 slope/current_limits.py` from the repository root. The [script](current_limits.py) repeats the three runs with the same observation hooks as [moment_grid.py](moment_grid.py). To reuse those runs, pass the same directory to the grid script’s `--cache-dir` and this script’s `--read-cache`. The checks include reconstruction of the light energy and screening integral, the angular fourth moment by quadrature, a fully polarized Fermi sphere, the transpose of the link average and independent rotations of the weak basis on the 16³ grid.
