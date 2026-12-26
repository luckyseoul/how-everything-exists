# Putting a quantum fermion on the weak grid

**Speculative.** The changing fields produce particle and antiparticle excitations even without prescribing a decay rate. The effect is much larger than the errors seen in a static field. Its size at late times depends strongly on the shortest waves the grid can carry. This is evidence of production in the regulated model. It does not give a reliable share of the energy in real quarks.

## What we measured

Use seed 73 with the two final [weak-field histories](weak.md), top input 171.3 GeV, weak coupling 0.55, box side 32 and 48³ cells. The fields see no damping or fermion force. Their endpoint energies agree with [weak.json](weak.json). Follow one left-handed weak doublet and a right-handed singlet that couples to the Higgs with strength 0.5. This represents the top and the left-handed bottom for one color. The other bottom component would be free here.

The entries are the instantaneous excitation energy densities in units of $H_{\rm end}^4(a_{\rm end}/a)^4$. The time is $x=\ln(a/a_{\rm end})$. Each entry averages two random estimates. For the old ξ = 5 control we stop at 1.6, before the large excursion.

| ξ | 1.4 | 1.6 | 2.1 | 2.8 |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.282 | 0.564 | 1.033 | 4.457 |
| 4.5 | 0.352 | 0.742 | 4.318 | 4.748 |
| 5 | 0.530 | 1.151 | — | — |

The probe can take energy without reducing the field energy. Do not add it to the [calculation with feedback](fermions.md). There the top feels a common mass across the box and gives energy back to the fields.

## What changes with the grid

Hold the box side at $32/3$ and keep the same initial waves as the grid is refined within that box. It has a different starting pattern from the larger box. The initial cutoff is 3.6 throughout. Both bosons and fermions use the indicated grid.

| Cells | ξ = 4 at 1.4 | ξ = 4.5 at 1.4 | ξ = 4 at 2.8 | ξ = 4.5 at 2.8 |
| ---: | ---: | ---: | ---: | ---: |
| 16³ | 0.285 | 0.353 | 2.55 | 5.03 |
| 20³ | 0.231 | 0.299 | 4.93 | 5.58 |
| 24³ | 0.216 | 0.285 | 7.73 | 13.19 |
| 32³ | 0.210 | 0.282 | 11.14 | 23.24 |

At the last time the energy rises more than fourfold in each column pair when we double the resolution. At spacing $d=2/3$ even the free massless frequency cannot exceed $\sqrt{3}/d=2.60$. Refining the grid opens short waves and changes the subsequent field evolution. A varying vacuum also needs a prescription for subtracting short-distance terms. We have no continuum extrapolation.

On 16³ cells the last energy changes by under 1% on halving the time step, changing the random estimates, or doubling the polynomial degree. Turning off the Higgs coupling but keeping the changing gauge fields gives about 1.45 at both settings. Holding both fields at their starting values throughout gives less than $1.2\times10^{-7}$ at all four times at ξ = 4.5. The norm of every propagated vector stays fixed to better than one part in $10^{10}$.

## How the count works

[Saffin and Tranberg](https://arxiv.org/abs/1111.7136) simulated quantum fermions with classical weak and Higgs fields. Here we compute a simpler trace in prescribed backgrounds, with a naive spatial derivative. We make no claim about anomalous processes.

1. In temporal gauge let $D_j$ be the centered difference with its forward link $U_j$ and backward adjoint. Use antiperiodic fermions in each direction. In the Weyl basis the left and right kinetic terms are $+i\sigma_jD_j$ and $-i\sigma_j\partial_j$. At each integer site $r$, rotate both spinors by $T(r)=\sigma_1^{r_1}\sigma_2^{r_2}\sigma_3^{r_3}$. This replaces each spin matrix on a bond by the sign $(-1)^{\sum_{i<j}r_i}$. The local mass column is $y Q(\chi)(1,0)^T/\sqrt{2}$ with the same quaternion convention as [the boson solver](thermal_su2.c). The reverse term is the adjoint.
2. The two spin copies are now identical. We keep one. The naive derivative also gives eight low-energy copies at the corners of the momentum zone, including mirrors. Multiplying by two for spin and dividing by eight gives the factor $1/4$ below. This convention normalizes the smooth free limit. It cannot undo mixing between copies in rough fields.
3. Evolve with symmetric, unitary rotations on even and odd bonds of each axis and on the mass term. Use half steps at the two ends of a time interval and split again at measurement times. The maximum step in conformal time is 0.02.
4. For the instantaneous Hamiltonian $H$, use its positive and negative projectors $P_\pm$. Let $V=L^3$, $U$ be the evolution and $z$ a vector of independent random fourth roots of unity. For $s=\pm1$ form $v_s=P_s(t)U P_{-s}(0)z$. The number estimate is $\sum_s\Vert v_s\Vert^2/(4V)$ and the energy is $\sum_s s\,v_s^\dagger H(t)v_s/(4V)$. This counts occupied positive states and holes in the negative states. Averaging replaces $zz^\dagger$ by the identity. Unitary evolution of the occupied subspace enforces exclusion. A particle count in a changing background depends on the choice of vacuum.
5. Use $P_s\simeq(1+s\,\mathrm{erf}(N H/(6B)))/2$ with $B=3/d+y\max|\chi|/\sqrt2$ and Chebyshev degree $N=255$ or 511. This smooths the division near zero energy. The convergence check varies both degree and smoothing.

On a 4³ box we sum the entire trace for a sudden change from zero mass to one. At free lattice momentum magnitude $p$, the exact excitation probability is $(1-p/\sqrt{p^2+1})/2$. The number and energy agree within $2\times10^{-7}$ relative. We also compare with direct matrix evolution. Halving the step divides the error by four. Independent weak rotations at every site, applied to the fields and the vectors, change the result of each operation by less than $10^{-11}$.

Run [fermions.py](fermions.py) and [fermion_checks.py](fermion_checks.py) as in [the combined test](fermions.md#reproduce). See [dirac.cpp](dirac.cpp), [the raw pairs of estimates](fermions.json) and [the numerical checks](fermion_checks.json).
