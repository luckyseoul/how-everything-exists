# Where the weak charge and current store energy

**Speculative.** We repeated the [plasma runs](fermions.md) at ξ = 4.5, top input 171.3 GeV and seed 73. The [scattering test](scatter.md) kept the weak charge and current together. They play different roles. Collisions can change a current by redirecting particles. Removing charge locally also has to respect the gauge constraint.

## How much must return?

| Grid at $x=3.4$ | Charge energy | Current energy | Electric energy | Minimum release from the current if the charge energy stays put |
| --- | ---: | ---: | ---: | ---: |
| 48³ | 12.68 | 42.24 | 32.40 | 83.7% |
| 24³ | 10.81 | 34.17 | 36.12 | 77.2% |
| 16³ | 12.51 | 41.55 | 30.77 | 86.8% |

In the 48³ run the charge and current parts grew from 3.09 and 11.05 near $x=2.8$ to 12.68 and 42.24. The [late heat requirement](scatter.md) needs 35.36 units back from their combined 54.92 even if everything else converts. If all that release comes from the 42.24 in the current, the required fraction is 83.7%. This is a budget condition. The two parts can exchange energy and there is no guarantee of that much release.

## Measuring the two parts

Use the same three boxes and $x=\ln(a/a_{\rm end})$. The 48³ box has side 32. The 16³ and 24³ grids cover the same smaller box of side $32/3$. The [records](moment_grid.json) include the history of each part. The endpoint is $x=3.4$. The three windows ending at 2.8, 3.1 and 3.4 span 0.3 each, with samples equally spaced in conformal time. Energies are comoving densities in units of $H_{\rm end}^4$.

The [two-moment approximation](current.h) keeps a weak charge variable $X$ at each site and three weak current variables $Y_i$ on outgoing links. These are normalized with the Debye mass $m_D$, the screening scale. Write $c=(g_2 d/2)^2$ for grid spacing $d$ and coupling $g_2=0.55$. With $w_i$ the electric link velocity, the three energies are

$$
 E_X=\frac{\langle |X|^2\rangle}{2c},\qquad
 E_Y=\frac{\langle\sum_i|Y_i|^2\rangle}{2c},\qquad
 E_{\rm el}=\frac{\langle\sum_i|w_i|^2\rangle}{2c}.
$$

The sum $E_X+E_Y$ is already part of the previous total energy. The electric energy here is the raw value, before subtracting the initial electric background. The recorded electric-to-current power is $m_D\langle\sum_i w_i\cdot Y_i\rangle/(\sqrt3 c)$. This measures one exchange in the equations at that instant. It can change sign. The solver also accounts for changes in $m_D$ and dissipation into light pairs.

## Testing the length scales

The approximation treats the response as a long-wavelength perturbation of a gas. A direct Fourier transform of the individual weak components would depend on the arbitrary choice of axes at each site. We first use the link $U_i$ to bring neighboring vectors into the same basis. For any site variable $F$, including each current direction at the base of its link, use

$$
 D_i F(x)=\frac{U_i(x)F(x+\hat i)U_i^\dagger(x)-F(x)}{d},
 \qquad k_{\rm rms}^2=\frac{\sum_i\|D_i F\|^2}{\|F\|^2}.
$$

The norm includes all sites and weak components. We sum over current directions as well. The records also give the norms of the backward divergence and forward curl divided by the current norm. Their squares need not add to $k_{\rm rms}^2$ in an interacting gauge field.

A large average wave number could come from a short-wave tail. To check the rest of the distribution, take the positive spatial operator $K=\sum_iD_i^\dagger D_i$. Call its eigenvalues $k^2$. Each link preserves lengths, so $K$ has spectrum in $[0,12/d^2]$. The averaging operator $A=I-d^2 K/12$ has spectrum in $[0,1]$. After $j$ applications, every component with $k\le q$ retains at least $(1-d^2 q^2/12)^{2j}$ of its squared norm. Dropping the other nonnegative terms gives an upper bound on the energy fraction at those scales,

$$
 F_{\le q}\le \min_{0\le j\le64}
 \frac{\|A^j F\|^2}{(1-d^2 q^2/12)^{2j}\|F\|^2}.
$$

We use $q=m_D$ and $2m_D$ as diagnostics. This tests spatial variation in the actual final link field. Gauge curvature contributes to that variation. The bounds refer to a single time and a single operator. Neither the time evolution nor collisions have to preserve these components.

| Grid | Current $k_{\rm rms}$ | Mean light momentum | At most in current modes $k\le m_D$ | At most at $k\le 2m_D$ |
| --- | ---: | ---: | ---: | ---: |
| 48³ | 3.66 | 3.49 | 0.23% | 23.7% |
| 24³ | 5.28 | 3.45 | 0.95% | 12.4% |
| 16³ | 3.68 | 3.44 | 0.20% | 20.7% |

These are upper bounds rounded up, as shares of the current energy. The mean momentum is weighted by particle number. Refining the smaller box raises the current wave number by 44% while the mean light momentum changes by less than 1%. Most of this modeled current energy resides on scales where treating the fields as slowly varying compared with the particle wavelengths is questionable. A reliable late heat yield needs a treatment of those shorter scales.

## Checks and reproduction

The [read-only observer](moment_grid.py) reproduces the previous [large-box](match_48.json) and [small-box](handoff_gas.json) energy records to better than $10^{-10}$ in absolute units. We check the sum of the two parts at every step, remeasure the last state independently and repeat the spatial diagnostics after changing the local gauge basis at every site. The Gauss residual stays below $2\times10^{-13}$. We also test the spectral calculation with identity links and a mixture of constant and alternating fields. The first averaging step must remove the alternating part exactly.

Run `OPENBLAS_NUM_THREADS=1 python3 slope/moment_grid.py` from the repository root. Add `--cache-dir /tmp/weak-moments` to save the three snapshots and complete time logs. To analyze those files again, use `--read-cache /tmp/weak-moments`. The archives store site arrays `X,f,v` and link arrays `Y,w,u` as quaternions with the real component first. The five `obs` columns give the spatial means of the charge and current energies, their site maxima and the mean electric-current dot product divided by $c$. The `log` and `top` columns follow [plasma.py](plasma.py).
