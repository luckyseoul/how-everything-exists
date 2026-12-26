# What goes into the scattering test?

**Speculative.** We repeated the [plasma calculation](plasma.py) at ξ = 4.5, top input 171.3 GeV and seed 73. We saved the occupation of each particle momentum bin and measured how much of the Higgs motion stays in step across the box. This gives a starting state for scattering. A gas in equilibrium would be a new assumption.

## Energy at the end of each run

| Grid | Higgs | Weak fields | Collective motion | Light particles | Tops | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 48³ | 129.96 | 28.22 | 14.13 | 88.04 | 16.93 | 277.28 |
| 24³ | 46.40 | 67.84 | 44.99 | 81.44 | 27.94 | 268.61 |
| 16³ | 44.23 | 59.98 | 54.06 | 80.59 | 23.57 | 262.43 |

In the large box the particle share is 37.9% on the last step and 40.4% over the final interval. The top energy changes as the Higgs oscillates. Starting the scattering test with an average energy and the final spectra would mix two different states.

## Reading the saved state

The [records](handoff_gas.json) use the number of cells per side as the key. The 48³ run has box side 32 and ends at $x=\ln(a/a_{\rm end})=2.8$. The 24³ and 16³ runs share a smaller box of side $32/3$ and end at 3.4. Only the latter two compare resolution at fixed volume and time. Energies are comoving densities in units of $H_{\rm end}^4$.

Use `energy` with the final spectra. The separate `mean` averages the final 0.3 in $x$ using equal steps of conformal time $\eta$. The total follows the convention in [the gauge test](thermal.md).

- `higgs` is scalar kinetic, gauge-covariant gradient and quartic energy, less the initial scalar vacuum subtraction. The gradient includes the energy of relative orientations of the Higgs and weak fields. An extra vector mass energy would count part of it twice.
- `gauge` is electric plus magnetic energy less the initial electric energy. `collective` is energy in the weak plasma current and charge. These terms describe fields and collective motion. Assigning them to free particles requires a conversion model.
- Add `higgs`, `gauge`, `collective`, `light` and `top` once each. The work from changing the plasma response has already affected the state. The curvature term enters the Hamiltonian check and is excluded from the radiation inventory.

## Momentum bins

For bin $i$ starting at zero, the comoving momentum is $p_i=(i+1/2)\,\mathrm{dp}$ in units of $H_{\rm end}$. The array `f` gives occupancy per state. Use the original measures. The [light pairs](kinetic.md) have 36 states and 1024 shells of width 0.05. The [top modes](yukawa.md) have 12 states and 1200 midpoints of spacing 0.02. For degeneracy $d$, the number density in a bin is

$$
 n_i=\frac{d\,\mathrm{dp}}{2\pi^2}f_i
 \begin{cases}
 p_i^2+\mathrm{dp}^2/12 & \text{light},\\
 p_i^2 & \text{top}.
 \end{cases}
$$

Each species records the sum `number`, the massive energy `E` from $\sum_i n_i\sqrt{p_i^2+m^2}$ and the massless energy `E0` from $\sum_i n_i p_i$. Here $m=y\sqrt{S/2}$, where $S$ is the spatial mean of the squared rescaled Higgs field. We project the final top spin vectors onto their instantaneous energy states as in [the original solver](yukawa.h). The occupations alone discard the relative phases. They do not reproduce subsequent coherent top evolution.

The combined difference between `E` and `E0` is `mass_gap`. A massless approximation that keeps the same particle momenta must account for this energy elsewhere. It cannot disappear or be credited a second time.

## How much moves in step?

The rescaled Higgs length $h=|\chi|$ is independent of gauge. At each site form $u=\chi\cdot\chi'/h$, with zero assigned at $h=0$. Spatial averages give the radial kinetic energy $\langle u^2\rangle/2$ and the part in the uniform motion of the length $\langle u\rangle^2/2$. Both are already inside `ke`. The latter, `radial_zero_ke`, measures the kinetic energy of the spatial mean length. It does not measure the full energy of a condensate. The record counts local maxima of the mean length where its derivative changes from positive to negative. The spacing is a time diagnostic, without assuming a single oscillation frequency.

| Grid | Mean Higgs energy | Mean weak field energy | Mean collective energy | Mean radial kinetic energy | Uniform part of that mean | Median spacing of peaks in $\eta$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 48³ | 126.78 | 30.17 | 7.63 | 70.18 | 52.03 | 4.01 |
| 24³ | 55.95 | 64.92 | 36.63 | 14.19 | 6.07 | 3.36 |
| 16³ | 49.46 | 58.71 | 49.14 | 9.74 | 2.34 | 3.04 |

The uniform kinetic part differs by more than a factor of two between the smaller grids. The split between field motion and particles is still sensitive to resolution.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 python3 slope/handoff_gas.py` at the repository root. The [script](handoff_gas.py) compiles a temporary copy of the same solver with a read-only measurement of radial motion. It checks every numerical entry from the corresponding runs in [plasma.json](plasma.json) and [later_pairs.json](later_pairs.json). All three matched exactly on this build. Reintegrating the two spectra reproduces the saved numbers and energies. The largest mismatch across the inventory checks was below $4\times10^{-15}$ relative to the larger of one and the reference value. The original field evolution has its own work error, up to 0.164% of peak energy.
