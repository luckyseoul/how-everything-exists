# Primordial spectra for the 171.3 GeV example

**Conditional calculation.** We start with the ξ = 5 trajectory in [repeat.json](repeat.json). These spectra assume its fitted potential, curvature and reheating. If a fit changes the potential or background, the spectra describe the original trajectory only.

## CAMB input

[primordial.dat](primordial.dat) has 1,206 rows of $k$ in inverse Mpc, scalar power and total tensor power. The table covers $10^{-8}$ to 200 per Mpc. The pivot gives $A_s=2.09993\times10^{-9}$ and $r=0.00261483$ without renormalization. The small change from the earlier calculation comes with a more accurate short-mode start.

The curvature radius $R$ is 114,235 Mpc. The [open modes](open_modes.md) use dimensionless momentum $p=qR$. [CAMB 2.0.5](https://github.com/cmbant/CAMB/blob/2.0.5/fortran/cmbmain.f90) uses $kR=\sqrt{p^2+1}$ for scalars in CalcScalCls and $kR=\sqrt{p^2+3}$ for tensors in CalcTensCls.

- Convert scalar power per $d\ln p$ to power per $d\ln k$ by multiplying by $(p^2+1)/p^2$.
- The tensor harmonic density carries $(p^2+4)/p^2$ relative to the raw $p^3$ convention. The tensor variance in [CAMB's convention](https://github.com/cmbant/CAMB/blob/2.0.5/fortran/InitialPower.f90) carries $(p^2+4)/(p^2+1)$ per $d\ln p$. This leaves the same conversion factor. In exact open de Sitter it cancels the raw tensor suppression $p^2/(p^2+1)$. The baseline uses the plane-wave scalar state and multiplies tensors by $\tanh(\pi p/2)$ as CAMB does for its open power law. The spline takes this factor from the table.
- Below $p=0.03$ we pad with the endpoint values. No discrete modes are supplied. At high $k$ we evolve every tabulated mode, with no extrapolation of the pivot tilt. CAMB holds the endpoint beyond the last entry.

[primordial.py](primordial.py) evolves the open-space equations from the curvature era through freeze-out up to $p=120$. For shorter waves, use an adiabatic start at $p/(aH)=80$ with the instantaneous canonical frequencies and their first derivatives. [Checks](primordial.json) include a direct overlap, a start at 145, a changed background mesh and the six earlier long modes. Relative changes are below $10^{-6}$. This checks the evolution and interpolation at the sampled points. It cannot establish the choice of initial state.

## Scattering off the bubble wall

[primordial_wall.py](primordial_wall.py) reuses the two regular halves of the bubble. Following [Garriga and co-authors](https://arxiv.org/abs/astro-ph/9811257), equations 4.4, 4.18, 5.2 and 5.16, solve the scattering and transfer problems separately. With $W=(\ln|\phi'|)'$ in Euclidean conformal time, the potentials are $V_T=\phi'^2/2$ and $V_S=V_T+W^2-W'-4$. The reflection amplitude $\rho$ is referred to the exit pole. Match the clocks by the small-radius logarithm there. The transfer $T$ starts as a positive phase wave in the paper's auxiliary variables. Multiply the raw continuum powers by

$$
  \frac{\cosh(\pi p)+\operatorname{Re}(\rho\overline{T}/T)}{\sinh(\pi p)}.
$$

[primordial_wall.dat](primordial_wall.dat) columns are $p$, scalar and tensor multipliers, then the two corrected CAMB powers at their respective wavenumbers. Use `primordial_wall.wall_table()` for a common CAMB grid. The [checks](primordial_wall.json) vary the polar caps, transfer start and solver tolerance. The finite scalar boxes gave positive lowest eigenvalues. This does not exclude a shallow discrete mode on the infinite interval.

The tensor multiplier peaks near $p=0.00369$ at about 43 times the raw continuum power. Default CAMB sampling misses that region. [primordial_tt.py](primordial_tt.py) projects the difference from the baseline through the tensor temperature quadrupole transfer at optical depth 0.055. Below the first CAMB sample we try a constant continuation and a linear fit in $p^2$. At three time resolutions the estimated change in $D_2^{TT}$ is +0.0038 to +0.0042 square microkelvin, compared with a tensor contribution around 1.28. This [sensitivity check](primordial_tt.json) uses the same transfer for both states. The extrapolation gives no rigorous bound. It is separate from the likelihood.

## Reproduce

Run from the repository root. The last test uses CAMB 2.0.5 and the distance files imported by [sky_theory.py](sky_theory.py).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 slope/primordial.py
python3 slope/primordial_wall.py
python3 slope/primordial_tt.py
~~~
