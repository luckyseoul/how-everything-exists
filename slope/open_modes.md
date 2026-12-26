# The largest primordial ripples in open space

The [full spectrum](primordial.md) and [Planck fit](sky.md) use the later ξ = 5 trajectory at 171.3 GeV. The samples here test the original backgrounds.

Run `python3 slope/open_modes.py` after `python3 slope/slope.py`. It writes [open_modes.json](open_modes.json). It uses four saved trajectories, reconstructs the evolution from their bubble exits and checks the pivot amplitude, expansion rate, curvature radius and tail slope before evolving the large modes. The pivot and tilt still use the short-wavelength approximation in `slope.py`.

The six samples use the same scale labels as the original flat calculation. A label $j$ means $p=j a_0 H_0/3.2$, where $p$ is a continuous wavenumber in units of inverse curvature radius. The scalar Laplacian eigenvalue is $-(p^2+1)$. The samples are primordial powers divided by a power law with the same pivot and tilt. **They are not sky multipoles.** Each angular power $C_\ell$ receives contributions from many modes. Testing the sky requires the open-space radiation transfer functions and a likelihood.

## Result

On the longest of the six scales the narrow bump gives a small deficit, where the earlier approximation gave a small excess. The much taller and broader bump gives a large deficit in both calculations. The reference extrapolates the tilt at the pivot. Even a smooth potential can differ from this extrapolation, so the full deficit cannot be attributed to the bump.

## Equations and initial state

Use $N=\ln a$, $d=d\phi/dN$, $s=d\ln|d|/dN$, $u=1/(aH)$, $e=d^2/2$, $\epsilon=e+u^2$, $K=p^2+4$ and $A=1+sK/(K-e)$. Here $K$ is shorthand for the positive mode factor, and spatial curvature is fixed at −1. [White, Zhang and Sasaki](https://arxiv.org/abs/1407.5816), equations 10 and 16–18, give the following evolution after changing clocks.

$$
 R_{NN}+(1-\epsilon+2A)R_N+u^2(p^2+3+2A)R=0,
 \qquad
 h_{NN}+(3-\epsilon)h_N+u^2(p^2+1)h=0.
$$

In the curvature-dominated limit $u\to1$ and $s\to2$. Choose positive frequency $\exp(-ip\eta)/\sqrt{2p}$ in conformal time $\eta$ for both $ZR$ and $ah$, where $Z=ad\sqrt{K/(K-e)}$ from [Handley](https://arxiv.org/abs/1907.08524), equations 27–28. Use the tensor normalization of `slope.py`. The old calculation used a flat mode equation and started its longest mode at $aH=1.2$. The comparison changes both the equation and initialization.

For the continuum in the one-bubble state of [Garriga et al.](https://arxiv.org/abs/astro-ph/9811257), equations 4.6 and 4.18 bound the omitted scalar reflection and occupation correction. Its multiplicative factor is $(\cosh\pi p+x)/\sinh\pi p$ with $|x|\le1$. It differs from one by at most $2/(\exp(\pi p)-1)$, below $2\times10^{-16}$ for these samples. That bound applies to this factor alone. It says nothing about accuracy of the background, finite integration times, other initial states, modes near the curvature scale or possible discrete modes.

## Cross-checks

- Integrate the alternative scalar variable $q$ in White et al., equations 11–12, starting with $q=1/\sqrt{2pK}$ and $q'=-ipq$ in the early limit. The code uses $w=q'+(\phi''/\phi')q$ with conformal derivatives. This independently checks the mode normalization and evolution on the same background.
- Double the starting scale factor, stop an e-fold earlier, double the background grid spacing and relax the time tolerance. The required relative agreement for both repeats and the second scalar equation is $10^{-5}$.
- Compare tensors in exact open de Sitter space against the analytic solution. For $H^2=1+a^{-2}$ its normalized power is $(2/\pi^2)p^2[1+(1+p^2)/a^2]/(1+p^2)$.
