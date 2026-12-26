# Can top quarks carry away the energy?

**Speculative.** A changing Higgs field makes top quark pairs in this test. Their effect on the field is small when the Higgs peaks. Much later, they carry 6–9% of the energy. They are far from a hot gas. We can test their effect on the Higgs, but we can't count this energy as heat.

## The two surviving settings

Take the two final backgrounds in [weak.json](weak.json) at a top input of 171.3 GeV. Keep the background fixed as the particles push back on the Higgs. Use seed 73, a box of side 32 with 48³ cells, the initial Higgs cutoff 3.6 and weak coupling 0.55. The time variable is $x=\ln(a/a_{\rm end})$.

| Quantity | ξ = 4 | ξ = 4.5 |
| --- | ---: | ---: |
| Largest Higgs scale divided by the first zero of its self-interaction | 0.424 | 0.583 |
| When it peaks, $x$ | 1.626 | 1.651 |
| Mass squared from occupied top states then | +0.000188 | +0.000145 |
| Mass squared from their phase then | −0.000930 | −0.000617 |
| Mass squared from curvature then | −0.169 | −0.180 |
| Earlier total energy without fermions | 118.9 | 272.8 |
| New total energy $E$, including tops | 114.0 | 257.4 |
| Top energy $R$ | 7.29 | 23.67 |
| Top share $R/E$ | 6.40% | 9.19% |
| Share of $E$ needed as heat if the rest stays unseen | 96.57% | 93.19% |
| Largest occupation at the last step | 0.992 | 0.976 |

We use the [same comoving energies](thermal.md) as before, in units of $H_{\rm end}^4$. Energies are averages over conformal time for $2.5<x\le2.8$. The required share uses $(1+D/E)/(1+0.3/C_{\rm rad})$, with the saved energy in unseen ripples $D$ and the [radiation conversion factor](slope.py) $C_{\rm rad}$ called LEFTOVER in the code. The smaller totals matter if the background is refitted. These tests do not update the sky fits.

The occupation of a state gives the chance of finding a particle there. Pair equilibrium with no net charge would give $n=1/(\exp(\omega/T)+1)\leq1/2$ for energy $\omega>0$ and temperature $T>0$. The last row violates this limit in both runs. Matching the final top energy and mass on the same momentum grid gives equilibrium peaks of only 0.056 and 0.082. The driven system has 47% and 48% more particles than those equilibrium gases. The changing masses can give energy back to the Higgs. The share in the table is temporary.

## Does it stop the large excursions?

No. Record when the first cell passes the scale where the Higgs self-interaction changes sign and stop when it reaches four times that scale. These are times $x$ at step size 0.01 on 48³ cells.

| Start | First crossing with tops | Stop without tops | Stop with tops |
| --- | ---: | ---: | ---: |
| [Original ξ = 5](thermal.md) | 1.6017 | 1.6782 | 1.6918 |
| [ξ = 4, imposed +14](rare.md) | 1.4681 | 1.6026 | 1.6141 |
| [ξ = 4.5, imposed +8](rare.md) | 1.6360 | 1.7106 | 1.7378 |

The stop in the first row is unchanged to four decimal places at step 0.02. The other two starts deliberately enlarge one patch. The top response delays all three excursions. None reaches the interval used for the energy estimate. This gives no rate for vacuum decay.

## What moves

The [weak-force calculation](weak.md) evolves the Higgs and weak fields in three dimensions. Here the top quarks see the same Higgs amplitude everywhere. It is the root mean square across the whole box. That removes local zero crossings where the mass can change fastest. The feedback is uniform too. A rare high peak feels the same extra mass as any other point.

The 171.3 GeV input sets the running Higgs self-interaction. The coupling of the top to the Higgs is held at $y=0.5$, as in the [earlier screening test](screening.md). We start the fermions in the instantaneous vacuum at the end of the burst. We give the weak fields no decay rate and put no particles in by hand. The time dependence of the mass itself produces pairs. [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018) studied this mechanism for a different source.

In the [lattice units](lattice.md), let $S=\langle|\chi|^2\rangle$, $m=y\sqrt{S/2}$, $\mathbf b=(p,0,m)$, $\omega=|\mathbf b|$ and $\mathbf h=\mathbf b/\omega$. One independent Dirac spin state at momentum $p$ obeys a two-level equation with Hamiltonian $\mathbf b\cdot\boldsymbol\sigma$. Write its density matrix as $(1+\mathbf r\cdot\boldsymbol\sigma)/2$. Then

$$
\mathbf r' = 2\mathbf b\times\mathbf r,\qquad
\mathbf r(0)=-\mathbf h(0),\qquad
n=\frac{1+\mathbf h\cdot\mathbf r}{2}.
$$

The prime means a derivative in conformal time. Each step is a rotation, so a state cannot hold more than one fermion. The energy above the instantaneous vacuum and its force on the Higgs are

$$
R=C\int dp\,p^2\omega n,\qquad
M^2=2\left.\frac{\partial R}{\partial S}\right|_{\mathbf r}
=\frac{C m}{2S}\int dp\,p^2(r_z+h_z),\qquad C=\frac{12}{2\pi^2}.
$$

The 12 counts two spins, three colors and particles and antiparticles. Write $\mathbf r=(2n-1)\mathbf h+\mathbf r_\perp$. The part from $2n h_z$ gives a positive mass correction $C(y^2/2)\int dp\,p^2 n/\omega$. This is the occupation contribution to screening. The remaining part from $r_{\perp,z}$ depends on the phase and can have either sign. We include both. At fixed Higgs field each half step integrates the rotation and the kick from $-M^2\chi$ exactly. The force points along the Higgs field and adds no weak charge. The energy test includes $R$ and the work done by the changing background.

Subtracting the instantaneous vacuum removes the static contribution. It leaves sensitivity to short wavelengths when the mass varies. The initial vacuum choice can also excite fast modes. We use a finite momentum cutoff, with no claim to the renormalized continuum energy or force. [Del Río and co-authors](https://arxiv.org/abs/1703.00908) derive the additional subtractions for a Yukawa coupling to a uniform scalar field.

The pairs can give energy back. They never collide here. This omits their weak and strong interactions, spatially varying masses and the redistribution of energy among particle species. It cannot predict a temperature or the final visible fraction.

## Numerical checks

Use a maximum step of 0.02 in conformal time and sample each momentum bin at its midpoint, with width 0.02 up to 24. For the checks below reduce the box to side 16 with 24³ cells. This keeps the lattice spacing but changes the random realization. The percentages give the same late share $R/E$.

| Change from the smaller reference | ξ = 4 | ξ = 4.5 |
| --- | ---: | ---: |
| Smaller reference | 5.902% | 8.861% |
| Time step 0.01 | 5.877% | 8.858% |
| Momentum bin 0.01 | 5.902% | 8.859% |
| Momentum cutoff 12 | 5.776% | 8.621% |
| Momentum cutoff 48 | 6.084% | 9.124% |
| Turn off the coupling to tops | 0 | 0 |

The late share changes by less than 0.03 percentage points on halving either step. The cutoff has a larger effect. The largest absolute value of the phase term at ξ = 4.5 moves from 0.63 to 1.15 as the cutoff rises from 12 to 48. Its peak is especially sensitive to how short wavelengths are treated. The main 48³ runs close the work balance to 0.07%. In the smaller box, halving the step cuts the reference work error by a factor of four.

[The code](yukawa.py) checks the [rotation and force](yukawa.h) against a static mass, a sudden change in mass, reversal in time and a numerical derivative of the energy. It also checks the spin length, exclusion limit, weak charge constraint and energy balance. It inserts the two kicks into a temporary build of the original [gauge solver](thermal_su2.c).

Run `OPENBLAS_NUM_THREADS=1 python3 slope/yukawa.py` from the repository root to regenerate [the results](yukawa.json). It takes about seven minutes on two cores. The other [decay calculation](kinetic.md) changes the same fields in a different way. Adding its particle fraction to this one would count two different histories as one. [The combined calculation](plasma.py) evolves both sources together.
