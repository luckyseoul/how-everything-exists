# The 171.3 GeV solution against the microwave sky

**Conditional result.** The original settings fit Planck poorly relative to flat ΛCDM. A small change to the matter densities, expansion rate and primordial amplitude recovers most of the loss. The adjusted example fits the combined data about as well as flat ΛCDM. Both adjusted histories still hit the [weak gauge field stop](thermal.md) before the interval in which we estimated the heat. [Two later histories](weak.md) avoid it.

Most of the original miss comes from [how its distances were fitted](sound.md#correction-the-skys-numbers-have-to-move-too). That fit held the sky's matter still while adding radiation. The joint adjustment below raises the matter density by 0.0015, and the [forecast](sky_shift.py) calls for 0.0016.

## What changed

The [original iteration](sound.md) used three numbers from the cosmic microwave background (CMB). Here we replace all three with the [Planck 2018 temperature and polarization likelihoods](https://arxiv.org/abs/1907.12875) and [lensing reconstruction](https://arxiv.org/abs/1807.06210). We use the released spectra and likelihoods. We did no new map cleaning. The joint test adds the [DESI DR2 distances](https://arxiv.org/abs/2503.14738) and Union3 supernovae used in the iteration. The galaxy sound ruler is recomputed at every cosmology. The supernova brightness offset is free.

The entries below are changes in the score $-2\ln L$ including nuisance parameter penalties. Lower is better. Each column compares with flat ΛCDM fitted to **that column's data**. Numbers to two decimals identify the runs. Numerical changes of a few tenths are possible.

| History | Planck only | Planck + DESI + Union3 |
| --- | ---: | ---: |
| Original field and densities | +20.97 | +9.88 |
| Adjusted field, rebuilt from the bubble | +3.27 | −2.17 |

For the original point we keep the [saved solution](repeat.json) at top input 171.3 GeV, Higgs mass 125.2 GeV and curvature coupling ξ = 5. We fit the optical depth $\tau$ and all 21 free foreground and calibration parameters. The chosen starting values include the results of an earlier distance fit. This is a consistency test on overlapping data.

For the adjusted point, we also vary $H_0$, the physical baryon and cold matter densities, and the overall power. We hold the tail rate $\lambda=0.90039$, curvature $\Omega_k\simeq+0.001526$, bump shape and mass inputs fixed. The comparison has six cosmological parameters, including its own tilt, with a power-law scalar spectrum, no tensors, standard radiation, flat space and constant dark energy. Neither the number of fitted quantities nor the selection of the example supports a significance claim from this table.

## Where the difference comes from

| History | High multipoles | Low T | Low E | Lensing | Penalties | Planck total | DESI | Union3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 2360.75 | 23.23 | 396.26 | 11.37 | 3.27 | 2794.88 | 10.21 | 22.61 |
| Flat, Planck fit | 2344.25 | 23.13 | 396.05 | 8.81 | 1.68 | 2773.92 | 29.43 | 26.42 |
| Field, Planck fit | 2346.49 | 23.35 | 396.19 | 9.13 | 2.03 | 2777.19 | 23.75 | 22.52 |
| Flat, joint fit | 2346.82 | 22.31 | 397.37 | 8.90 | 1.67 | 2777.08 | 12.44 | 28.31 |
| Field, joint fit | 2348.67 | 23.57 | 396.87 | 9.17 | 2.34 | 2780.62 | 12.51 | 22.53 |

About 16.5 of the original 21 points come from the high multipoles, which measure smaller angles. For the two joint fits the field loses 3.54 points on the sky and 0.07 on galaxy distances. It gains 5.78 on Union3. The combined difference is small and depends on the supernova sample. The absolute scores include arbitrary data constants.

| Run | $H_0$ | $\omega_b$ | $\omega_b+\omega_c$ | $10^9 A_s$ | $\tau$ | Conditional $\Delta N_{\rm eff}$ | Gauge stop $x$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 67.187 | 0.022274 | 0.141594 | 2.09993 | 0.05537 | 0.11158 | 1.6759 |
| Field, Planck fit | 66.435 | 0.022430 | 0.144560 | 2.11367 | 0.05481 | 0.11138 | 1.6736 |
| Field, joint fit | 67.039 | 0.022547 | 0.143120 | 2.12271 | 0.05802 | 0.11123 | 1.6729 |

$H_0$ is in km/s per Mpc. The physical densities $\omega_i$ are $\Omega_i h^2$ with $h=H_0/100$ in those units. The last column uses seed 73, 48³ cells and the nine-channel loss test. The largest running scale reached four times the first zero of the quartic at $x=\ln(a/a_{\rm end})$ as shown. The scalar heat estimate uses $2.5<x\le2.8$. **No stopped run supplies a heat estimate.** All sky scores assume that the energy obtained without gauge fields became visible heat.

## How we calculated it

1. Start with the [open scalar and tensor modes](primordial.md). [CAMB](https://github.com/cmbant/CAMB) evolves these through recombination and lensing. The background uses the exponential tail matched to today's density, with a canonical sound speed and time-dependent pressure. The present pressure-to-density ratio agrees with the reconstructed field to within $10^{-5}$. The early field is treated as frozen by the start of this late integration. The extra energy in short waves is modeled as adiabatic free-streaming radiation. Both fits use one 0.06 eV neutrino, the CAMB helium prediction and the Mead 2016 nonlinear prescription. We have no calculation of a separate entropy perturbation or a discrete supercurvature mode.
2. Evaluate the [ESA release](https://pla.esac.esa.int/pla-sl/data-action?COSMOLOGY.COSMOLOGY_OID=151902) with [clipy](https://github.com/benabed/clipy). Use all 2,289 high-multipole Plik TT, TE and EE entries with their covariance, Commander temperature and SimAll E polarization at multipoles 2–29, and lensing at 8–400. Use the bundled Plik prescription for dust, calibration, fixed noise and polarization terms. Apply one common calibration prior $1\pm0.0025$ and the combined Sunyaev–Zeldovich prior $A_{\rm kSZ}+1.6 A_{\rm tSZ}=9.5\pm3$ as in [Cobaya](https://github.com/CobayaSampler/cobaya/tree/master/cobaya/likelihoods/planck_2018_highl_plik). The [likelihood code](sky_likelihood.py) records the parameters and widths.
3. Search locally with symmetric CAMB differences. Keep the field spectrum shape and radiation fixed during this search. The [optimizer](sky.py) uses a smooth version of the stepped SimAll table for directions. It projects the Plik quadratic form onto the channel templates for speed. Each proposed point gets fresh CAMB spectra, a nuisance refit and the original likelihood including the SimAll steps. The direct and projected Plik scores agree within $10^{-5}$. Retain the lowest direct score visited. See [all steps and starting-resolution fits](sky.json).
4. [Increase the numerical accuracy](sky_checks.json) from 1 to 1.3, increase lensing accuracy from 1 to 3 and raise the requested maximum multipole from 2550 to 2800. Refit nuisance parameters at the same cosmology. The table uses these higher-resolution scores for the original and flat models. The starting-resolution differences were +21.19 and +9.98 at the original settings.
5. For each adjusted field point [rebuild the bubble](sky_return.py), retuning the potential scale, drop and bump position. Iterate the four-component scalar heat with the new radiation budget. Both iterations agree in heat to better than 0.02%. Recompute the continuum spectrum, radiation, expansion, recombination and high-accuracy likelihood, refitting the nuisance parameters. The rebuilt score shifts by less than 0.02 from the corresponding higher-resolution profile. The [rebuilt records](sky_return.json) include the separate gauge tests. We did not optimize the full nonlinear heating calculation at every likelihood step. These are local fits, with no posterior or global exclusion test.

## Sensitivity

At the original parameters and identical foreground settings, replacing the continuum by a power law changes the Planck score by +0.019. The alternate bubble-wall continuum changes it by less than 0.001 at the sampled momenta. Smoothly suppressing both spectra below $k R\simeq5$ changes it by −0.003. See the [separate quadrupole check](primordial.md#scattering-off-the-bubble-wall) for the very low momenta that CAMB misses. Removing all extra radiation while fixing everything else costs about 171 points. That experiment shifts the acoustic scale without allowing the other parameters to compensate. It gives no detection of extra radiation.

## Reproduce

Use Python 3.12, GCC, NumPy 2, SciPy, CAMB 2.0.5 and clipy-like 0.15. Run from the repository root with the saved [Union3 retest](repeat.json) or regenerate it first using [these instructions](README.md#reproduce-from-the-repository-root). The Planck archive and the CAMB cache stay under the ignored `fits/data/sky/` directory.

~~~sh
python3 -m pip install numpy scipy camb==2.0.5 clipy-like==0.15
sh fits/get_data.sh
sh slope/get_sky.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CLIPY_NOJAX=1
python3 slope/primordial.py
python3 slope/primordial_wall.py
python3 slope/primordial_tt.py
python3 slope/sky.py
python3 slope/sky_checks.py
python3 slope/sky_return.py
python3 check.py
~~~

Set `WORKERS=2` to reduce memory use. The last two sky scripts read the saved profiles, so they can also be run without repeating the full search.
