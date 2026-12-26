# Two settings that survive the weak force

**Later tests.** These are the original histories, with full conversion to heat assumed. [Adding fermions and plasma screening](fermions.md) keeps seed 73 below the instability scale at both settings. [Deliberately amplified patches](rare.md) can still run away. The particle energies have yet to settle into a thermal distribution.

**Speculative.** [Adding the weak force](thermal.md) wrecked the ξ = 5 example. It doesn't wreck the idea. With a top input of 171.3 GeV, the Higgs field stays under control at ξ = 4 and ξ = 4.5 and holds enough energy to dilute the push's leftover ripples. We then repeated the distances, the trajectory and the heating until they agreed, and scored the result on the Planck likelihoods. At 171.35 GeV the scan finds no success. Every coupling tried either runs away or holds too little energy.

This uses Codex's gauge solver, unchanged except that the coupling and the masses can now be set. ξ is how strongly the Higgs field feels the bending of space.

## Why turning it down works

Patches of the Higgs field that point different ways pull on each other, and that strain holds the field back. The weak fields line themselves up with those patches and take up much of the strain. In the ξ = 5 run it falls from 74.5 to 47.2 at $x=1.40$. So the field grows further from the same start. At ξ = 5 that carries it over the top. At 4.5 it ends with more energy than ξ = 5 had without the weak force, 273 against 196.

## The window

Energy at $x=\ln(a/a_{\rm end})=2.1$, in the [units of the radiation calculation](README.md), or where the field passed four times the scale at which its self-interaction changes sign. About 73 is needed. Seed 73, Higgs mass 125.2 GeV, 32³ cells, on the background of the [saved ξ = 5 example](repeat.json).

| Top input, GeV | ξ = 3 | ξ = 3.5 | ξ = 4 | ξ = 4.5 | ξ = 5 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 171 | 15 | 31 | 57 | 95 | 154 |
| 171.1 | 16 | 34 | 64 | 108 | 179 |
| 171.2 | 18 | 39 | 79 | 139 | 236 |
| 171.25 | 20 | 43 | 91 | 175 | 306 |
| 171.3 | 22 | 53 | 121 | 293 | stops at 1.66 |
| 171.35 | 26 | stops at 1.86 | stops at 1.68 | stops at 1.58 | stops at 1.51 |
| 171.4 | stops at 1.85 | stops at 1.68 | stops at 1.56 | stops at 1.47 | stops at 1.41 |

A lighter top leaves more room, and at 171.35 GeV there is none. Below about 171.04 GeV this running quartic never turns negative, so the field has nothing to fall into.

## Trying to break it

All at 171.3 GeV on 48³ cells and up to $x=2.1$, unless it says otherwise. The runs to $x=2.8$ are in the next section.

- **Other starts.** Seeds 11 and 19 survive at both couplings. So do seeds 1083, 181, 301 and 1598, the four that [broke ξ = 5](stability.md) even without the weak force. The energies run from 116 to 121 at ξ = 4 and 282 to 296 at 4.5, counting every check here. Those four were picked for breaking ξ = 5. The [later stress tests](rare.md) change a different part of the initial field.
- **Numbers.** Seed 73 gives 115.8 at ξ = 4 and 282.1 at 4.5. Half the time step gives 115.8 and 282.4, and a 64³ grid 117.6 and 287.8. Energy is accounted for to 0.13% in every run that finishes, and the charge constraint holds to better than one part in a billion.
- **Decays.** With nine channels for the W bosons to decay through, the energies are 121.4 and 296.0.
- **The edges.** At ξ = 5, seeds 73, 11 and 19 all pass four times the zero scale, at $x$ between 1.65 and 1.68. On 48³ cells at 171.4 GeV, ξ = 3 and 3.5 both stop, at 1.82 and 1.67. Weaker couplings than that hold too little energy.

## The whole loop

Each step refits the distances with DESI DR2 and Union3 at the current radiation, with the [sky numbers free to move](sound.md#correction-the-skys-numbers-have-to-move-too). It then solves the bubble and the trajectory, runs the gauge calculation to $x=2.8$, and feeds the energy back. Both settled to within 0.5%. Seeds 11 and 1083 also survive on both final backgrounds.

| | ξ = 4.5 | ξ = 4 |
| --- | ---: | ---: |
| Extra radiation, ΔN_eff | 0.0801 | 0.1838 |
| Curvature Ω_k | +0.00275 | +0.00240 |
| Tail rate λ | 0.860 | 0.881 |
| Pressure over density today, w | −0.890 | −0.884 |
| Tilt, n_s | 0.9673 | 0.9674 |
| Tensor to scalar ratio, r | 0.00287 | 0.00272 |
| Energy at the end, E | 272.8 | 118.9 |
| Temperature at visible and kinetic equality | 7.4 × 10⁷ GeV | 4.0 × 10⁷ GeV |
| Least share of E that must become heat | 93.0% | 96.3% |
| Planck, against the best flat ΛCDM | +7.29 | +12.33 |
| Planck, DESI DR2 and Union3, against the best flat ΛCDM | −2.95 | +1.62 |

The Planck rows are changes in the penalized score $-2\ln L$, as in [sky.md](sky.md), with the same higher accuracy settings. Lower is better. Only the optical depth and Planck's foreground and calibration numbers were fitted to the maps. The matter densities, the expansion rate, the curve and the slope are what the distance fit chose. That fit already uses three numbers from the same sky, so this is a consistency test and gives no evidence for the field. The [earlier example](sky.md), whose distance fit held those numbers still, scores +20.97 and +9.88.

## What this doesn't show

- **Heat.** This grid ends with energy in shaking Higgs and weak fields. See [the follow-up](fermions.md) for quarks and leptons. If the energy that doesn't convert stays as unseen radiation, nearly all of it has to convert, as the table says.
- **The top quark.** [The direct measurement](https://arxiv.org/abs/2402.08713) is 172.5 ± 0.3 GeV, and [a pole mass fit](https://arxiv.org/abs/1904.05237) gives 170.5 ± 0.8. [Published work](https://arxiv.org/abs/1307.3536) puts the edge of full stability at 171.53 ± 0.42 GeV, so our own edge can't be known better than that. Taking it as 171.3 ± 0.42 puts the direct number a little over 2 sigma past it. The direct number and the pole mass aren't quite the same quantity, which adds to the doubt.
- **The weak force done properly.** The fields are classical, the coupling is fixed at 0.55, and hypercharge is missing. [Figueroa, Rajantie and Torrentí](https://arxiv.org/abs/1709.00398) found that the weak force changed little after a different kind of burst. Here it lowers the strongest coupling that works from 5 to 4.5.

## Reproduce

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 slope/weak.py        # about 20 minutes on two cores
python3 slope/weak_sky.py    # after slope/get_sky.sh and fits/get_data.sh; about two minutes
~~~

Records: [weak.json](weak.json) and [weak_sky.json](weak_sky.json).
