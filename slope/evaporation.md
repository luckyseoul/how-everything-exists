# Can a hot gas absorb the leftover Higgs energy?

**Speculative.** A gluon hitting a Higgs wave can make a bottom quark and its antiparticle. This channel stays open over part of the spectrum even when a large Higgs field makes tops and W bosons heavy. In a thermal gas we find rates big enough to matter. Whether those rates act on enough of the [remaining field energy](fermions.md) is unresolved.

**Higgs conversion alone falls short.** In the [same interval](handoff_gas.json) the Higgs accounts for 126.78, weak fields for 30.17 and collective currents for 7.63. Converting every bit of Higgs and fermion energy would still put only 86.32% into the gas. At least 48.85% of the combined weak and collective energy would also have to reach it, directly or through the Higgs. We use the same assumption as the original budget that any unconverted share survives as unseen radiation.

## How fast would it have to happen?

Use ξ = 4.5, top input 171.3 GeV, seed 73, side 32 and 48³ cells in [plasma.json](plasma.json). The averages over $2.5<x\le2.8$ give total energy 276.31, light particles 85.98 and tops 25.75. The radiation budget asks for 93.00% visible. Use $x=\ln(a/a_{\rm end})$ and set $a_{\rm end}=1$.

Suppose the light particles have already shared their energy with a bath. Credit the tops separately in the second row. Assume the rest redshifts like radiation and loses energy exponentially at rate $\Gamma$. At fixed $aT$ the following **mean** rates would just meet the budget by $x=11.647$, the original time of visible and kinetic equality.

| Initial credit | Share of remainder that must convert | Required $\int\Gamma\,dt$ | Required $\Gamma/T$ |
| --- | ---: | ---: | ---: |
| Light particles | 89.84% | 2.287 | $7.68\times10^{-10}$ |
| Light particles and tops | 88.25% | 2.142 | $6.73\times10^{-10}$ |
| Light particles, start at $x=11$ | 89.84% | 2.287 | $1.12\times10^{-9}$ |

These are comparison scales. For initial credit $R$, total $E$ and required fraction $f$, the needed integral is $\ln[(E-R)/(E(1-f))]$. Take $aT/H_{\rm end}=[30R/(\pi^2 g_*)]^{1/4}$ with $g_*=106.75$. With only gluons and five massless quark flavors in the initial gas, $g_*=68.5$ gives $6.87\times10^{-10}$ in the first row, holding the eventual radiation budget fixed.

We integrate $H_{\rm end}\,dt/a=a\,da/\sqrt{A+B a^2}$, with $A=(H_{\rm end}/M_{\rm Pl})^2 E_{\rm old}a_{\rm eq}^2/3$, $B=(H_{\rm end}/M_{\rm Pl})^2(E+D)/3$ and the reduced Planck mass. This keeps the kinetic normalization, original equality scale and unseen radiation $D$ from [weak.json](weak.json). $E_{\rm old}$ there is 272.24. The equality time in a partly heated history could differ.

## Which particles could do it?

Recover the root mean square Higgs field from the saved W mass squared, $h_{\rm rms}=2\sqrt{\langle m_W^2\rangle}/g$. Use the **light energy only** for a temperature scale. At the last step the light spectrum still needs about 60% of its energy redistributed to match a thermal spectrum. No temperature has been measured.

| Sample | $h_{\rm rms}/T$ | $m_W/T$ | $m_t/T$ | $m_b/T$ |
| --- | ---: | ---: | ---: | ---: |
| At the largest Higgs excursion | 42.62 | 11.72 | 15.07 | 0.254 |
| From the late averages | 12.34 | 3.39 | 4.36 | 0.074 |
| Last step | 2.56 | 0.70 | 0.91 | 0.015 |

These masses come from the Higgs background alone. We use $g=0.55$, $y_t=0.5$ as on the grid and $y_b=0.00844$ for illustration. A bottom quark can stay light when the top is scarce. The large change between the mean and last step warns against treating every point as the same static field.

Two published limits help judge which rates to try.

- **Small disturbance in a symmetric plasma.** Integrating the weak SU(2) contribution to scattering in [Eriksson and Laine, equations 5.4–5.5](https://arxiv.org/abs/2404.06116) gives a friction coefficient about $0.011T$ at an illustrative Higgs mass $0.35T$, using $m_D^2=11g^2 T^2/6$. The paper studies nearly homogeneous disturbances near an electroweak transition. It uses an expansion for soft momenta. The large late Higgs amplitude rules out applying this result throughout.
- **Very slow field with a heavy colored partner.** The gauge plasma can absorb energy through virtual heavy quarks. In [Mukaida and Nakayama, equations 2.9–2.10](https://arxiv.org/abs/1212.4985), inserting one color triplet with index $1/2$, $h/T=12.34$ and $\alpha_s=0.0376$ gives a local estimate $\Gamma/T\sim4\times10^{-8}$. This assumes a thermal plasma, a heavy partner and frequency much **below** $\alpha_s T$. The frequency examples below violate that last condition. We use neither published limit for the conversion test.

## One scattering channel with heavy tops absent

We calculate the relaxation of a small excess of neutral Higgs quanta at rest via $h+g\leftrightarrow b+\bar b$. For the reverse reaction see [Dicus and coauthors, equation 13](https://arxiv.org/abs/hep-ph/9811492). We evaluate the two tree diagrams directly. Neglect external gluon and bottom masses in the hard region, keep the Yukawa vertex $y_b/\sqrt2$ and use a thermal gas at zero chemical potential.

In units of $T$, let $w$ be the mode energy, $p$ the gluon momentum and $c$ the cosine of the center-of-mass angle between the gluon and bottom. Then $s=w^2+2wp$, $t=-wp(1-c)$ and $u=-wp(1+c)$. Averaging over incident gluon spin and color,

$$
\frac{d\sigma}{dc}=\frac{g_s^2 y_b^2}{64\pi(s-w^2)}
                     \frac{s^2+w^4}{tu}.
$$

The outgoing energies are $e_\pm=(w+p\pm pc)/2$. With Bose and Fermi distributions $n_B,n_F$ and 16 gluon states, the net rate of loss of the excess is

$$
\frac{\Gamma}{T}=16\int\frac{p^2 dp}{2\pi^2} n_B(p)
 \int dc\,\frac{d\sigma}{dc}
 [1-n_F(e_+)][1-n_F(e_-)]\,(1-e^{-w}).
$$

The last factor subtracts the inverse reaction. Restrict to $p>4$, $|c|<1/2$ and $\min(-t,-u)>K g_s^2$, keeping exchanges away from thermal mass scales. Vary $K$ to test how much comes from the edge of this approximation. At $10^9$ GeV take $g_s=0.6872$ and $y_b=0.00844$ from [Antusch, Hinze and Saad, table 2](https://arxiv.org/abs/2510.01312). Numbers are $\Gamma/T$.

| $w$ | $K=3$ | $K=5$ | $K=8$ |
| ---: | ---: | ---: | ---: |
| 0.2 | 4.19 × 10⁻¹⁰ | 3.74 × 10⁻¹² | 3.12 × 10⁻¹⁵ |
| 0.4 | 1.18 × 10⁻⁸ | 1.26 × 10⁻⁹ | 3.68 × 10⁻¹¹ |
| 0.7 | 1.97 × 10⁻⁸ | 1.23 × 10⁻⁸ | 1.91 × 10⁻⁹ |
| 1.4 | 1.76 × 10⁻⁸ | 1.76 × 10⁻⁸ | 1.51 × 10⁻⁸ |

A softer Higgs mode needs a rarer, more energetic gluon to pass the cuts. The cuts select a portion of a vacuum scattering calculation. They scale with $g_s^2$ because the [asymptotic thermal quark mass squared](https://arxiv.org/abs/hep-ph/0608012) includes $g_s^2T^2/3$. They give no rigorous lower bound on the full thermal rate. The medium changes the particle energies and the scattering amplitudes. We omit soft exchange, repeated scattering and other channels.

## What if the gas heats as it absorbs energy?

Two estimates motivate testing $w=0.7$. Putting all nonfermion energy into a single harmonic Higgs oscillator with the measured mean square amplitude would give $w=0.664$. Evaluating $\sqrt{V''(h_{\rm rms})}/T$ at $x=2.8$ with the late mean amplitude and the [running quartic](lattice.py) gives 0.693. Both are rough. The actual grid contains spatial gradients and weak fields. Neither estimate measures the frequency spectrum.

There is also a timing check. The [mean Higgs radius](handoff_gas.py) has seven maxima in the late interval. Their median spacing is 4.009 in conformal units, giving a characteristic angular frequency $1.25T$ for the radius. A signed oscillation through zero would give two radius maxima per cycle, or $0.63T$ for that oscillation. The radius alone cannot tell us whether the field crosses zero.

For a deliberately simple test, assume **all** energy beyond the light particles can feed this one channel and that the gas equilibrates immediately. Let the unconverted comoving energy $U$ decline as $dU/dt=-\Gamma U$ and use $E-U$ to update $aT$. Interpolate the two couplings linearly in $\ln T$ between the table entries at $10^7$, $10^9$ and $10^{12}$ GeV. Try fixed comoving frequency $a\omega$ and a decreasing one proportional to $U^{1/4}$, motivated by a quartic oscillator. Start at $x=2.8$. Stop at the required 93.00% or report the share at $x=11.647$.

| Cut | Fixed $a\omega$ | Decreasing $a\omega$ |
| ---: | ---: | ---: |
| 3 | Reaches the target at $x=9.85$ | Reaches it at $x=10.18$ |
| 5 | Reaches it at $x=10.43$ | 92.38% |
| 8 | 84.12% | 68.40% |

**The transfer can be fast enough under specific assumptions.** A real test needs the energy and frequencies of the Higgs modes, a way for the other fields to feed those modes, and the gluon and bottom distributions as they develop. In particular, the Higgs rate cannot be assigned to trapped weak fields or collective currents without showing that exchange. We do not add the separate published rates, infer a new heat yield or refit the sky.

## Reproduce

Use the saved [plasma](plasma.json), [energy breakdown](handoff_gas.json) and [background](weak.json). Run `OPENBLAS_NUM_THREADS=1 python3 slope/evaporation.py` from the repository root. The [code](evaporation.py) checks the scattering formula with explicit spin traces and gluon polarizations, verifies detailed balance, refines the momentum and angular integrals and halves the maximum time step. See [evaporation.json](evaporation.json).
