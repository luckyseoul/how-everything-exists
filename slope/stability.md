# Stability at a top input of 171.3 GeV

**Speculative. The reference realization survives the finite calculation. Other realizations of the same model run away.** This is a limitation of the [Union3 candidate](sound.md) even before asking whether the Higgs energy becomes heat. The four starts that fail here all survive at [weaker couplings](weak.md), with the weak force added. The test fixes the refitted background, ξ = 5, four real components and a Higgs mass of 125.2 GeV. We change one input at a time. The only forces here are those in the [original scalar calculation](lattice.md). The time variable is $x=\ln(a/a_{\rm end})$.

## Changing the initial fluctuations

- Seeds 0 through 95 all finish the early test through $x=2.1$. Three boxes with twice the side length and unchanged cell size also finish. The original seed 73 reproduces the energy 196.04 at $x=2.8$ using the original averaging window. Halving the time step gives 196.17 and going to 64 cells per side gives 195.31.
- To look for exceptions we ranked **1,952 more seeds** (96 to 2047). We first propagated the same Gaussian draws with the quartic interaction switched off to $x=1.4$. We retained $0<k\le2.1$, smoothed by $\exp(-k^2/2)$ and ranked by the largest radial amplitude on a 24³ grid. For the top eight draws we restarted the original nonlinear calculation from the beginning, with the original modes, normalization and cutoff.
- **Seeds 1083, 181, 301 and 1598 hit the growth stop.** Each repeats at 64³ with half the time step. Removing the initial modes above 3.2 instead of 3.6 while preserving the lower modes also leaves all four stops. The eight were selected for stress testing. Their failure fraction cannot estimate a cosmological decay probability.

For seed 1083 the peak and volume are sampled at the first step at or after $x=1.68$, before the field reaches the stop. The volume counts all cells where the running scale exceeds the first zero of the quartic, in comoving units of $(a_{\rm end} H_{\rm end})^{-3}$. This checks whether growth is confined to a single cell.

| Cells per side | Maximum time step | Peak in GeV | Cells above zero scale | Volume | Stop at x |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 48 | 0.04 | 1.679 × 10¹⁴ | 49 | 14.52 | 1.7091 |
| 64 | 0.02 | 1.678 × 10¹⁴ | 112 | 14.00 | 1.7064 |
| 80 | 0.01 | 1.680 × 10¹⁴ | 213 | 13.63 | 1.7057 |

The stop at rescaled amplitude 1,000 limits the calculation. We cannot infer vacuum decay from it. Gauge fields, fermions, thermal corrections and the response of the expansion to the fluctuations are absent.

## How close is the barrier?

Use the instantaneous physical Higgs potential $V=\xi Rh^2/2+\lambda(\mu)h^4/4$ and the running fit of [Laverda and Rubio](https://arxiv.org/abs/2402.06000), equations 5.1–5.4. Their Appendix B uses a different background and a single real scalar. Here $R$ comes from the evolving background. The physical potential uses $\xi R$ even though the conformally rescaled field equation contains $\xi-1/6$.

Write $y=h^2/H_{\rm end}^2$, $c=H^2/H_{\rm end}^2$, $r=y/(y+c)$ and $L=\ln[H_{\rm end}\sqrt{y+c}/(q_0 M_{\rm Pl})]$. Then

$$
 \frac{V'(h)}{hH_{\rm end}^2}=\frac{\xi R}{H_{\rm end}^2}+F(y),
 \qquad F(y)=y[\lambda_0+b(L^2+Lr/2)].
$$

Below the first quartic zero $L\le-\sqrt{-\lambda_0/b}<-8$. There is a unique maximum of $F$ on this interval for the sampled history. The code checks opposite derivative signs at the ends and uses

$$
 (y+c)F''(y)/b=L(3-3r+r^2)+1.5r-0.75r^2<0.
$$

When the maximum of the right side of the force equation goes negative, the inner barrier is absent. Two time grids locate the disappearance at $x=0.3913$ and the return at $x=1.5514$. This instantaneous test neglects gradients and the field velocity. A local peak can pass the barrier and return. Seed 73 reaches 1.20 times the barrier amplitude at its peak. Seed 57 even reaches $9.97\times10^{13}$ GeV, beyond the quartic zero near $8.41\times10^{13}$ GeV, yet finishes through $x=2.8$ on both grids and at half step.

## Changing the inputs

Starting with seeds 73, 11 and 19, the early outcomes are identical across the three for each change below. The more sensitive cases were checked again for seed 73 at 64³ and half step.

| Changed input alone | Finishes to x = 2.1 | Reaches stop |
| --- | --- | --- |
| Top input in GeV | 171.29, 171.305 | 171.31, 171.32 |
| Higgs input in GeV | 125.22 | 125.18 |
| Multiplier on the running scale μ | 0.5, 1.1 | 1.25, 2 |

The refined tests repeat the stops at 171.31, 125.18 and 1.25, respectively. Changing μ inside the fitted quartic alone is a sensitivity test. It gives no calibrated theory error. Differences this small in the input masses cannot be interpreted as a precise experimental cutoff.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 python3 slope/stability.py` from the repository root to regenerate [stability.json](stability.json). To check seed 1083 directly in the original solver, run the following from `slope/` in a fresh Python process.

~~~python
import json
import lattice
case = json.loads((lattice.HERE / 'repeat.json').read_text())['5.0']
lattice.OVERRIDE = case['run']
print(lattice.simulate(**dict(case['field']['params'], seed=1083)))
~~~
