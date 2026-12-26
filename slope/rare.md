# Can a very large starting patch break the two weaker settings?

**Speculative.** Yes, in this classical grid calculation. We deliberately made one patch unusually strong. At both [settled settings](weak.md) it grew past four times the scale where the Higgs self-interaction changes sign. This happened well before the interval used to estimate the available energy. The original seven starts still stand. The new tests say nothing about how often such growth would happen, or whether the physical vacuum would decay.

## What changed

Start with seed 73 on each final background in [weak.json](weak.json), top input 171.3 GeV and Higgs mass 125.2 GeV. Hold the history fixed. Use the same box of side 32, initial cutoff 3.6 and weak coupling 0.55 as [the gauge solver](thermal.md). We want a broad patch with enough momentum to grow. As in the [earlier search](stability.md), a cheap linear calculation picks out a combination of starting waves that would make such a patch.

Use $x=\ln(a/a_{\rm end})$. The combination measures one real Higgs component at the origin at $x=1.4$ in the linear calculation. Keep $0<k\le 2.1$ for this measurement and smooth the result by multiplying by $\exp(-k^2/2)$. Express it as a weighted sum of the independent starting Gaussian draws and divide the weights by their length. This gives a single number with mean zero and standard deviation one.

With normalized weights $w$ and draws $z$, replace $z$ by $z+(s-w\cdot z)w$. This sets the number to $s$ and leaves all perpendicular combinations untouched. We keep every original mode through 3.6 in the actual evolution. The linear weights use the 48³ grid even on refinement. The code checks the corrected draws by recovering them from the initial field and velocity, adjusts the vacuum subtraction, then imposes the gauge constraint as usual.

These are **imposed sizes**. The original projections were +0.324 and +0.508. We chose +8 and +14 after trial runs. Neither value is a measured boundary, a count of independent patches or a significance for the model.

## How far the field went

The first crossing is when any cell reaches $\mu_0=8.414\times10^{13}$ GeV, with $\mu=\sqrt{H^2+h^2}$. Entries give $x$. The energy estimate in [weak.md](weak.md) uses $2.5<x\le 2.8$.

| Test without decays | ξ = 4.5, +8 | ξ = 4, +14 |
| --- | ---: | ---: |
| First crossing, 48³, step 0.01 | 1.6097 | 1.4562 |
| Twice the scale, 48³, step 0.02 | 1.6945 | 1.5795 |
| Four times, 48³, step 0.01 | 1.7106 | 1.6026 |
| Four times, 48³, step 0.005 | 1.7104 | 1.6021 |
| Four times, 64³, step 0.01 | 1.7084 | 1.6017 |

Changing the grid moved the fourfold stop by less than 0.003. Halving the step moved it by less than 0.0005. On those three pairs of runs the energy discrepancy stayed below 0.1% and the charge error below $10^{-9}$. These checks concern the time of the excursion. They do not resolve how the patch evolves beyond it.

**The outcome near the edge depends on the grid.** We reduced each imposed number by two and used step 0.02. At ξ = 4.5, +6 stayed below the first zero through $x=2.1$ on 48³ cells. At ξ = 4, +12 reached $1.14\mu_0$ and finished at $x=2.1$ on 48³ cells. On 64³ cells the same +12 start hit $4\mu_0$ at $x=1.7713$. We cannot assign a reliable boundary between the two outcomes.

## What if the decay products push back?

We switched on [nine modeled decay channels](thermal.md) and the [uniform gas calculation](screening.md). It credits the energy lost by the fields to a gas that fills the lowest momenta first. The first row turns off its push on the Higgs. The others give the gas either 90 light states with coupling 0.03, or 12 top states with coupling 0.5. These are hypothetical allocations of the same decay channels. They do not calculate which particles actually appear.

| Fourfold stop in $x$, 48³, step 0.01 | ξ = 4.5, +8 | ξ = 4, +14 |
| --- | ---: | ---: |
| No response | 1.7091 | 1.6026 |
| Light states | 1.7113 | 1.6035 |
| All tops | 1.7577 | 1.6150 |

Even giving the entire deposit to tops delayed the stop by only 0.049 and 0.012, respectively. At the first crossing the gas added 0.0247 and 0.0165 to the squared Higgs mass in conformal units. The curvature terms were −0.181 and −0.322. A uniform gas misses any tendency for particles to cluster in or avoid the growing patch.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 python3 slope/rare.py` from the repository root to regenerate [rare.json](rare.json) with [rare.py](rare.py). This takes several minutes on two cores. None of these tests supplies a heat estimate.
