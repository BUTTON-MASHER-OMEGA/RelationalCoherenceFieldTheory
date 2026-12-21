# Phase 4L | Resistance without assigned memory

**Preparation predicted which neighborhood shifted less. The two proposed measures of update cost did not reliably predict the winner between equally prepared sides.** All trials used the unanchored Phase 4E update. No imposed memory coefficient, extra inertia term or age variable was involved.

## Strongest observation

Let one side settle for 32 isolated sweeps before the encounter. Give the other side zero or four. Both have eight modules, four internal neighbors per module and two contact links per neighborhood. Swap which side receives more preparation. Measure the shift relative to each side's disconnected twin. The sign of the difference after averaging both assignments is the per-environment score.

| Comparison | Lower shift for 32 sweeps at contact end | Individual assignments | Median shift, less prepared | Median shift, 32 sweeps | Lower shift after separation |
|---|---:|---:|---:|---:|---:|
| Exploration, 0 vs 32 | 24/24 | 44/48 | .1593 | .0525 | 24/24 |
| New seeds, 0 vs 32 | 16/16 | 31/32 | .1817 | .0489 | 16/16 |
| Same new seeds, 4 vs 32 | 16/16 | 29/32 | .1984 | .0515 | 16/16 |

Each median is taken over per-seed role averages. Shift is a quaternion-set chord distance. In the fresh versus prepared validation the median shift after 24 disconnected recovery sweeps was .1826 versus .0480. These numbers describe stability of orientation relative to a twin, not transfer of the prepared side's orientation to its partner.

![Mixed preparation results across the exploratory seeds](comparison.png)

During contact the more prepared side had **larger internal disagreement** among its right symmetry sets in 22/24 exploratory environments and 12/16 validation environments in each comparison. The validation medians for 0 vs 32 were .0401 and .0520. Greater resistance to a collective shift can coexist with different local responses. We did not determine whether that distortion causes the resistance.

## Original prediction test

The planned comparison gave both sides 32 preparation sweeps at equal degree. Larger immediate score curvature K identified the less shifted side in 14/24 trials (exact 95% interval 37–78%). More collateral adjustment C identified it in 10/24 (22–63%). At the end of recovery the scores were 16/24 and 10/24. Both intervals for the primary outcome include chance. K varied little among the prepared sides (.2969–.3062). All 48 prepared sides had higher K than their own fresh versions, but that separation between stages did not translate into reliable ranking within the later stage.

The planned both-prepared versus both-fresh comparison gave a smaller mean contact shift for prepared pairs in 21/24 seeds and a smaller residual in 21/24. This motivated the mixed comparison above. One should distinguish preparation from elapsed time. The optimizer carries no history across the branch beyond the configuration itself. Settling toward a stationary state and changes in local score gradients remain possible explanations. A common rigid turn of an isolated side preserves all internal scores exactly, so an internal scalar cost for rigid reorientation cannot be obtained from those scores alone.

## Connectivity control

Under unequal degree, the degree-six side showed less internal disagreement and less closest-angle change at contact end in 24/24 runs. It shifted less in 17/24. The higher curvature instead belonged to the degree-two side in all 24. A bridge is a smaller share of the denser side's local score. Reweighting it to roughly equalize the external fraction reduced the denser side's displacement advantage to 9/24, with less internal disagreement in 17/24. This sensitivity check changes the directional contact weighting. It cautions against interpreting degree as intrinsic inertia.

## Limits and next discriminator

This is an operational resistance result in a finite rigid-module toy. Neither a universal memory-mass coefficient nor physical inertia follows. The clean next test is to compare neighborhoods matched for residual internal gradient and stationary score but reached through different preparation paths. Any difference must be retained in current relational state or in an explicitly identified additional state variable.

[Methods and reproduction](METHODS.md) · [Initial plan](PLAN.md) · [Predictor results](predictions.csv) · [Mixed controls](controls.csv) · [New seeds](validation.csv)
