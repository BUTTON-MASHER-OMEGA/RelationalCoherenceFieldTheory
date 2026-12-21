# Phase 4F | Can a fresh exterior read the core after peak compression?

**Primary result: 23/32 correct on the original backgrounds (71.875%), with the same 23/32 on their mirrors. The late exterior missed the prespecified 75% accuracy threshold.** The two-sided grouped label-swap test gave p = 0.015625. The result supports a detectable association in this toy. It falls short of the two-part criterion for reliable decoding.

## Exterior-only decoding

The input is one bit in the handedness of a five-module decomposition of a 600-cell. The output uses the 19 exterior modules alone. Each count below excludes mirror repeats. The p-values group each seed with its mirror. Only the final late observation is primary.

| Contact | Sweep 56, before forked state evolves | Sweep 112, last contact | Sweep 192, after release | Final grouped p |
|---|---:|---:|---:|---:|
| Continuous | 26/32 | 25/32 | 25/32 | 0.003906 |
| Late, previously isolated exterior | 16/32 | 24/32 | 23/32 | 0.015625 |
| Disconnected | 16/32 | 16/32 | 16/32 | 1 |

Every disconnected exterior was identical between its two inputs. In the late arm the sign changed between 112 and 192 in one of 32 original trials. At 192 the smallest absolute late score was 0.0040. The largest sign-adjusted mirror discrepancy was 0.000038 or less and no mirror predictions disagreed after reflection.

The 16 paired environments explain why the accuracy and p-value give different impressions. In seven, the late exterior predicted both inputs correctly. In nine it gave the same prediction for both inputs, getting one right. None reversed both. Under the paired sign-flip null only seven clusters affect the test statistic, and all seven favor the true assignment. This yields 2/128. It is not an estimate of the probability that the hypothesis is true.

## The core still carried the bit

At sweep 56 none of the 32 original loaded cores matched the 600-cell spectrum. Yet the sign read the original bit in 27/32 cores. This is the same saved core used in both continuations. In the late arm, 22 of those 27 later produced the correct exterior sign. Only one of the other five did. This post hoc split is descriptive.

After release, 27/32 late cores matched the 600-cell spectrum and five matched the earlier 3+2 angular signature. In the continuous condition the counts were 29 and three. These shape labels do not establish handedness.

**Interpretation.** Direct contact during the initial loading ramp was unnecessary for the late exterior to show an association with the input. The exterior first met a core that still carried the bit during the final 20 sweeps of maximum contact. It could read a residual difference. This design does not identify whether transfer happened during those 20 sweeps or during unloading. It cannot demonstrate information returning after erasure. No radiation, quantum unitarity or black-hole dynamics were simulated.

The next discriminating control would start an unexposed exterior at sweep 77, when unloading begins, alongside a branch with contact only during sweeps 57–76. Hold the initial core fixed across each comparison and measure the exterior after the same isolated relaxation interval.

See [protocol](PLAN.md), [methods](METHODS.md), [summary](summary.csv) and [individual observations](observations.csv).
