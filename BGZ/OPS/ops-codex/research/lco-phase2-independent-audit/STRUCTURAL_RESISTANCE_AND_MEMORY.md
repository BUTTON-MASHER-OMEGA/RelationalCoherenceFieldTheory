# Structural resistance, angular resolution and historical memory

## Aligned-neighbor cost is not the full acceptance score

For K fixed aligned relations and a focal turn θ, the raw additional mismatch is exactly

\[
L(\theta)=K(1-\cos\theta)\sim K\theta^2/2.
\]

With only those relations and a zero memory slot, the initiating B1 increase is

\[
\frac K{K+1}(1-\cos\theta)+\frac K{(K+1)^2}(1-\cos\theta)^2.
\]

It is positive for every nonzero turn: a zero first derivative does not, alone, imply an admissible motion away from a coherent state. The quadratic coefficient of raw mismatch grows with K, whereas the mean-normalized score coefficient tends to a constant.

Add one fixed incoming north relation. Now n=K+2, a=1−cos θ, b=1−sin θ, and

\[
C(\theta)=\frac{Ka+b+Ka^2+b^2}{n}-\left(\frac{Ka+b}{n}\right)^2.
\]

At zero, C′=−3/n+2/n² and C″=1−2(K+1)/n². Thus sufficiently small turns improve the score for any finite K in exact arithmetic. A nonzero implementation tolerance still imposes a minimum resolvable score change.

The raw fixed-neighbor equilibrium is `atan(1/K)`. The nearby B1 stationary point has asymptotic angle **3/K**, not the same coefficient as raw mismatch. More generally, a fixed incoming relation at angle φ gives the large-K B1 coefficient `sin(phi)*(3−2 cos(phi))`. These are conditional fixed-neighbor, no-memory statements with a specified orthogonal drive and score. They are not universal susceptibilities of a freely reorienting subsystem.

Independent calculations cover K=1,2,4,7,15,31,63,127 and 14 actual angles from 1e−6° to 90°, producing 112 probes. K times the B1 stationary angle rises toward 3 (.7854 at K=1, 2.9819 at K=127). The one-dimensional stationary-point calculation is a mathematical diagnostic, never a runtime global event selector.

## Finite-step blocking and candidate generation

On the exact source K8 resistance fixture, neighbor-only fractions {.5,1} yield zero accepted post-seed events in two periods. Adding resultants with those **same nominal fractions** yields 54; neighbor fractions {.1,.25,.5,1} yield 54; adding resultants to that bank yields 109. A resultant already points only a small angle away from the current mode when K aligned neighbors dominate, so alpha=1 is not necessarily a large angular step. Nominal interpolation fractions must not be mistaken for angular resolution.

Twelve compliant/anchored receiving runs compare sparse/dense internal connectivity, three banks, and presence/absence of fixed external east pins. With no pins, dense perfect receivers turn about 19.9° under the coarse combined bank versus 43.8° under the richer bank after eight periods. Those are finite-budget transients. Fixed pins reduce the corresponding turns to about 6.6° and 12.8°. The runs remain budget-limited; none is mislabeled an equilibrium or capacity threshold.

Internal coherence can permit collective reorientation, whereas actual fixed neighbors or external pins retain a cost. An isolated uniformly reoriented identity-transport block has zero internal mismatch cost regardless of edge count. This does not prove every local bank can discover or traverse that endpoint. Observed collective fits come from local single-mode updates; no collective-rotation proposal was added.

## Memory replay and bounded sweep

The source report says γ=.5 initial anchors suppress BW3 and shorten BW1. Its code and saved JSON do not. The independent matched sweep spans γ=0,.05,…,1, fixed initial anchors, EMA eta=.25 initial anchors, and pre-existing tension, under every P1–P6 profile on BW3 and the BW1 four-hop chain: **756 runs**.

For the original right-angle BW3 stream with initial anchors, the exact P1 changes are

\[
\Delta C_{seed}=\frac{-27-4\gamma+7\gamma^2}{64},\qquad
\Delta C_{stage}=\frac{-9-2\gamma+7\gamma^2}{64}.
\]

They remain negative throughout [0,1], with upper bounds −.375 and −.0625. At γ=.5, the seed score is −.42578125 and a downstream stage is −.12890625. Every restricted P1 stage therefore survives the entire supported range. EMA does not change this first-write eligibility: each upcoming focal anchor is still its initial anchor before its event. Four-hop BW1 also survives every tested initial-anchor weight. These findings contradict the advertised suppression on these fixtures, without claiming memory can never suppress propagation elsewhere.

The quadratic gamma terms are algebraic consequences of the existing variance of a linearly gamma-weighted memory mismatch; no nonlinear gamma adapter or retuning rule is introduced.

## Pre-existing tension can enable or remove causal dependence

Set the spine anchors to 135° with the same externally supplied gamma; keep graph and opportunity stream fixed. The most favorable anchor difference for an east→north turn is √2 gamma. Under mean-only P5,

\[
\Delta\bar\ell_{seed}=\Delta\bar\ell_{enabled}=(1-\sqrt2\gamma)/8,
\quad \Delta\bar\ell_{skipped}=(3-\sqrt2\gamma)/8.
\]

For γ>1/√2, the seed and all four net-generating stages are accepted in C and rejected in the skip stream, without a dispersion term. At γ=.75 the independent result and source-evaluator crosscheck give L=17→22. This is a constructed admissible memory-tension family, not an inferred temporal weight or probability of such histories.

Other profiles respond differently. At γ=.75, P2 admits three intermediate stages but blocks the terminal stage because its complete affected scores include four low-degree terminal pads. Under P1/P4, these tensioned stage proposals can already be accepted without the seed, removing the counterfactual dependence even when all stages commit. Counting commits alone would falsely label that a seed-caused cascade. P6 ignores the memory term and retains the original memory-free comparison.

No scalar gamma is identified with directional concentration, raw structural curvature, degree or upstream constraint density. The anchor is a directional historical summary; no full RCD elimination history is implemented. Memory weights are varied externally within [0,1], never inferred or retuned by LCO. The effect depends on anchor orientation, scorer, participant scope and proposal bank, rather than a universal “memory damps mismatch” rule.
