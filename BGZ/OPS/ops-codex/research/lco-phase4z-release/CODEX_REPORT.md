# Phase 4Z | Switching off delayed mismatch

The large motion required ongoing delay over the tested interval. Approximate local rhythms were strong during delay. Residual organization recovered much more slowly than speed and was sensitive to weak directions in one restoration.

![Paired comparisons](release.png)

## Design

Reuse 4Y graph 47047, 24 relations, 96 links, symmetric signs in restorations A (0) and B (1), ordinary receiver-specific scoring, uniform delayed dots at 1024 or 4096. Release changes only the delay. The 200000 prefix was replayed against the saved uninterrupted trace and checked on all 276 pairs (maximum discrepancy below 1e-10). Each 400000 release used the actual saved final factor. Keep-delay controls extend only to absolute time 400000. Never-delayed controls start at the original factor. These eight switches share four trajectories on one graph.

## Pattern and motion

For each relation take the time series of its eight live Gram entries during uninterrupted motion from 200000 to 400000. Choose a lag within 25% of twice the imposed delay maximizing centered vector autocorrelation in the first half. Evaluate that lag on the second half with per-link temporal means removed. Also evaluate one and two delays directly. The 96 local measurements overlap.

| Arm / delay | Median selected lag | Median held-out correlation | At one delay | At two delays | Speed ratio kept / released |
|---|---:|---:|---:|---:|---:|
| A / 1024 | 2048 | .836 | -.795 | .836 | 15327 |
| A / 4096 | 8192 | .888 | -.600 | .888 | 4008 |
| B / 1024 | 2112 | .824 | -.582 | .867 | 5535 |
| B / 4096 | 8192 | .789 | -.553 | .789 | 4764 |

These are correlations of deviations from each link's average. They allow amplitude variation. A negative correlation does not require every edge to flip sign. A shared imposed delay can explain the rhythm. We did not isolate a topology-dependent period. Ratios use median RMS live-pair change per unit over 64-unit samples during absolute time 300000 to 400000 following the early switch. All eight releases slowed in the first 1024 units. Several had secondary bursts. At 300000 to 400000 after release median speeds were 3.09e-8 to 5.55e-7.

## Recovery

At 400000 after release, RMS gaps from matched never-delayed controls were .117 to .283 across all pairs and .051 to .118 on live links. Gram participation rose from 1.11–2.51 at release to 3.60–4.44, versus 4.49–5.05 without delay. Participation measures concentration, not spatial dimension.

Follow the four later releases to two million units after switch. Compare unchanged releases to a normalized random factor perturbation of scale 1e-8 per row, and a companion perturbation projected into the leading three right singular directions and then tangent-projected. Match the displacement of each row to within 1e-14. The companion is biased toward dominant modes, not exactly confined to them after tangent projection. These are external sensitivity tests. The broad perturbation can repopulate nearly lost directions. It is not an endogenous update.

| Arm / delay | Unchanged gap | Dominant-biased gap | Broad gap |
|---|---:|---:|---:|
| A / 1024 | .065758 | .065767 | .000154 |
| A / 4096 | .095204 | .095209 | .000141 |
| B / 1024 | .014747 | .014646 | .013458 |
| B / 4096 | .013366 | .013359 | .013437 |

The effect in A is consistent with slow recovery of suppressed modes. One random draw per arm, a finite horizon and double precision preclude claims of permanent memory or separate attractors. B retained a smaller gap across interventions. The late extension uses step 4 after 400000 units at step 1. The first 64000 extension units agreed with step 1 within 3e-11 on unchanged Gram entries. Control RMS differences at absolute time 800000 were below 4e-10. These checks do not establish long-time precision independence.

## Reproduction

Use the same environment as 4Y, in this folder with the sibling 4Y longA archives present. Run python -B release.py A 0 1024 4096 then python -B extend.py A 0 1024 4096 replacing A with each of 0 and 1. Run python -B inside.py A L for each arm and delay. Finally run python -B metrics.py and python -B plot.py. Raw arrays stay local. See release.csv, local.csv, extended.csv and sensitivity.csv. The keptLate column always ends at absolute 400000 and only supplies a paired post-switch comparison for the early branch.
