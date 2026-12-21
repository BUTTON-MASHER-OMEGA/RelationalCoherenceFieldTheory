# Phase 4G | Boundary mismatch and adjustment

**Starting from 3+2 led to more motion and more local mismatch increases. Both cores reduced net boundary mismatch.** The fixed-shape experiment did not establish which geometry is harder to hold. All free cores deformed beyond their strict classifiers by sweep 32. These comparisons describe responses to contact from different starting geometries.

## Matched results

Sixteen paired environments at each density. Values are means. The last column gives paired differences (3+2 minus regular) with descriptive 95% bootstrap intervals. Gross changes accumulate over 32 sweeps per vertex-pair slot. Late load averages the last eight sweeps.

| Links per module | Measure | Regular 600 | 3+2 | Difference [interval] |
|---|---|---:|---:|---:|
| 1 | Fixed core, late load | .027984 | .028375 | .000391 [−.000189, .000986] |
| 1 | Fixed core, holding demand | .007232 | .007490 | .000258 [−.000388, .000961] |
| 1 | Free, excess motion per module | .5003 | .7751 | .2748 [.1967, .3586] |
| 1 | Free, gross increases from core | .015687 | .024495 | .008807 [.006293, .011497] |
| 1 | Free, signed change from core | −.002919 | −.003639 | −.000720 [−.001088, −.000338] |
| 1 | Free, late load | .026612 | .026021 | −.000590 [−.000964, −.000241] |
| 4 | Fixed core, late load | .030399 | .030630 | .000232 [−.000126, .000605] |
| 4 | Fixed core, holding demand | .004508 | .005346 | .000838 [−.000063, .001752] |
| 4 | Free, excess motion per module | .5268 | .6831 | .1563 [.0738, .2414] |
| 4 | Free, gross increases from core | .017921 | .023152 | .005230 [.002471, .008071] |
| 4 | Free, signed change from core | −.000750 | −.000951 | −.000202 [−.000409, .000003] |
| 4 | Free, late load | .030245 | .030194 | −.000051 [−.000286, .000171] |

The 3+2 starts moved more and had more gross increases in 16/16 sparse and 11/16 denser pairs. Even taking positive parts only after averaging each whole link, 3+2 had greater increases in 13/16 pairs at each density. Exterior moves also reduced mean load on balance. Signed changes reconciled to endpoint loads in every run. The gradient check had maximum absolute error below 5e−12.

**Post hoc motion check.** Mean gross increase per unit of accepted core path (before isolation subtraction) was .03141 versus .03161 at one link and .03402 versus .03393 at four, regular first. Both paired intervals for the difference span zero. The gross signal closely tracks how far the optimizer moves. We have no evidence here for a stronger source per unit motion, sustained outward propagation or a physical energy cost.

## Recovery after 80 isolated sweeps

| Links | Start | Regular | 3+2 | Neither |
|---|---|---:|---:|---:|
| 1 | Regular | 16 | 0 | 0 |
| 1 | 3+2 | 2 | 14 | 0 |
| 4 | Regular | 16 | 0 | 0 |
| 4 | 3+2 | 2 | 13 | 1 |

Every isolated control retained its class at both checkpoints. Under load the mean angular drift was 4.36° versus 3.98° at one link and 4.24° versus 3.95° at four. More accumulated motion need not mean greater final distortion. The recovery counts suggest testing basin asymmetry on fresh environments.

**Post hoc exception.** Seed 909 at four links still matched neither class after another 80 isolated sweeps. Its ten minimum angles grouped as four near 23.835°, two near 30.255° and four near 30.542°. The aggregate gradient norm was 3.12e−8. This is a candidate for perturbation and recurrence checks. One stationary example cannot establish a new stable class. Run python -B followup.py to repeat both post hoc checks.

[Methods and reproduction](METHODS.md) · [Pilot plan](PLAN.md) · [Summary](summary.csv) · [Paired data](pairs.csv)
