# Phase 4J | Which neighborhood sets the orientation?

A fixed directional memory on the smaller side reversed the size tendency. Swapping the anchor switched the closer reference in all eight paired environments. With equal anchors each side stayed closer to its own reference. Removing those anchors while leaving all links intact led to full common alignment in seven of eight cases.

![Paired orientation preferences](anchors.png)

## Contract and scope

RCF core v1.1 I4 concerns spectral persistence. The relevant structural invariant here is RCD dominance and alignment, sections 1–4 and 7 of rcf/core/rcd/constraints/dominance-and-alignment.md. A dominant configuration should resist perturbation and constrain alternatives available to the other side. This experiment tests a directional consequence in the RCMT toy. It does not enumerate admissible modes, show their elimination, test spectral persistence, or derive memory mass. Reorientation and loss of exact symmetry can occur without elimination. No projection is used.

## Results

Eight paired seeds per row. A is six modules. B is twelve except for the balanced case. Each side has four internal neighbors per module except when B is thinned to two. Columns A and B count trials where both sides were closer on average to that starting reference. Close requires both sides within 20% of the initial separation from the same reference. Full counts all 24 shared right multipliers across the entire neighborhood at sweep 96. These are different tests. Load is the mean late cross-contact overlap.

| Condition | Bridges | A | B | Close A | Close B | Full | Load |
|---|---:|---:|---:|---:|---:|---:|---:|
| Balanced | 3 | 2 | 2 | 0 | 1 | 4 | .0262 |
| Larger B | 3 | 1 | 5 | 0 | 1 | 6 | .0253 |
| Thin B | 3 | 1 | 4 | 0 | 1 | 5 | .0253 |
| Disordered B | 3 | 0 | 5 | 0 | 0 | 6 | .0253 |
| Thin and disordered B | 3 | 0 | 4 | 0 | 0 | 3 | .0254 |
| Balanced | 12 | 4 | 4 | 0 | 0 | 7 | .0279 |
| Larger B | 12 | 0 | 7 | 0 | 0 | 7 | .0270 |
| Thin B | 12 | 3 | 3 | 0 | 0 | 4 | .0261 |
| Disordered B | 12 | 0 | 7 | 0 | 0 | 7 | .0269 |
| Thin and disordered B | 12 | 2 | 4 | 0 | 0 | 3 | .0262 |
| A memory .05 | 12 | 8 | 0 | 8 | 0 | 7 | .0272 |
| B memory .05 | 12 | 0 | 8 | 0 | 7 | 7 | .0280 |
| Both .05 | 12 | 0 | 0 | 0 | 0 | 0 | .0303 |
| A memory .01 | 12 | 8 | 0 | 7 | 0 | 0 | .0271 |
| B memory .01 | 12 | 0 | 8 | 0 | 7 | 6 | .0273 |

Across 80 coupled memory-free runs, 52 achieved full common alignment. Only three also closely adopted an original orientation. Under weak A memory seven cases were close but none had full agreement by the strict cutoff. A near match may still be converging. Thresholded multiplier counts are numerical diagnostics and need not form exact groups.

An independent disturbance probe compared each side with its own isolated twin after 16 sweeps against the same 12 fixed random outsiders. In all 16 single-anchor .05 cases the side with less displacement correctly predicted the nearer reference. Without memory, it predicted 22 of 34 directional outcomes across the five 12-bridge conditions. The other six had no common preference. This exploratory probe reused seeds, with no fitting. Equal total pressure implies different exposure per module.

After 64 additional sweeps without memory and with unchanged contacts, all eight A-anchored runs and seven B-anchored runs retained close adoption and full agreement at the endpoint. The other B case, seed 1403, had remained split by the strict test. Equal-anchor neighborhoods went from zero to seven fully aligned, with zero close adoptions. Unanchored larger-B controls remained at seven full and zero close. These are finite observations.

## Implementation and limitations

See PLAN.md for initial choices. In each side modules are q_i H r_side with H the binary tetrahedral group, independent random unit quaternions q_i and a common right factor. Both sides start with the same handedness and differing right symmetry sets. We impose that initial within-side agreement and pre-relax for 32 isolated sweeps. We disturb B after preparation in disorder arms by independent 0.18 tangent steps. The references precede disorder. Disconnected clean controls drifted less than 0.000001 of initial separation. Disordered B showed median independent drift about 0.14–0.15. Coordination changes also affect preparation. Population changes affect pressure per module and ring geometry.

The Phase 4E local greedy SO(4) step uses the exclusion kernel exp(8(dot − 1)), mean plus variance and a padding slot per vertex. In memory arms the score adds gamma times the mean of 1 minus the dot product with the same vertex at contact onset. This uses fixed vertex correspondences, independent of other modules. The extension adapts rcf/modules/lco/lco-memory.md. It supplies directional inertia externally. The gradient check against finite differences gave maximum error below 2e−11. No observation of the other side's reference enters the updates.

Measure right stabilizers by optimal one-to-one assignment of their 24 quaternions and RMS chord distance, divided by the two reference sets' initial distance. AA and AB are A's average distances to the A and B references. BA and BB are B's. Use sweeps 81–96 for late means. Full uses Phase 4E's strict all-anchor intersection at chord tolerance 0.0001. No run acquired extra common left multipliers. Release metrics are endpoint only. Secondary arms include equal and weaker anchors, the independent pulse and release. The table pools no independent replications beyond eight seeds.

Run python -B on experiment.py, sensitivity.py, pulse.py, analyze.py, verify.py, release.py and chart.py in that order, from this directory. Uses the existing 4E model, NumPy, SciPy, pandas and Matplotlib. Files include outcomes.csv, series.csv, comparison.csv, release.csv and 160 raw trajectories. Keep the reference identity and perturbation tests separate from any claims about naturally arising inertia.
