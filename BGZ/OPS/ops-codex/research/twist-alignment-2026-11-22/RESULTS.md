# Results and explicit A–G criteria

2026-11-22; all conclusions conditional on the adapter in `ARCHITECTURE.md`.

Scientific hypothesis failure is distinct from a software test failure. The 12 verification tests pass; several research hypotheses fail. The full matrix contains 167 runs: 108 primary, nine connection adversaries, 18 continuation segments, 18 schedule controls, five pruning segments, three dispersion-off controls and six mode-resolution controls. Three primary seeds (11,23,47), γ∈{0,0.5}, and six external port counts are recorded in `protocol.json`. No parameters were tuned to obtain a positive joint result.

## Decision ledger

| Test | Explicit criterion | Observed result and verdict |
|---|---|---|
| A: trivial baseline | Internal raw mismatch and internal-only LCO both decrease from initialization, without adjacency/norm violations | **PASS in 36/36**. Stronger external influence does not monotonically improve the endpoint. This is local refinement, not a global convergence theorem. |
| B: nontrivial closure | Same internal improvement, actual W≠1 survives, active labels can change | **PASS in 36/36, conditional on fixed U**. At least 102 vertices change active indices. All triangle products remain fixed by the allowed moves. Emergent protection claim: **FAIL to establish**. |
| C: competing requirements | Both internal measures decrease, W≠1, independently measured interface mismatch increases by >1e−9 | **FAIL for all 30 active-port C runs**. Two of six zero-port C controls satisfy the numerical criterion, but no external interaction acts there. Across A/B/C: 0/90 active-port successes, 2/108 overall. |
| D: closure adversary | Permit a local unit-norm connection move; test whether W can change and flatten | **PASS as a falsification control: 9/9 flatten** to W=1. Persistence under the primary restriction is not resistance to these allowed connection moves. |
| E: survival versus closure | Demonstrate independently declining candidate counts with W fixed; fixed counts with W broken; high centroid after failure; changed centroid with W fixed | **All four counterexample checks PASS**. Final all-singleton pruning violates the residual-alternative profile and is flagged, not counted as normative survival. |
| F: labels, symmetries, schedules | Transport all state and scheduling data under relabeling/frame changes and preserve observables; reverse commuting events; separately compare valid causal orders | **PASS** for vertex/mode relabeling, antipodal adjacency symmetry, local frame covariance and within-color commuting order. **Schedule-independent endpoint claim FAILS:** all 18 alternative-schedule endpoints differ from colored by 1–67 active indices. |
| G: broad influence sweep | Record stable plateaus, residuals, closure transitions, inadmissibility and capped runs without assuming monotonicity | **Sweep completed**, including 18 history-preserving continuation segments. Primary: 97/108 stable under policy; 11/108 capped at 60 sweeps. Primary closure changes: zero, necessarily. D supplies flattening; E supplies the deliberate residual-alternative failure. No universal constraint-dominated phase established. |

“PASS” for B means the stated conditional numerical test, not proof of RCMT twist. A scientifically discriminating test is D, which relaxes exactly the missing transformation freedom.

## Primary endpoint summary

Each row averages six runs (three seeds × two γ values). These are descriptive means, not inferential estimates. The complete six-count table and ranges are in `analysis.json`; selected endpoints are shown here.

| Case | Active ports per interface vertex | Internal raw mismatch | Internal-only LCO | Interface mismatch |
|---|---:|---:|---:|---:|
| A: trivial / uniform | 0 | 0.005190 | 0.008553 | 0.412267 |
| A | 192 | 0.013630 | 0.016491 | 0.000000 |
| B: holonomy / uniform | 0 | 0.008474 | 0.015081 | 0.416482 |
| B | 192 | 0.016877 | 0.023431 | 0.000000 |
| C: holonomy / competing | 0 | 0.008474 | 0.015081 | 1.014482 |
| C | 1 | 0.016672 | 0.020864 | 0.797083 |
| C | 4 | 0.065924 | 0.069051 | 0.440522 |
| C | 12 | 0.119162 | 0.125868 | 0.259016 |
| C | 48 | 0.212568 | 0.244283 | 0.085412 |
| C | 192 | 0.299486 | 0.366584 | 0.017747 |

All 108 primary runs reduce both internal measures relative to their noisy initialization. That is different from improving them by increasing external strength: matched-seed controls and continuation show the competing interface trade-off in the opposite direction. Uniform interface mismatch can vanish despite nontrivial internal holonomy; these observables are not complementary definitions.

![Recorded influence sweep](constraint-sweep.png)

The shaded envelope is the observed seed/γ range. It is not a confidence interval. At zero active ports the interface value is a reference measurement only.

## Adversarial details

**D:** the five two-edge transport paths through common neighbors of the seam, plus its endpoint mode relation and previous edge anchor, are local inputs to the same documented mean-plus-variance score. A unique strict-improvement policy updates the seam phase and its reciprocal conjugate. No loop observable enters the scorer. All nine tested runs (three seeds × ports0,12,192, γ=0.5) end with trivial triangle products. The 13-sample continuous unit-edge path in `continuous-unwinding.json` independently demonstrates absence of a topological barrier, without changing native adjacency or requiring zero norm. This adversary is one specified edge dynamics, not every conceivable dynamics.

**E:** monotone mismatch cutoffs 2,1,0.3,0.05,0 leave total candidate counts 2880,1560,840,360,120. Closure stays nontrivial because U remains fixed. A separate state with all active modes and anchors equal to1 has centroid magnitude1 before and after changing the seam from−1 to+1: W changes from−1 to1, candidate count stays2880, and internal raw mismatch changes from1/360 to0. Mode survival and centroid fidelity therefore do not establish closure.

A consistent vertex-frame transformation changes the centroid from1 to approximately9.19×10⁻17 while preserving transported mismatch and W=−1. This is a representation change, not evidence of physical dynamical centroid decay; it establishes that the unqualified centroid is not frame-invariant. In the dynamical sweeps the centroid also changes while closure remains fixed. Pruning reselection of a newly inadmissible active mode is an explicit constraint-resolution action; `updates` counts strict-descent refinement events, not those forced reselections. Threshold/count history and endpoint anchors are retained.

**F:** vertex relabeling transports adjacency, connection, mode data, ports and scheduler together. Candidate-column permutation preserves physical candidate values. Antipodal H4 geometry is checked as an actual graph automorphism. Local U(1) frame changes transform banks, anchors, external frames and connections, including the edge-adversary inputs. Reversing events inside a nonadjacent color class leaves the physical result unchanged. Sequential, random and synchronous schedules can differ because they see different causal local neighborhoods; relabeling a fixed causal protocol is a separate test. The explored schedule dependence limits robustness claims even though implementation-order checks pass.

**G and resolution:** a continuation series retains previous active modes, anchors and cumulative events while activating more ports. It reproduces the competing-interface trade-off rather than removing it through resets. Stability can arise even in trivial-U controls. M=12,48,96 tests at seed11, γ=0.5, ports192 all stop under the policy, but uniform-boundary raw residual changes from0.058179 to0.016877 to0.006318. Competing-boundary residuals are0.362355,0.297567,0.298014. These are finite-bank results, not a refinement-limit theorem. The three dispersion-off runs are explicitly noncanonical controls, never substituted for the requested LCO result.

## Verification status and uncertainty

`test_experiment.py`: **12 tests, all pass**, about3.3 seconds. Tests cover actual geometry, explicit-versus-batched scoring (γ0,0.5,1), holonomy cancellation, continuous unwinding, local edge flattening, relabeling, symmetry/frame covariance, commuting schedules, norm/source-adjacency preservation, accepted-event strict descent, and monotone pruning. Scoring equivalence tests use0,3,192 external observations.

Only a local proposed move is required to lower its current score. A global aggregate can increase after neighboring moves, memory changes or synchronous updates. Stability under the unique-minimum policy can include tied lower-score candidates; `vertices_with_lower_scored_candidate` and `largest_available_local_score_gain` expose this. A capped run is not stable. No inference about infinite-time behavior is made from the60-sweep cap. The three seeds and small resolution/schedule controls bound this exploration; they do not establish statistical universality or prove absence of positive results elsewhere.
