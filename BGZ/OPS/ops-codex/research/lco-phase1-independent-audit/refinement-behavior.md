# Matched refinement behavior

## Comparison design

The independent engines import no subject optimizer or policy code. Carrier topology stays fixed. The same snapshot, candidate opportunity list, threshold and memory initialization are used across six profiles:

| Profile | Acceptance scalar or gate |
|---|---|
| P1 | Initiating B1 mean plus population variance decreases. |
| P2 | Complete affected B1 score sum decreases. |
| P3 | Single-counted **relational** total mismatch decreases. |
| P4 | P1 and relational \(B>10^{-10}\). Experimental comparator only. |
| P5 | Initiating combined mean decreases, using the same memory slot/denominator as P1. |
| P6 | Initiating pure relational mean plus variance decreases; no dummy memory entry. Optional comparator. |

All strict score thresholds are \(10^{-10}\). Carbon’s original policies use \(10^{-9}\); its original fixture replay retains that threshold. P3 here deliberately excludes memory, as required for the relational-total comparator. This differs from Carbon’s default `include_memory=True`. P6 here is initiating, while Carbon’s section-15 pure comparator is complete affected; these results must not be conflated.

The finite-bank study has 540 runs: five fixtures × three initial patterns × no/fixed/sliding memory × forward/reverse opportunity order × six profiles. The mode bank is east, north, west, south. Each active vertex receives all four supplied mode opportunities, followed by eligible active-active transport flips. Frustrated-triangle initialization has one negative sign: its “coherent” label means equal modes, not zero possible mismatch. Two fixtures are isolated connected components; the clamped pair has two active vertices coupled to fixed endpoint modes. Regions and their neighboring vertices are simultaneously active in the other fixtures. Observation partitions never affect proposals or acceptance.

The additional 72 runs use continuously valued, frame-covariant local proposals: normalize a fixed mixture of a vertex mode and one transported neighbor mode, with fractions 1/2 and 1. The two fixtures, schedules, memory regimes and profiles are matched. These proposals read their scheduled relation, not global diagnostic measurements. Zero resultant candidates are explicitly rejected. Budgets are 1,024 opportunities; early stopping requires complete-state recurrence or a complete proposal period with no acceptance.

Fixed memory uses initial modes as anchors, gamma 1/2. Sliding memory uses the same initial anchors/gamma, then \(H\leftarrow\operatorname{normalize}(.75H+.25m_{new})\) after accepted mode writes only. Pre-acceptance scores use the old anchors. These are declared experimental realizations, not a derived history law.

## Published witnesses

Replayed and independently recomputed (`results/section14_phase_b1_comparisons.json`):

| Witness | B | R | ΔL | Initiating B1 ΔC | Complete B1 ΔC |
|---|---:|---:|---:|---:|---:|
| W1 | 6 | 0 | −6 | −0.961735 | −5.461735 |
| W2 | 5 | 7 | +2 | −0.721893 | −5.331268 |
| W3 | 0 | 0.2 | +0.2 | −0.00875740 | −0.00875740 |
| W4 | 6 | 4 | −2 | −0.198347 | +1.760331 |
| W5 | 0 | 1.5 | +1.5 | −0.459375 | +0.853125 |

W3 changes exactly one edge from mismatch .9 to 1.1; every other edge is unchanged. No affected relation improves. Both B1 scopes accept because dispersion decreases sufficiently. This is an actual policy outcome, not an implementation defect or a contradiction with an upstream monotonicity requirement. W4 shows that complete scoring can reject a net resolving move that initiating scoring accepts. W5 has memory delta −1.35, so its relational-plus-memory delta is +.15; the initiating score still falls.

An independently constructed smaller witness uses a four-vertex star with modes (east,east,east,west), positive transports and no memory. Moving only the hub north gives \(B=1,R=2,\Delta L=+1\); initiating B1 falls by .3125 and complete B1 falls by .0625. Total mismatch rises 2→3 while the maximum falls 2→1. Increasing mismatch can reduce concentration of incompatibility. It need not improve total mismatch.

## Matched W3 continuation and local opportunities

All profiles receive the same two opportunities on the same initial W3 snapshot:

1. Flip the central edge.
2. Let endpoint `u` copy one of its locally incident bad-neighbor modes.

| Profile | Flip accepted | Copy accepted | Endpoint relational total |
|---|---|---|---:|
| P1 | yes | yes | 21.265 |
| P2 | yes | yes | 21.265 |
| P3 | no | yes | 21.435 |
| P4 | no | yes | 21.435 |
| P5 | no | yes | 21.435 |
| P6 | yes | yes | 21.265 |

Initial total is 41.6. The flip alone increases it to 41.8; its maximum remains 1.85. Its generated .2 is not conserved. After copying the bad neighbor, the central flipped edge falls to .915, while the eleven `u`-tail edges drop to zero. On the unflipped branch the central edge instead rises from .9 to 1.085. These identified constraint changes explain the .17 endpoint difference. The copy move was already beneficial and accepted before the flip. P4 can reach the flipped branch’s same final state by a later beneficial flip; this is a two-opportunity advantage, not a proof that a unique endpoint requires \(B=0\).

Endpoint change and accumulated collateral are distinct. For P1 the two-step sequence has cumulative B=20.535 and R=.2, net −20.335. P4 has B=20.35 and R=.185, net −20.165. The P1 path initially rises .2 above its initial mismatch before ending lower; the lower endpoint does not imply a lower accumulated R.

A bounded local-bank scan offers 144 neighbor interpolation entries and 288 tangent entries; some neighbor entries are duplicates because tail modes coincide. The tangent basis is built from the endpoint and its incident neighbor modes. The flip makes two neighbor-bank entries and six tangent entries newly acceptable to P1. None of these newly acceptable entries is net resolving: they contain positive relational benefit but larger collateral increase. Thus the flip changes local opportunities and enables further score improvement, but this scan does **not** show a newly available net-resolving move. `results/W3_matched_continuation.json` preserves every tested entry and signed score difference. No local candidate-discovery rate or production search completeness is asserted.

## What a B-positive gate removes

A two-vertex identity edge starts perfectly aligned east, with both anchors north and gamma 1/2. Each vertex in turn receives a supplied local 30° turn toward its anchor. P1, P2 and P5 accept both. Relational mismatch makes a temporary excursion \(0\to1-\sqrt3/2\to0\); total memory mismatch falls 1→.5. P3, P4 and P6 reject both opportunities and remain at memory mismatch 1. The first turn has \(B=0,R>0\).

This is a useful fixed-memory pathway excluded by the B-positive gate: no relation can improve from the initially zero-mismatch state, so P4 cannot initiate a mode or transport change. It is not a proof that increasing relational mismatch improves every objective, or that the gate removes a unique pure-relational optimum. The same two opportunities also pass with EMA memory; all six profiles are compared under each memory rule separately in `results/memory_useful_path.json`.

## Scheduled runs, regions and memory dependence

All **540 finite-bank runs** and **72 continuous local-generator runs** reach proposal stationarity under their declared banks/schedules and tolerances. There are 11,969 and 3,890 recorded opportunities respectively, with maxima 40 and 285 before complete-state repeat/stationarity. No budget exhaustion is interpreted as sustained activity.

Finite-bank acceptance counts are tabulated separately. In the continuous runs:

| Profile | Accepted | Generation with benefit | Balanced redistribution |
|---|---:|---:|---:|
| P1 | 111 | 5 | 2 |
| P2 | 109 | 3 | 12 |
| P3 | 234 | 0 | 0 |
| P4 | 111 | 5 | 2 |
| P5 | 225 | 29 | 2 |
| P6 | 216 | 3 | 0 |

The P5 mismatch-generating events occur with memory compensation. For example, `clamped_pair/EMA025/forward/P5_initiating_mean`, opportunity 20, has \(B=.01439945,R=.02384494,\Delta L=.00944550\), while its initiating combined mean falls .00202247. Removing variance alone does not enforce relational descent when memory participates.

Every whole-graph and diagnostic-region history reports total, mean, coherence \(1-\bar\ell\), population variance, maximum, cumulative B/R, affected accepted count, internal mismatch and cut-edge mismatch. A region includes each incident relation once; its internal and boundary parts are disjoint. Regions overlap in their cut-edge observations, so their totals must not be summed as a partition of the graph.

There are 237 region/run pairs with both increases and decreases across the two studies. Example: `star4/fixed/forward/P2_complete_B1` in the continuous study, opportunity 15, increases the right region’s boundary mismatch 0→.20625452 and decreases its coherence 1→.89687274, while whole-graph mismatch falls .08185680. This is boundary-driven regional degradation during global improvement. On `chain4/alternating/none/forward/P1_initiating_B1`, opportunity 5, left internal mismatch rises 0→1 while its cut-edge mismatch falls 2→1: regional total remains 2 and variance falls 1→0. These are identifiable relation changes, not conservation or motion of a substance.

No final relational-total degradation occurs in the default finite-bank runs; this does not make each accepted event resolving. Scheduler reversal changes final mode configurations in 171 of 270 matched finite-bank order pairs. Those modes need not represent distinct gauge-invariant outcomes; orientation differences alone are not physical differences. Clamp, memory, generator and schedule choices all remain part of the experimental conditions.

## Categories permitted versus observed

The categories use the stated tolerance. Pure resolution has B>0,R=0; net resolution B>R>0; balanced redistribution B=R>0; generation with benefit R>B>0; generation without benefit R>0,B=0; neutral B=R=0.

| Profile | Permitted categories, supported by witnesses or algebra |
|---|---|
| P1, P2 | All six when explicit memory participates; no neutral strict-score event if every relation and memory mismatch is unchanged. W2 and W3 establish both generation categories. |
| P3 | Pure and net resolution only. |
| P4 | Pure resolution, net resolution, balanced redistribution, generation with benefit. Its B gate excludes both benefit-free categories. |
| P5 | All six with memory compensation. Without memory, the tested one-mode/one-flip grammar permits only pure/net resolution. Coordinated unequal-degree edits need a separate analysis. |
| P6 | Pure, net, balanced and both generation categories. Neutral relational edits cannot change its pure scores, so strict acceptance excludes neutral events. |

The observed counts in the tables are samples of those permitted categories. W3 and the two-vertex memory construction are outside the default-run count table. No category is declared impossible merely because a particular generator did not encounter it.

## Recurrence and stationarity certificates

Exhaustive no-memory enumeration includes every four-direction mode and every central-sign assignment: 2,048 star states and 512 triangle states, with every offered one-mode edit and edge flip. It finds no nontrivial accepted-transition SCC for P1–P5 on these spaces. P6 has 16 nontrivial star SCCs. See `finite_transition_summary.json` and the complete accepted-transition ledger. The depth-three trees retain rejected/no-op opportunities and prefix multiplicities; all \(19^3\) opportunity sequences per profile are represented by merged same-depth states.

A four-event P6 certificate keeps signs (0,1,1), absent memory, and alternates updates of hub 0 and leaf 1. The mode-code sequence is

```
(2,3,3,2) → (2,2,3,2) → (3,2,3,2) → (3,3,3,2) → (2,3,3,2)
```

Total mismatch is 4→3→4→3→4, but the complete state period is four, not the scalar period two. All four initiating pure scores strictly fall at their respective events. Per period, B=R=4. We replayed three complete periods with unchanged transports, absent memory and exactly recurring scheduler phase. This is unproductive exact recurrence under that fixed, restricted scheduler. The SCC has exits; the schedule suppresses opportunities that would escape. The default complete schedules resolve instead. It supports **scheduler-dependent recurrent activity**, not robust persistence under fair scheduling, nor recurrent P1 behavior.

The opportunity counter and cumulative diagnostic B/R do not recur: each period advances four opportunities and adds four to each cumulative total. They are not inputs to this declared refinement rule. No retained elimination-history state is modeled, so this is not recurrence of a complete history-enriched RCD state. Approximate vector proximity or a repeated scalar is never used as a recurrence certificate. The other runs are classified as finite transient relaxation followed by proposal stationarity; no damping rate or externally driven steady regime is inferred.

With fixed memory, P2 strictly decreases \(\Phi=\sum_v C_v\), since all unaffected scores cancel. P3 strictly decreases relational total by definition. On a finite state space these policies cannot have a nontrivial accepted cycle. These are analytical diagnostics, not globally informed runtime decisions. The P2 argument cannot be copied unchanged to post-acceptance sliding anchors, because the scored proposal and fully updated anchor state differ. Continuous state spaces and other grammars require separate proofs.

All reported steady endpoints are relative to the tested candidate banks and acceptance tolerance. No claim of universal convergence, absence of every useful continuation, or autonomous sustained dynamics follows.
