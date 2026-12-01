# Phase B1 audit: residual curvature and atomic event sensitivity

2026-11-29. Original Phase B1 artifacts, indexing and upstream contracts preserved. Independent operational implementation and read-only diagnostics; no curvature objective, flatness gate, edge memory, loop protection, carrier alteration or physical interpretation.

**The original endpoints do not establish elementary-event stationarity.** Mode refinements remain in all four; the fixed-control endpoint also admits transport changes. Three endpoints are frozen-mode single-transport stationary, but admit coordinated joint pairs. Under the declared expanded continuation, the fixed witness contracts40→10 and the adaptive witness reaches zero curvature. The matched native controls retain their witness curvature supports over the eight-sweep budget. This establishes operational sensitivity and one annihilation trajectory, not universal persistence or universal annihilation.

## A. Endpoint and historical verification

An independent replay applied the recorded previous/next deltas to the four saved initial arrays, checked every checkpoint and authoritative SHA-256, and matched all720 transport bits,120 modes and120 anchors bit-for-bit. Hashing follows the original representation: little-endian float64 modes, float64 anchors and uint8 bits. Policy parameters are recorded separately; they are not encoded in this array hash.

Independent Phase A incidence recomputes all final curvature supports, connected components, degrees, belts and the supplied529/585/601 diagnostic-basis responses. All reported endpoints are genuinely single simple cycles, not merely closed walks:

| Original endpoint | Curvature | Components | Degree-two vertices | Degree-four vertices |
|---|---:|---:|---:|---:|
| C fixed |33 |1 |33 |0 |
| W fixed |40 |1 |40 |0 |
| C adaptive |37 |1 |37 |0 |
| W adaptive |16 |1 |16 |0 |

`endpoints.json` and the four endpoint-verification records retain hashes, all local scores, diagnostic supports and comparisons with the saved final records. Aggregate scores also match. No state discrepancy was found before continuation.

Separately from replay, **all74,880 historical proposal decisions** were independently regenerated and rescored on their actual ledger snapshots. Scheduler order matches the declared seed; all accept/reject decisions agree and the maximum local-score discrepancy is8.89×10⁻16. This is stronger than simply checking that the stored deltas reconstruct the endpoint. `historical-scoring.json` records the results. Independent frozen evaluation also agrees with the native engine on all6,240 original endpoint opportunities, including accepted mode and anchor vectors.

## B. Executable scoring, locality and memory

The report's displayed weighted-mean equation is a **documentary discrepancy**. The contract and executable use13 uniformly aggregated mismatch entries:

```text
ell_rel(u) = 1 − (−1)^a(v,u) dot(m_v,m_u)    [12 entries]
ell_mem    = gamma * (1 − dot(H_v,m_v))      [one entry]
C_v        = arithmetic_mean(ell) + population_variance(ell)
```

Thus the mean denominator is13, not1+gamma applied to a degree-normalized neighbor mean. At vertex0 of C_fixed's endpoint, the executable mean is0.0376309152; the report formula gives0.0818848744. The audit does not substitute that different formula. `controls.json` saves this numerical witness.

The adopted mean-plus-variance score is a documented admissible example, not the unique upstream law (`rcf/modules/lco/lco-operator.md:127–138`). The memory primitive and population variance follow `lco-memory.md` and `lco-dispersion.md`. `lco-update-policy.md:78` leaves acceptance profiles separate and promises no universal convergence. The event axiom declares atomicity at an active resolution; it does not force either single-edge or paired-edge atomicity. RCD retained admissibility history is not exhausted by this directional-anchor realization. The optional Lyapunov profile does not make a parent aggregate a universal descent objective.

| Family | Operational reads | Writes on accept | Initiating score region | All scores potentially affected |
|---|---|---|---|---|
| MODE_VERTEX(v) |m,H at v; neighbor modes and incident bits |m_v; adaptive H_v |{v} |{v}∪N(v) |
| TRANSPORT_EDGE(uv) |endpoint stars and endpoint anchors |bit uv |{u,v} |{u,v} |
| JOINT_EDGE(uv) |same endpoint-star inputs |bit uv, both modes; native adaptive anchors |{u,v} |closed neighborhood union of u,v |
| E1 incident pair |three endpoint stars and anchors |two bits |three endpoints |three endpoints |
| E2/E3 joint pair |same local inputs |two bits, three modes; anchors by commit policy |three endpoints |closed neighborhood union of the three |

Complete affected-score diagnostics may require reading one more neighborhood layer. Those reads never enter operational acceptance. Numeric read/write domains and selected candidate changes are retained per frozen record.

Original mode proposals use the signed neighbor resultant plusγH, norm threshold10⁻12, steps1 then0.5, and exact-score ties favor1. Joint proposals update both endpoints synchronously using preproposal neighbors. Their selected flipped branch must improve both current score and the best matched keep branch by more than10⁻9. Adaptive anchors update only **after** that gate, using normalize(0.75H+0.25m_new). Rejections write nothing. No adaptive post-commit benefit rescues a rejected proposal.

Initiating-region descent is not aggregate descent. In the historical runs, accepted events failing complete affected-region strict descent number74,79,9,7 in C_fixed,W_fixed,C_adaptive,W_adaptive respectively. Adaptive anchor commits separately raise the affected score in44 and38 historical events. Because dispersion depends on the full mismatch distribution, moving an anchor toward a mode does not imply monotone reduction of this combined score. Frozen records retain pre-mode, pre-anchor and post-anchor scores separately.

## C–F. Frozen elementary and paired opportunities

Every opportunity is evaluated from the identical frozen endpoint, without sequential commits. Native families cover120+720+720 sites. Native adjacency independently gives120×C(12,2)=**7,920 distinct unordered incident-edge pairs**.

For E2/E3 the conservative extension is one synchronous proposal over all three participating vertices, using a common alpha in{1,0.5}, preproposal neighbors, and the original resultant. The unchanged-transport alternative gets exactly the same writable modes, anchors, candidate steps and budget. Gate against min(current,best keep), using the same10⁻9 tolerance. There are no extra relaxation sweeps. This is an experimental three-vertex extension, not an upstream requirement.

E2 holds anchors fixed at commit. E3 uses the endpoint's native commit policy. **Acceptance and selected modes are identical by construction**; adaptive E3's subsequent scores/anchors differ. They are not counted as two independent acceptance mechanisms.

### Original endpoint comparison

M,T,J are accepted opportunities under the original families. PJ is accepted joint pairs; E1 transport-only pairs are zero at all original and derived audited endpoints. R/I/S classify accepted PJ by curvature weight; same weight does not mean same support. “Neither” compares against both constituent original single-edge **joint** opportunities on the same snapshot.

| Endpoint | F | M | T | J | PJ | Neither | R/I/S | Direct zero | Affected-region disagreements |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| C fixed |33 |73 |1 |2 |3 |1 |1/0/2 |0 |0 |
| W fixed |40 |67 |0 |0 |10 |10 |0/0/10 |0 |0 |
| C adaptive |37 |101 |0 |0 |4 |4 |0/0/4 |0 |0 |
| W adaptive |16 |95 |0 |0 |8 |8 |0/3/5 |0 |2 |

At C_fixed two accepted pairs have exactly one admissible constituent; its third has neither. At the other three endpoints every accepted pair has neither constituent admissible under the corresponding joint grammar. None has both. All accepted pairs change exact curvature support. No accepted original pair directly removes all curvature.

Each frozen record includes both alpha scores and mode vectors on flipped/keep branches, selected alpha, rejection reason, local and complete affected scores, memory effects and curvature delta. The summaries count **opportunity sites separately from distinct numeric trial candidates within each site**. For example C_fixed has120 mode sites but236 bitwise-distinct alpha trials;720 joint sites have1,440 flipped and1,440 keep trials. Pair-joint sites have15,840 flipped and15,840 keep trials. These counts exclude the unchanged baseline score and do not quotient candidates by symmetry or across unrelated sites. E2/E3 share the same candidate bank.

### Minimal operational witnesses

- **Coordinated reorganization:** at original W_fixed, flip edges(0,1) and(0,4) with the three participating modes refined atalpha1. Local delta=−0.0475335222; complete affected delta=−0.0606026117. Neither constituent joint edit is accepted. Curvature remains weight40 but changes support. This is a two-edge enabled transition at frozen modes, not a proof that all mode-assisted single-edge trajectories are blocked.
- **Score-region sensitivity:** at W_adaptive, pair edge IDs211,233, with vertices25,28,43, gives local delta−0.0380168093 but complete affected delta+0.0415481125. This is a concrete candidate that the original local objective accepts and a complete-affected descent policy rejects. We do not silently change the trajectory gate.
- **Growth is permitted:** W_adaptive also has three accepted pair candidates increasing curvature16→18. Thus the proposal/acceptance mechanism does not minimize curvature.

`minimal-transition-witnesses.json` selects lexicographically first accepted examples in each important response/constituent class, with full state changes and diagnostics. All accepted pairs also have both sequential orders evaluated: transport-only intermediates, and separately original single-edge joint intermediates. The records preserve each intermediate's acceptance, scores and curvature. An inadmissible first step is not a general continuous-path barrier.

## G. Curvature diagnostics and pair geometry

Scoring/acceptance is completed before diagnostic evaluation. Every tested edit verifies, in exact F₂ arithmetic,

`F′ = D1*a XOR D1*delta_a`, and `D2*F′=0`.

Retrospective pair classes are:

| Pair geometry | Count | Curvature-delta weight | Delta dual organization |
|---|---:|---:|---|
| Edges share a filled triangle |3,600 |8 |one simple8-cycle |
| No shared triangle |4,320 |10 |two disjoint pentagons |

XOR with existing curvature may remove, relocate, split, merge or create marked edges. Accepted-candidate records save removed/retained/new support, components, degree-four counts, native-belt changes and529/585/601 fivefold changes. Shared-support component continuation is treated as ambiguous where appropriate; no artificial loop identity is assigned. Closure is an algebraic consequence, not evidence of emergent persistence. Candidate curvature weight and support are distinct diagnostics.

`component-overlaps.json` explicitly records old/new component supports, retained-edge overlap incidences, overlap-based merges/splits and unmatched components for every accepted frozen and trajectory transport change. These are declared retrospective conventions, not assigned persistent loop identities.

## D/H. Controlled continuation results

Protocol was declared before viewing continuation outcomes (`protocol.json`). Both arms use eight sweeps, native permutation seed2026112904. Expanded scheduling inserts independently shuffled incident pairs (seed2026112905; merge seed2026112906) while preserving native relative order. Each expanded sweep contains120 modes,720 transport edges,720 joint edges,3,960 pair-transport and3,960 pair-joint sites. Pair family alternates by site-plus-sweep parity: four opportunities of each kind per pair across eight sweeps. The original memory policy and initiating-region gate are retained. No opportunity is scheduled by curvature response.

Original-grammar audits recur at sweeps0,4,8; final complete native and pair audits cover all eight derived states. No budget was increased to reach a preferred result. Each native arm has12,480 opportunities; each expanded arm75,840. Complete ledgers record every attempted site and accepted lossless delta, including anchor commits. Independent replay matches all resulting arrays exactly.

| Run | Original F | Native F after8 | Expanded F after8 | Expanded accepted pair-joint / pair-transport |
|---|---:|---:|---:|---:|
| C fixed |33 |30 |30 |2 /0 |
| W fixed |40 |40 |10 |18 /0 |
| C adaptive |37 |37 |30 |7 /0 |
| W adaptive |16 |16 |0 |2 /1 |

The W_fixed,C_adaptive,W_adaptive native arms retain the **exact original curvature support** while modes refine. C_fixed does not. Expanded nonzero final supports are single simple cycles with no degree-four junctions. Expanded W_adaptive has no components. The presence of one component in other cases is not exact-support preservation.

![Recorded native and expanded continuations](continuation.png)

**First annihilation:** W_adaptive expanded reaches zero at proposal7,843, sweep1, accepted event103. The final step is native JOINT_EDGE on(67,85), bit476: five curved triangles604,839,848,852,853 are removed. Local precommit delta=−0.7712744795 and subsequent anchor delta=−0.0046724913. Earlier pair events enabled reorganization; the final step is not itself a pair. Its two native single-edge proposals are admissible at that newly reached snapshot. Zero curvature remains through the declared remaining budget. This is a specific expanded-grammar trajectory, not proof that the native grammar can never reach zero under another budget or schedule.

All30 accepted continuation pair events were separately replayed and audited for both constituent orders and complete affected scores. Four pass the local gate but fail full affected-region descent. The sole accepted pair-transport event occurs transiently in W_adaptive even though none is admissible at the audited initial/final endpoints; both constituent transport edits are then independently admissible. Frozen endpoint results do not describe every intermediate state.

### Derived endpoint exhaustions

All derived endpoints have T=J=E1=0; all still have M>0. Remaining PJ, where present, change support without changing curvature weight, do not directly annihilate curvature, and have neither constituent joint edit admissible. Full table fields are in `comparative-table.json`.

| Derived endpoint | F | M | PJ | Components / junctions | Full-state stationarity |
|---|---:|---:|---:|---|---|
| C fixed native |30 |36 |2 |1/0 |No |
| C fixed expanded |30 |32 |0 |1/0 |No |
| W fixed native |40 |60 |10 |1/0 |No |
| W fixed expanded |10 |89 |0 |1/0 |No |
| C adaptive native |37 |87 |4 |1/0 |No |
| C adaptive expanded |30 |86 |1 |1/0 |No |
| W adaptive native |16 |94 |8 |1/0 |No |
| W adaptive expanded |0 |120 |0 |0/0 |No |

Every arm stopped at its declared budget, not a full stationarity certificate. The zero-curvature state is also mode-nonstationary. We make no claim about arbitrary continuous refinements or future curvature generation.

## I. Covariance, consistency and provenance

All elementary/pair opportunity banks were tested on each original endpoint under seeded local frame-sign changes and globalO(4) rotations. Candidate modes, score gates, decisions and commit anchors commute with the transformations; decision disagreements are zero and maximum score error is2.86×10⁻15. Edge/site write sets are unchanged. The scheduler uses field-independent indices, so these frame changes leave its schedule unchanged; arbitrary vertex-label scheduler equivariance was not claimed. Rejected proposals do not alter authoritative arrays, both in the pure audit operator and native-engine oracle checks.

`operations.py` receives only adjacency, neighbor-edge IDs, modes, anchors, bits and declared policy parameters. It imports no diagnostic matrix or witness data. Diagnostics live outside the scorer and run after the gate; neither curvature nor diagnostic class selects events. The optional stop gate tests exhaustive numerical acceptance counts, never curvature. Complete affected-region scores are sensitivity diagnostics only; no trajectory mixes initiating-region and affected-region acceptance.

Original-package checksums, actual local RCF/RCMT revisions, dependencies, commands and measured runtimes accompany `manifest.json`. Different checkouts' HEADs are not assumed interchangeable; the checked Phase A indexing and matrices agree. The four originals share initialization and scheduling seeds and are matched comparisons, not independent statistical trials. The pair proposer, schedule frequencies, eight-sweep budget and finite-alpha grammar are experimental choices. No larger patch or noncentral event is tested.

## Interpretation and strongest supported conclusion

| Requested category | Assessment |
|---|---|
| A: incomplete baseline refinement |Established for all four originals: mode candidates remain; C_fixed also has transport candidates. |
| B: elementary operational stationarity |Not established at any original or derived endpoint. Frozen transport stationarity alone is narrower. |
| C: atomicity-dependent persistence |Coordinated frozen-state transitions are demonstrated, but the strict full-state-stationarity prerequisite is absent; do not promote this to categoryC without that qualification. |
| D: coordinated-event annihilation |Observed in one expanded adaptive-witness trajectory, with a native joint final step. |
| E: coordinated-event reorganization |Observed, including fixed-witness40→10 and adaptive-control37→30. |
| F: nonzero full stationarity across both grammars |Not established; mode opportunities remain everywhere. |
| G: score-region sensitivity |Demonstrated for candidate decisions (two original frozen pairs and four committed continuation pairs). A separate full-affected-gate trajectory was not run. |
| H: memory dependence |Observed in these matched fixed/adaptive comparisons; no universal memory theorem or statistical population claim. |

Residual loops survived a finite, restricted run—not a demonstrated local minimum of the full implemented grammar. Incident-edge coordination opens admissible reorganization and, in one matched arm, a trajectory to zero curvature. Remaining nonzero loops and zero curvature alike must be reported with their budget, grammar, memory and score-region qualifications. No result establishes RCMT particles, physical annihilation, topological protection or universal persistence.
