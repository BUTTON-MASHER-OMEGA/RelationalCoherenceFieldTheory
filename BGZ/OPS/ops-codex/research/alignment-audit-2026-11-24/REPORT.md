# Coupled X₄₀: alignment versus unwinding audit

2026-11-24. Independent checks; original harness, carrier and upstream contracts unchanged. No physical interpretation or architectural promotion.

**Strongest surviving claim:** for the supplied initial states, finite optimizer and γ=0.25, fixed memory can make mode-only alignment cheaper than the tested unwinding endpoints. It does not establish a policy-independent preference for alignment. With the same footprint and sliding memory applied to all candidates, unwinding wins on every vulnerable patch of Exp-4B and Exp-4D. The original harness supplies the transport candidates externally; it does not demonstrate their autonomous local discovery. A2 actually accepts no seam edits in these headline runs.

## Reproduction and audit design

`headlines.txt` captures the original `rcmt_twist_alignment_vs_annihilation.py` running successfully, including its complete eight-case table. Exp-4B A2 retains both negative belt signs and reaches interface mismatch0.109 and total score4.30; Exp-4D reaches0.064 and4.16. B1 rejects both supplied unwinds in those two cases. Exp-4A B1 unwinds **A only**, producing(+1,−1). These reproduce the harness; the report's broad preference requires additional controls.

The audit imports the subject's scorer and construction, verifies its full600-cell adjacency against repository `SixHundredCell`, and independently computes the joined binary incidence ranks and cycle basis. It replaces expensive constructor-based copies with deep copies in its own process only. Neither source file is edited.

For each of eight original initial snapshots, each collar and each of its ten vulnerable patches, compare all flat central-sign edits supported on that patch. There are32: identity,15 nonidentity even-loop edits,16 odd-loop edits. The bank is generated from **triangle parity alone**; belt signs classify outputs afterward. This covers10,240 candidate endpoints:8 scenarios ×20 patches ×2 memory policies ×32 edits.

Each trial has the same allowed50-edge transport footprint,16 writable modes/anchors, same outside fixed state, same initial anchor H=m(snapshot), γ=0.25, and same15 ordered coordinate sweeps (240 mode proposals). Propose the normalized transported-neighbor resultant plus γH; accept a mode proposal only if that vertex's mean-plus-population-variance score decreases. Fixed memory never changes H. Sliding memory uses H←normalize(0.75H+0.25m) after each accepted update, on **every** candidate branch. All branches read the same score neighborhood, including external neighbors of writable modes. This is a disclosed finite heuristic, not a proof of optimized joint minima.

The score for candidate comparison is the sum over the same16 writable vertices. We also save the score change over all affected vertices, since an accepted coordinate move can change neighbor scores. GCO is not used as a controller. `rcf/modules/lco/lco-operator.md:127–138` calls this functional an admissible example, not the uniquely prescribed LCO. Anchor mutation and the multi-star proposal grammar remain experimental choices.

## 1. Matched signed differences

Let M be mode relaxation with no transport edit, P the cheapest tested **nonidentity twist-preserving** edit plus relaxation, and U the cheapest tested twist-changing edit plus relaxation. The table gives endpoint differences relative to M, with extrema across20 independent patch snapshots. Lower is better. Transport acceptance requires beating M by1e−9; if no edit does, retain mode-only relaxation.

| Case | Memory | P−M range | U−M range | Accepted preserving / changing events |
|---|---|---:|---:|---:|
| Ctrl-3 |Fixed |+0.06052…+0.06054 |+0.47605…+0.48131 |0 /0 |
| Ctrl-3 |Sliding |+0.00929…+0.06059 |+0.28238…+0.32729 |0 /0 |
| Exp-4A |Fixed |−1.17696…−1.17693 |−0.82863…−0.80326 |20 /0 |
| Exp-4A |Sliding |−1.26615…−1.17696 |−1.06631…−1.01856 |20 /0 |
| Exp-4B |Fixed |+0.05730…+0.05939 |+0.02061…+0.03371 |0 /0 |
| Exp-4B |Sliding |−0.00620…−0.00066 |−0.19727…−0.18811 |0 /20 |
| Exp-4C |Fixed |−0.25730…+0.06088 |−0.31875…+0.09584 |3 /3 |
| Exp-4C |Sliding |−0.35904…+0.06176 |−0.54231…−0.13516 |0 /20 |
| Exp-4D |Fixed |+0.05855…+0.06172 |+0.07673…+0.09138 |0 /0 |
| Exp-4D |Sliding |+0.01716…+0.05941 |−0.14751…−0.13614 |0 /20 |

These are independent choices from shared snapshots, **not20 consecutive commits to one evolving system**. The selected edit, its parity, exact edge support, accepted coordinate-update count and every candidate's signed endpoint differences are in `matched.json`. `summary.json` includes Ctrl-1A/B and Ctrl-2 as well. Ctrl-2 accepts2 changing events with fixed memory, and1 preserving/4 changing events with sliding memory; the remaining patches prefer mode-only. On initially trivial collars an odd edit creates twist rather than unwinding it; raw output deliberately calls these “changing” events.

**Memory comparability:** sliding endpoints have different H histories. Using their current H is a well-defined declared policy score, but does not measure disruption relative to the original anchor. Therefore each candidate also has an endpoint score recomputed against its **initial** anchors. For the sliding-selected U endpoints, U−M under that common anchor is+0.00182…+0.02945 in Exp-4B and+0.04612…+0.08126 in Exp-4D. Their apparent preference reverses again. This is why the conclusion must name the memory policy and reference score.

**Small counterexample to a universal alignment preference:** one Exp-4B or Exp-4D patch with matched sliding anchors suffices. All20 yield such counterexamples under the current-anchor comparison. Conversely, Exp-4A shows that an unwind beating mode-only need not beat a competing preserving edit.

Concrete shared-snapshot choice, **Exp-4B, collar A, patch(108,113)**:

| Memory / candidate | Transport edits | Signed endpoint−snapshot | Accepted mode updates in trial | Final transport choice |
|---|---:|---:|---:|---|
| Fixed / M |0 |−0.107893 |132 |Chosen: mode-only |
| Fixed / P |10 |−0.049258 |136 |Rejected |
| Fixed / U |16 |−0.078852 |107 |Rejected |
| Sliding / M |0 |−0.114781 |172 |Not chosen |
| Sliding / P |18 |−0.119273 |178 |Rejected |
| Sliding / U |18 |−0.305245 |136 |Chosen: changing edit |

All31 nonidentity transport candidates were proposed and evaluated on this patch. The sliding winner changes the belt sign, with U−M=−0.190464. Its exact18-edge support is candidate19 of that row in `matched.json`. Trial mode updates on losing candidates are rolled back, not committed to the shared snapshot. The accepted count here describes the winning one-event trial, not a subsequent full simulation.

### Original B1, separately for each carrier

The original one-witness sequential policy gives the following signed joint differences, without max(0,delta) clipping:

| Case | A difference / action | B difference / action |
|---|---|---|
| Ctrl-2 |−0.071461 / unwind |Already trivial, skipped |
| Ctrl-3 |+0.481308 / reject |+0.478580 / reject |
| Exp-4A |−0.576159 / unwind |+1.094991 / reject |
| Exp-4B |+0.320582 / reject |+0.302127 / reject |
| Exp-4C |−0.152357 / unwind |−0.154956 / unwind |
| Exp-4D |+0.489693 / reject |+0.478003 / reject |

B is evaluated after A's accepted update in this replay, matching the original policy. These numbers differ from the matched all-edit best endpoints because original B1 supplies only one particular representative and patch per carrier. Initializing its displayed maximum at zero hides both negative Exp-4C values; a positive maximum also hides Exp-4A's favorable A update. `B1-signed.json` preserves every branch.

### Endpoint versus path

Every candidate record separately stores the immediate transport-only jump, endpoint difference, sampled sweep scores, maximum sampled excursion and sum of positive sampled sweep increments. A split path that first flips transport and then relaxes can have a large initial spike while the atomic joint endpoint is favorable. That spike is not a lower bound on every possible coordinated path. We did not optimize paths or assign physical work. The samples do not resolve continuous trajectories between updates. Strict descent of each updated vertex does not guarantee descent of a patch sum or global score. The original ledger's `memory_disruption_sum` is a **final-state** sum against its current anchors, not a measured cumulative history integral.

## 2. Coverage, locality and initiation

The32 edits exhaust the flat **central sign** kernel in each50-edge patch: binary nullity5, with16 representatives in either belt parity class. We score all of them on both collars in both memories. Mode relaxation is finite and from one starting snapshot; arbitrary quaternion transports, arbitrary continuous mode optima, other patches and multistep schedules are not exhaustively searched.

Original B1 tests one witness on one patch of each nontrivial collar. A2 scans ten precomputed cut representatives, gates on the current belt sign, computes the current negative-edge set over the whole collar, and considers their symmetric differences only if nonempty and≤16 edges. **No distinct pair of its supplied cut representatives passes that size filter**, on either collar. `additional-checks.json` records all200 ordered cut-pair checks. Identity pairs have empty differences; distinct pairs exceed16. Thus no seam candidate can be reached from the initialized cut under this A2 grammar. An instrumented Exp-4B replay confirms an empty seam trial log; headline affected-transport counts are zero. A2's numerical success is mode relaxation with sliding anchors, not accepted mode-plus-seam alignment.

There is therefore no actual A2 seam read/write footprint to claim as a successful local event: the write set is empty. Preselection nonetheless reads the full collar's160 core edge signs, the diagnostic belt and the precomputed witness list. If a trial existed, the scorer would read neighbors of its endpoint vertices, potentially beyond the nominal patch; `audit.py` instruments score reads and edge writes before testing containment. No observed trial certifies a general locality property for hypothetical candidates.

**Original initiation gap:** A2 and B1 explicitly consume belt signs and supplied witness lists; no original rule is shown discovering a competitive edit using only declared local inputs. A1 searches quaternion candidates on scheduled bridge edges and is a different proposal grammar.

**Independent bounded proposal test:** for an externally scheduled two-star patch, the audit generates its32 flat sign edits using only incident-triangle constraints, scores all candidates using the declared patch read region, and selects a strict endpoint winner over mode-only. No belt sign or witness list enters generation or selection. The table records which generated transport events are accepted; all other trial transport edits are rejected. Thus a local-input candidate enumerator *can* find competitive preserving/changing edits under the tested policy. It is an added experimental rule, not evidence that the original LCO supplies it or that boundary mismatch autonomously recruits the correct two-star patch. Patch scheduling and recruitment remain external; the experiment is a one-event reachability test, not autonomous interacting dynamics.

## 3. Joined topology and movable holonomies

The implementation has80 vertices,330 edges and400 filled triangles. Exact binary elimination gives rank d₀=79 and rank d₁=240, hence:

`beta1 = 330 − 79 − 240 = 11`.

`topology.json` provides11 explicit cycle paths: the two collar belts, plus9 cycles joining each nonreference bridge to a reference bridge using declared within-collar BFS paths. Their cosets are independent modulo triangle boundaries: adding them increases the boundary-span rank by11. Initial holonomies of all11 are saved for all eight scenarios.

The two negative belt signs describe only two coordinates. Initialization fixes the other nine through core paths and the chosen identity bridge transports. Mode-only moves change none. Original A2 has no accepted transport moves, so all11 stay fixed in its headline run. A1 may change bridge-cycle holonomies because bridge transports are unconstrained by filled faces. The supplied core sign edits can change belt and bridge-cycle values according to their overlap. Even a core coboundary restricted to one collar can alter bridge cycles if incident bridge transports are held fixed.

**Minimal counterexample to a two-coordinate description:** flip the reference bridge sign alone. Both collar belts and all400 filled triangles remain unchanged, while all nine chosen bridge-cycle signs flip. The test is in `additional-checks.json`. A phrase such as “two distinguishable twist sectors” can describe the belts, but does not give the combined first cohomology dimension.

## 4. Projection observables and pairing

Section8's actual mode-only35-sweep state reproduces the reported bivectors and mean tetrahedral resultant norms3.934706(A),3.934257(B). Under independent seeded quaternion frame changes, modes, anchors and incident transports are transformed consistently. Scores, edge mismatches, belt traces and tetrahedral resultant norms remain invariant to numerical tolerance. The reported raw averaged bivectors do not. For A, its reported six components change from

`(-0.4947,0.1242,0.1750,0.1747,-0.1245,0.0931)`

to

`(-0.3171,-0.0813,-0.0566,-0.0569,0.0810,0.2707)`.

The code sums wedges living in different receiving frames without transporting them into one common frame. One frame change at belt vertex109 already changes the raw average in the initial state; the minimal witness is saved separately.

An independently defined correction transports each receiving-frame wedge back along a sorted-neighbor BFS tree to `upper_belt[0]`. It transforms covariantly in that base frame; measured covariance error is2.74×10⁻13. Its components still require a declared reference frame. Path dependence is representation-sensitive: traversing the twisted loop gives H=−I. It changes a vector by norm2, but **leaves its bivector conjugation unchanged**, since(−I)B(−I)ᵀ=B; the measured bivector path error is zero. We do not infer a bivector obstruction from the vector sign. Noncentral holonomies, including bridge holonomies after other protocols, require their own path checks.

Both coordinate reflection σ₀:(w,x,y,z)→(−w,x,y,z) and antipode z:x→−x map the northern vertex **set** onto the southern set and map its80 tetrahedra onto the southern tetrahedral set. Their pointwise pairings are different:0/40 vertex images and0/80 tetrahedral images agree. The system initializes B modes via σ₀, not via z. Thus the set equality in `routing.dual_pair` survives, while reading it as the specific pointwise identification used by the experiment does not.

Routing assessment:

- `adjacency`:80 dual vertices and120 internal dual edges per collar follow shared-triangle incidence and survive frame/map tests. These are dual subcomplex records, not a constructed complete projected120-cell.
- `dual_pair`:set equalities survive; distinguish the two bijections explicitly.
- `mode_identity`:belt traces and transported tetrahedral resultant norms survive. They omit the nine bridge sectors and do not by themselves establish physical identity.
- Raw orientation bivectors:fail local-frame invariance; common-frame transport is necessary. Central-loop ambiguity disappears in this two-form representation.
- `hopf_identity`:the function returns a fixed label. These checks do not independently verify its full left/right-coset interpretation or make it an observed dynamical invariant.
- `coherence_band` and `container_state`:their numerical classifications survive frame changes because their inputs do; thresholds and containment labels remain experimental heuristics, not upstream derivations.

## Artifacts, limitations and reproduction

Read-only source inputs: `projects/ops-antigravity/research/RCMT_Twist_Alignment_vs_Annihilation_Report.md` and its Python harness. Source references of particular relevance are its `run_resolution_A2_nongauge_helical_mode_alignment`, `run_resolution_B_twist_annihilation`, `TwoCarrierSystem.__init__`, and `build_120cell_dual_routing_record`. Upstream scoring/memory/GCO interfaces were consulted without editing them. No conserved work, physical time, projection scale or physical annihilation was inferred.

Exact PowerShell commands, from `C:\Users\blaur\projects\theory`:

```powershell
$auditPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
& $auditPython -X utf8 -B projects/ops-antigravity/research/rcmt_twist_alignment_vs_annihilation.py
& $auditPython -X utf8 -B projects/ops-codex/research/alignment-audit-2026-11-24/audit.py
& $auditPython -X utf8 -B projects/ops-codex/research/alignment-audit-2026-11-24/checks.py
```

The independent audit takes about22 seconds and the additional checks about2 seconds on the existing Python3.12.4 / NumPy1.26.4 environment. No dependencies were installed. `-B` prevents source-tree caches. `manifest.json` hashes the original harness/report and audit; `artifact-manifest.json` hashes deliverables. Full individual candidate differences, accepted mode counts, selected transport events, score traces, read/write domains and frozen-anchor endpoint checks are retained in `matched.json`; `matched-table.json` and `summary.json` summarize them. These deterministic finite-budget comparisons do not establish unique optima, a critical γ theorem, arbitrary path barriers or autonomous patch recruitment.
