# Admissibility scope and upstream event semantics

## Which sets are distinct

For one mode write at v, the written set is {v}, affected relations are all incident edges, and changed score vertices include v and its neighbors. Complete affected scoring may read another hop of unchanged relations and endpoint modes. For one transport write, the affected relation is that edge and both endpoint scores can change. A generator can have a smaller read set than the evaluator.

“Event participants” has no independently binding field in the package. `initiating_vertices`/`initiating_constraints` are caller-supplied metadata; they are not automatically the written, affected or read sets. Unknown IDs are now rejected, but omission of a natural participant is not validated. See the two-edge midpoint-only counterexample.

The independent trace records these sets separately. B/R always count affected relations once. Shells are disjoint and additive. Summing endpoint incident mismatch double-counts edges and is never substituted for the single-counted total.

## Actual upstream evidence

- `rcf/modules/lco/interface.md:14–24` requires a declared bounded local evaluation, separates diagnostics from mutation/selection/scheduling and prohibits a universal descent guarantee.
- `rcf/modules/lco/lco-invariants.md:42–55,94–98` requires locality and explicitly says any current-state acceptance restriction is policy-specific.
- `rcf/modules/lco/lco-operator.md:109–138` permits local algebraic combinations, means, variances and sums of squares, with uniform relational treatment. Mean plus variance is an **example**, not compulsory.
- `rcf/modules/lco/lco-update-policy.md:18–24,76–108` separates policy and scoring, allows declared local admissibility restrictions, and forbids global selection/normalization or gamma-dependent decision logic outside the scored terms.
- `rcmt/local/constraints/lco.md:14–16,62–86,90–100` consumes declared local candidate scores and thresholds without specifying a unique acceptance footprint.
- `rcf/core/calculus/event_axiom.md:27–38` defines indivisibility at declared resolution, not a universal set of endpoint votes.
- The optional `rcf/core-adjacent/framework/event_filtration_D1.md:44–58,73–80` makes minimality relative to the declared decomposition grammar. It does not introduce mandatory all-affected descent.

None of these contracts says that every affected vertex must determine acceptance, that every affected score must individually improve, or that a complete affected sum must decrease. Nor do they privilege an initiating-only sum. Even P2 aggregates scores; it is not unanimous non-increase at every affected vertex.

## Profile classification

“Compatible” below means a declared bounded **experimental consumption/acceptance realization**, not authorization to silently replace an already adopted scorer. Whether it should be the architectural adoption is underdetermined for all six.

| Profile | Research compatibility | Required by upstream? | Qualification |
|---|---|---|---|
| P1 initiating B1 | Compatible | No | Uses the permitted example scorer at a declared initiating scope. |
| P2 complete B1 | Compatible | No | Reads a larger bounded region; no contract requires that aggregation. |
| P3 single-counted relational descent | Compatible as explicit relational comparator | No | Its decision uses local affected-edge deltas. The implied whole-graph decrease on a fixed carrier is an identity, not a global chooser. It is not a memory-inclusive scorer. |
| P4 P1 plus B>0 | Compatible as explicit local gate | No | Does not use gamma directly; excludes legitimate benefit-free pathways by declared choice. |
| P5 initiating combined mean | Compatible as explicitly declared alternative score profile | No | Includes memory with the same count; mean-only is not silently relabeled as B1. |
| P6 initiating pure mean/variance | Compatible as explicitly labeled pure-relational comparator | No | Omits the combined memory slot and is not the upstream combined scorer at gamma=0. Production integration would need an explicit scorer/adaptation choice. |

If these were claimed as the **same fixed scorer**, P3/P5/P6 would be a semantic substitution. Here their different objective records are explicit and they are research comparisons. Conversely, reading full-graph diagnostics into a runtime event chooser would be incompatible; no profile here does so. The audit reference recomputes tiny graphs for instrumentation, while all acceptance dependencies are the specified local terms. Far-field diagnostic values do not enter candidate generation or acceptance.

Memory-free four-stage BW3 actually has:

- P1/P4/P6: seed and all four original stages accepted; C-only outward net generation reaches shell four.
- P2: seed accepted, downstream original stages blocked; it does **not** reject the seed in this fixture.
- P3/P5: seed rejected, so no realized original cascade.

P1 stage ΔC is −.140625. P2’s first intermediate-stage ΔC is +.171875; the one-stage terminal-cell complete score is +.78125 because four degree-one pads replace the intermediate cell’s high-degree child. Participant aggregation and the receiver’s local degrees therefore change the outcome without changing the event’s per-edge ΔL.

## Minimal unresolved architectural question

**For each declared atomic update class, which local evaluators have a binding role in admissibility, and how are their scores combined?**

Answering that requires distinguishing participant scope from consequence/read scope and stating the active decomposition grammar. Software-atomic commit is not a proof of irreducibility under every finer angular bank. Smaller allowed moves can make a finite jump decomposable or permit a receiver to accommodate before the original jump becomes admissible.

The current contracts leave this choice open. Neither amplification nor its prevention supplies the missing authority. No new policy, unanimous-vote requirement, complete-affected descent gate or global descent law is introduced by this audit.
