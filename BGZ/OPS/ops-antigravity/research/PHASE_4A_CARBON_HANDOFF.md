# Carbon assignment · LCO Phase 4A · Survival of finite transport groups

Implement, run, verify and report a bounded experiment in a new sibling directory `projects/ops-antigravity/research/lco_phase4a_transport_groups/`. Resolve the equivalent research root in your checkout. Preserve prior packages and upstream documents. Work autonomously through completion. Save checkpoints and a compact handoff for independent Codex review.

## Research question

Can a small relational neighborhood retain the ability to generate the binary icosahedral group 2I through its closed-path transports while local refinement changes those transports and the neighborhood responds to a disturbance? When closure survives, what part follows automatically from the move set, and what part depends on local acceptance?

Dechant's Clifford spinor induction motivates the diagnostic. The 120 elements of 2I, viewed as unit quaternions with their Euclidean inner product, form the H4 root system, the vertices of the 600-cell. This phase tests retention of supplied algebraic structure. A later 4B would investigate recovery under continuous perturbations, and 4C would investigate unseeded selection. Execute 4A only.

Read the applicable RCF LCO, GCO, locality and event-minimality contracts, the Phase 3 participation policies, and the 3B protocol and implementation. Cite actual paths. Reuse tested scoring and commit logic where compatible. Record every departure in a short protocol before inspecting outcomes. Keep geometry, group recognition, closure size and future outcomes out of operational decisions.

## 1. Establish the algebra before simulating

- Represent modes as unit quaternions and directed transport by left multiplication, with U(v←u) inverse to U(u←v). Define path order explicitly. Score an edge by 1 − Re(conj(m_v) U(v←u) m_u). Use local frame changes m_v → g_v m_v, H_v → g_v H_v, U(v←u) → g_v U(v←u) inverse(g_u). Preserve the distinction between q and −q throughout.
- Use a common root and a spanning tree to compute fundamental loop holonomies. Compare subgroups up to simultaneous conjugation. Check a different root, tree, edge orientation, relabeling and independent local frames. Products of open edges in unrelated frames cannot serve as a group diagnostic.
- **Minimal carrier.** Two triangles C–A–B–C and C–D–E–C share only C. In tree gauge, set the four tree edges to identity and place the two generators on the chords so the indicated traversals give the specified pair. Include a second carrier with overlapping cycles, such as K4, with an explicitly declared redundant third generator. Include one pair of layouts with the same subgroup and different loop assignments. Keep the graph fixed during each trajectory.
- **Positive control.** With φ=(1+√5)/2 in scalar-first Hamilton convention, use A=(φ,0,1/φ,1)/2 and B=(φ,0,−1/φ,1)/2. Check A⁵=B⁵=(AB)³=−1. Independently enumerate the closure, certify 120 distinct elements and verify the nearest-neighbor graph against the repository 600-cell by isomorphism, including degree 12, 720 edges and nearest distinct inner product φ/2. The power identities alone are insufficient. If the reference is unavailable, give an independent standard coordinate construction and compare directly.
- Include trivial, cyclic, binary dihedral, binary tetrahedral (24), binary octahedral (48), binary icosahedral (120) and generic quaternionic controls. Publish generators and verify orders and group identities. Prefer exact arithmetic or exact finite multiplication tables for seeded groups. Include both central signs in the ambient table even when the initial subgroup lacks −1. For generic cases cap word depth and enumeration size, report unresolved closure honestly, and qualify every tolerance-based result.

## 2. Determine what the operators force

Use existing single-mode local interpolation/resultant proposals, central sign flips and wedge synchronization U(w←u) ← U(w←v) U(v←u). Include an explicit no-transport control and a sign-only transport control. Keep arbitrary continuous transport creation outside 4A.

Prove or refute, per connected component, that after any such step the new loop subgroup lies in the old subgroup enlarged by {±1}, using replacement of edited edges by old walks. Test whether the centrally enlarged subgroup can increase or recover after strict loss. Track both the ordinary and enlarged groups, including the quotient by the central signs.

On the five-vertex carrier, synchronize each triangle edge separately on a clone. Does this kill one independent generator, leaving at most cyclic closure? Show the exact before/after generators and group orders. Check which cases on K4 retain the group through redundancy. If a move family forces survival or loss, report the structural reason and use that arm as a control.

## 3. Test the LCO decision

Use Phase 3 R2 as baseline. One written mode binds its site, a transport edit binds both endpoints. Require all binding score changes ≤ 1e−10 and at least one < −1e−10. Preserve the executable B1 mean-plus-population-variance convention, including its memory slot. Compute R1 endpoint sum and P2 complete affected sum as side diagnostics. Report their disagreements. Keep anchors fixed during scoring and declare post-commit memory updates. Verify replay, rejection rollback and frame covariance before running the grid.

1. For each initial and final state, evaluate every elementary transport candidate on independent frozen clones. Record duplicate/no-op proposals, numerical validity, endpoint score changes, mismatch gains and losses counted once, acceptance, and the hypothetical group change even on rejection. Use local scores alone for decisions. Repeat this census immediately before the first accepted group loss or at the first rejected group-breaking proposal if available.
2. Run matched undriven and driven twins. Use a declared, reversible external mode drive through boundary contacts outside the internal loop graph. Document which sites participate, how external frame references transform, and how the return/recovery is measured. Keep external interventions separate from accepted LCO updates. Record internal mismatch, boundary response, accepted mode and transport changes, and closure at every transport change.
3. Compare the same candidate family under a diagnostic-blind control that commits valid transport proposals without the LCO gate. Pair proposal instructions and random streams, record the first divergent decision, and use same-state clones to distinguish selection from later trajectory divergence. Include coarse versus fine mode steps on a small subset to detect artificial locking.
4. For any surviving 2I example distinguish frozen transport, sign-only edits, accepted noncentral edits preserving the subgroup, redundant generators, and explicit score rejection of available subgroup-breaking edits. Compare against other groups using matched carrier, drive, mode seeds and schedule. Report initial mismatch and generator angles as possible confounders. A group-specific ranking requires comparable starting conditions.

## 4. Define what is accessible

Report separately the full algebraic closure, distinct transformations realized by closed walks under a fixed edge-traversal budget, and actual accepted state changes. State the walk budget and count inverse steps. Traversing a loop and committing an LCO edit are different operations. If the model lacks a physical probe or an admissible sequence rule for traversals, mark operational accessibility open. Do not infer physical spin, particle identity or natural selection from the seeded closure.

## 5. Bound the run and make it auditable

Start with two carriers, seven group families, three matched seeds, zero memory and driven/undriven twins. Use a fixed small sweep budget and a reproducible fair order over local opportunities. Restrict extra controls, memory and R1 continuations to a documented representative subset. Cache finite group tables and recompute group diagnostics only on transport changes. Checkpoint each completed arm and support resume. Prioritize the frozen census and minimal loss witness if compute is constrained. Avoid a large parameter sweep.

Return a concise report, protocol, runnable code, tests, machine-readable per-arm results, replayable witness traces and reproduction commands. Give counts for offered, accepted, rejected and group-breaking opportunities. Include negative results and incomplete arms. Close with the strongest supported answer to each question.

1. Can five relational sites encode the full 600-cell through their loop group?
2. Which available local edit destroys that ability, and when does the LCO accept it?
3. Does any neighborhood retain 2I while genuinely changing noncentral transports and responding to the drive?
4. What survives because of the update algebra, graph redundancy, proposal limitations or the LCO score?
5. What evidence would justify a continuous-recovery experiment in 4B?
