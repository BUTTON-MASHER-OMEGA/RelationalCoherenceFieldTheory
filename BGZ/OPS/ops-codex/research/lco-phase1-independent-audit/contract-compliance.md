# Contract compliance and implementation boundaries

The upstream documents supply an authority hierarchy and input restrictions. They do not select one of these experimental policies. Source hashes and repository commits are in `results/provenance.json`.

| Layer | Role and authority | Audit assessment |
|---|---|---|
| RCF invariant kernel | Root invariants, anti-backflow; `rcf/core/S∞.RCF.Invariants.v1.1.md:3–12,71–83` | Read-only; no downstream dynamics promoted into invariants. |
| RCD | Eliminative/history-sensitive formalism; `rcf/core/rcd/rcd.md:66–84,118–127` | Explicit EMA anchors are not a complete implementation of retained elimination history. Fixed-graph refinement tests do not assert that they are. |
| LCO evaluator | Local, finite, deterministic, geometry-neutral, nonmutating; `rcf/modules/lco/lco-invariants.md:42–55,74–98` | Supported on tested valid inputs. Invalid metadata and memory validation have gaps below. |
| Score | Mean plus population variance is an example; `rcf/modules/lco/lco-core.md:100–168`, `lco-operator.md:127–138` | B1’s formula is preserved as a realization. Total mismatch and B-positive comparators are research policies, not canonical LCO definitions. |
| Policy | Separate proposal interpretation/acceptance; no universal descent or convergence; `rcf/modules/lco/lco-update-policy.md:18–39,76–111` | Subject separation is sound. W2/W3 are policy behavior, not violations just because mismatch increases. |
| Temporal interface | Immutable externally supplied weights/provenance; `rcf/modules/temporal-interface/interface.md:14–24`, `lco-invariants.md:116–123` | No inferred gamma is fed into an upstream operator here. Extensive coarse surrogates are explicitly outside the unit-weight contract. |
| Event resolution | Indivisible transition at declared resolution; `rcf/core/calculus/event_axiom.md:27–38` | Software atomicity is tested. Arbitrary coordinated writes are not thereby certified minimal RCF events. A grammar/resolution declaration remains necessary. |
| RCMT adjacency | Explicit bounded local rules; `rcmt/physics_interface/local/constraints/adjacency_refinements.md:27–49` | No adjacency construction or elimination performed. Graph topology remains fixed. |

`relational-inertia.md`, `dominance-and-alignment.md`, `constraint-accumulation.md`, and `constraint-saturation.md` are explicitly provisional, noncanonical interpretations in their document headers. They do not override the kernel or specify executable monotonic resistance, capacity, or universal dominance laws. Constraint density in `rcf/modules/temporal-interface/local-constraint-density.md:56–66,87–94` is operator-independent admissible-set narrowing, not degree or measured mismatch renamed.

## Separate operational responsibilities

1. **State:** supplied graph, normalized modes, reciprocal transports, optional anchor records.
2. **Candidate generation:** external proposal opportunities or a declared local neighbor interpolation. A winning supplied candidate does not establish that another generator discovers it.
3. **Frozen evaluation:** constraint deltas, scores and read dependencies, with no commit.
4. **Admissibility:** finite/norm/transport/input checks, plus any separately declared architectural restrictions. The source’s `admissible=True` does not certify a complete RCD history or event-minimality contract.
5. **Acceptance:** one explicitly named profile, with its own scope, objective and threshold.
6. **Commit:** validate the complete temporary state, then replace state records atomically. EMA changes occur after acceptance and must be included in recurrence state.
7. **Coarse representation:** an external approximation of declared omitted observables, never a silent change of upstream gamma.

The audit reference engine recomputes full tiny graphs for numerical instrumentation. Policy scalars depend only on initiating or affected local scores/constraint deltas; no regional statistic enters proposals or acceptance. This is not an optimized production implementation with a claim of minimal actual memory reads. P2 mathematically depends on a wider neighborhood than P1. Both are bounded for the declared finite-degree fixtures.

## Executed implementation checks

- Carbon’s 59 tests pass. All eight published result sets replay with zero structural/numeric differences at the stated \(10^{-8}\) comparison tolerance, including exact reported endpoint hashes.
- Independently recomputed valid-input diagnostics agree on 16,658 calls. A separate 125-event sample crosschecks the independent finite-bank engine against direct formulas and the subject evaluator; maximum error is recorded in `finite_engine_crosscheck.json`.
- W1–W5 pass deterministic replay, unchanged-state hashing, independent local-frame changes and arbitrary relabeling/reordering.
- Invalid zero modes and mixed valid/invalid mode batches are rejected; failed atomic commits leave the original state unchanged. Rejected policy moves remain uncommitted in the source test suite.

## Defects and qualifications requiring review

**General equivalence false positive — substantive.** Matching individual holonomy spectra and vector Gram matrices does not establish simultaneous equivalence of transport families. The small certificate is in the mathematical audit. `is_local_frame_gauge_equivalence` inherits this diagnostic limitation. Genuine covariance remains supported.

**Memory validation mismatch — implementation defect.** On a strict two-dimensional state, a proposed `MemoryRecord(gamma=2, strict_upstream_bounds=False)` is reported admissible by the frozen evaluator, but atomic commit raises because gamma exceeds the state’s contract. A three-dimensional anchor proposal raises an uncaught dot-product error during evaluation instead of returning an inadmissibility result. The memory-override loop at `S/lco_foundations/proposal_evaluator.py:248–252` validates the vertex ID but not record compatibility. State commit validation at `state.py:239–255,364–381` prevents partial mutation. A policy must not assume that every `admissible=True` memory proposal is committable.

**Unknown initiating metadata — validation gap.** An unknown initiating vertex raises an uncaught `KeyError` outside the initial exception handler (`proposal_evaluator.py:264–284`). In the adversarial record, a later direct state-update call can still succeed because the low-level state mutator knows nothing about initiating metadata; this is a separate direct-call probe, not evidence that the executor committed a rejected event.

**Total-with-memory score labels — reporting offset.** `ResolvedTotalMismatchPolicy(include_memory=True)` uses relational `resolved_before_total` as its displayed before value, then adds a total-with-memory delta (`S/lco_foundations/policies.py:190–198`). For W1 it displays 6→−0.25, whereas actual relational-plus-memory mismatch is 6.25→0. The acceptance difference is correct; those absolute before/after labels are not actual total-with-memory scores.

**Memory-only path bookkeeping — limited scope.** The path helper’s B/R/peak fields are relational. An audit probe with a changed anchor has relational delta 0 and memory delta 1. Treat the helper as relational accounting; it does not establish a memory-inclusive barrier.

**Documentation corrections.** Fix the affected-score limit and plot legend; distinguish second-moment dispersion sufficiency from collateral resistance; separate absolute frustration floors from incremental collective-rotation cost. The operational-boundary file’s “1 to 49 vertices” claim also excludes its own equal-degree background embedding: at \(k=48\), that fixture has 2,305 vertices and 2,304 edges. These computations were still small and inexpensive.

No source edits are included. The original 33-file package manifests agree before and after execution; final verification checks them again. Existing unrelated upstream bytecode/status changes were not reverted or attributed to this audit.
