# Independent reproduction and corrections to reported values

## What reproduced

Carbon’s five saved JSON summaries reproduce without differences at the declared 1e−8 comparison tolerance. Its 12 tests pass. Independent matrix/vector calculations check **37,500 valid evaluator calls**, maximum scalar difference **1.42e−14**, with no affected/read-footprint discrepancies. All nine original confounder controls pass again; their individual results are retained in `results/carbon_replay/results/negative_controls_summary.json`.

The independent engine separately reconstructs BW0_K3, BW0_P4, BW1, BW3, C1, C2 and MW. The four-stage BW3 graph agrees with the source fixture’s names, edge IDs, incidence, transports and modes, up to 6.12e−17 in a trigonometric coordinate. W1–W5 and the Phase 1 W3 continuation agree with the earlier audit. The source adapters provide W1–W5/W3 input objects; all scores and independent commits in these checks are recomputed by the audit engine.

| Witness | Independent result and scope |
|---|---|
| BW0_K3 | Seed B=.68,R=1, ΔL=.32. Both the 54° concrete proposal and the α=.6 neighbor instruction support secondary generation, but they are different proposals. |
| BW0_P4 | Seed B=.2,R=1, ΔL=.8. The neighbor’s 45° event generates .292893 on the untouched tail edge while net resolving. |
| BW1 | Seed B=1,R=2, ΔL=1. The neighboring midpoint produces the same .292893 outward increase. |
| BW3, one stage | Seed and next event each increase L by 1. Next event has B=3,R=4. |
| C1, four-hop tail | Attenuating continuation and each immediate skip intervention reproduce. The long run approaches total L=2; its finite endpoint is approximately 2.0000000100, not an exact recurrence. |
| C2, four stages | L=17→18→19→20→21→22, including seed. Skipping stage k permanently prevents every subsequent original stage in that restricted stream. |
| MW | At γ=.8, pre-existing anchor tension admits a .5-increasing seed under mean-only P5; the neighbor subsequently increases an untouched edge by .133975. |
| W3, later continuation | At zero-based opportunity 13, the C-only event increases eleven previously seed-unaffected fan edges by R_out=1.01358894, net ΔL=.67784712. Its concrete C write is also rejected in S. |

For each matched opportunity, `A_independent_traces.jsonl.gz` stores scores in C and S, the identical C concrete proposal reevaluated in S, B/R/ΔL, initiating/read/write/affected sets, actual commits, shell totals and constraint deltas. It preserves same-instruction and same-concrete-write evidence separately. No source interpretation is substituted for those measurements.

## Corrections that the saved data already support

1. **BW3 downstream score:** skipped predecessor gives **+.078125**, committed predecessor gives **−.140625**, not −.171875. Before the enabled event the eight terms are `[0,0,0,0,1,1,2,0]`: mean=.5, second moment=.75, variance=.5 and score=1. Afterward they are `[1,1,1,1,1,0,0,0]`: score=.859375. The reported −.171875 comes from an incorrect pre-event variance. The sign, B/R and cascade still survive. `S/CAUSAL_WITNESSES.md:BW3`, `S/lco_p2_core/experiments_ab.py:308–419` and the saved JSON disagree on the numerical value.
2. **Carrier size:** the four-stage construction has **32 vertices and 31 edges**. One stage has 14/13. The reported 38/37 is not the four-stage fixture. Each additional stage adds six vertices/edges.
3. **Memory suppression:** source saved JSON and independent runs show γ=.5 initial-mode anchors preserve P1’s four-hop BW1 and BW3 streams. They do not give the advertised BW1 4→2 or BW3 4→0 suppression. This is a report/data disagreement, not a scorer defect. The bounded-range result is strengthened analytically in the memory report.
4. **Cardinal count:** the implemented six-topology domain contains **25,344 full states**, not 25,600. The triangle has 128 reduced / 512 full states, not 256/1,024. The zero-secondary result survives. See `exact_cardinal_enumeration.json`.
5. **K3 proposal identity:** α=.6 normalized linear mixing between east/north produces **56.309932°**, not 54°. The source evaluates its 54° concrete witness and regenerated instruction separately; both qualify. The report’s “identical” wording is wrong. Its .1692 tail increase belongs to the concrete 54° case.
6. **Collective fraction range:** tight K8 gives .790667 at one contact, .925135 at two and .963393 at four in the specified common history frame; the blanket 92.5–96.3% wording omits the one-contact case. Looser/distributed-interface extensions have different fractions. These are finite-budget measurements, not equilibrium percentages.

The raw source plots were regenerated only into the audit’s replay directory. New audit plots use the corrected data. All four original-stage skip interventions are preserved in `A_witness_replay.json` and the event ledger. Their causality is conditional on the frozen original opportunity stream, not necessity under arbitrary local refinement.

## Implementation findings are separate

The main scorer’s valid-input arithmetic is supported. The constructive checker now rejects the old three-parallel-edge false equivalence, but its numerical failure path can still falsely **certify inequivalence**. A constraint-object update with a mismatching internal ID can corrupt state indexing after an accepted/validated commit. These do not occur in the replayed mode/array-transport witnesses. Details and exact reproduction code are in [MATHEMATICAL_AUDIT.md](MATHEMATICAL_AUDIT.md) and `audit_repairs.py`.
