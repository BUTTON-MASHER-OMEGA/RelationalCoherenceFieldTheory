# Acceptance-profile comparison

All 540 scheduled runs: five graph fixtures × three initial mode patterns × three memory regimes × two scheduler orders × six profiles. `coupled_regions` and `chain4` share a carrier; their partial initial states differ.

| Profile | Runs | Accepted events | Generation with benefit | Generation without benefit | Balanced | Neutral | Exact active recurrence | Stationary |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P1_initiating_B1 | 90 | 178 | 3 | 0 | 36 | 4 | 0 | 90 |
| P2_complete_B1 | 90 | 193 | 3 | 0 | 48 | 5 | 0 | 90 |
| P3_total_relational | 90 | 129 | 0 | 0 | 0 | 0 | 0 | 90 |
| P4_P1_and_B_positive | 90 | 174 | 3 | 0 | 36 | 0 | 0 | 90 |
| P5_initiating_mean | 90 | 133 | 0 | 0 | 4 | 0 | 0 | 90 |
| P6_initiating_pure | 90 | 162 | 3 | 0 | 27 | 0 | 0 | 90 |

These counts exclude the deliberately constructed W3, memory-path and periodic-cycle experiments. Absence in this table is not an impossibility result.

| Carrier | Profile | States | Accepted transitions | Stationary states | Nontrivial SCCs |
|---|---|---:|---:|---:|---:|
| star4 | P1_initiating_B1 | 2048 | 11968 | 32 | 0 |
| star4 | P2_complete_B1 | 2048 | 11968 | 32 | 0 |
| star4 | P3_total_relational | 2048 | 11968 | 32 | 0 |
| star4 | P4_P1_and_B_positive | 2048 | 11968 | 32 | 0 |
| star4 | P5_initiating_mean | 2048 | 11968 | 32 | 0 |
| star4 | P6_initiating_pure | 2048 | 11968 | 32 | 16 |
| frustrated_triangle | P1_initiating_B1 | 512 | 2016 | 112 | 0 |
| frustrated_triangle | P2_complete_B1 | 512 | 2016 | 112 | 0 |
| frustrated_triangle | P3_total_relational | 512 | 1632 | 112 | 0 |
| frustrated_triangle | P4_P1_and_B_positive | 512 | 2016 | 112 | 0 |
| frustrated_triangle | P5_initiating_mean | 512 | 1632 | 112 | 0 |
| frustrated_triangle | P6_initiating_pure | 512 | 1968 | 112 | 0 |

Finite enumeration covers all four-direction modes and all binary transport assignments: 2,048 states on the four-vertex star, 512 on the triangle. The name `frustrated_triangle` identifies its default sign assignment; enumeration includes both flat and frustrated assignments. No memory in these transition graphs. P6 is initiating pure relational mean-plus-variance, unlike Carbon’s section-15 pure **affected** comparator.

P1 and P2 accept some mismatch increases even in these small spaces. P2 nevertheless strictly decreases the global sum of vertex scores with fixed memory; its bounded implementation only needs the affected region. This analytical potential is not a runtime global chooser.
