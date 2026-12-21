# Phase 4A Butterfly audit

**The 120-element encoding can be stationary, and nearby modes can relax toward equal strain. A single extra local proposal removes the protection in all 12 undriven trials.** The proposal moves halfway toward the existing wedge target. It uses no group information. This finding concerns a seeded quaternion model with two loops sharing C. It supplies no physical spin assignment or spontaneous formation of a 600-cell.

## Design and evidence

I used Carbon's original state, proposal, B1, R2 and commit functions with a separate scheduling harness. R2 requires no binding participant to worsen beyond 1e-10 and at least one to improve by more than 1e-10. The bank is M_fine plus T_full, memory weight zero. Aligned external contacts at A and D follow the original 12-sweep schedule, scaled to the reported peak quaternion angle. Angle units throughout are degrees on the unit quaternion sphere. Initial and final error are maximum absolute deviations of the six edge mismatch angles from the balanced targets.

The primary grid and four replay rows are in runs.csv. The two original unbalanced seed 101 twins match Carbon checkpoint transport events, endpoint deltas to 1e-9 and accepted mode counts. Balanced twins at seed 101 with 24 preparation sweeps accepted no preparation moves. The undriven twin rejected 72 wedge offers with no mode or transport commits. At peak 80 the driven twin committed a wedge on CD via E at step 55, sweep 5. This leaves the other order-ten cyclic generator. The subsequent delay and direction grids in followup.csv were added after inspecting the first results. Trials share initial states and schedules. Counts describe these runs and are not independent probability estimates.

**Retention here means zero accepted internal transport edits.** This conservative observable is available for every control, including infinite or unclassified closures. On seeded 2I each full wedge flattens a triangle up to subsequent central signs, leaving at most a cyclic group with signs. Sign changes alone need not reduce the group. At delay 4 one additional trial had sign edits only. A surviving cyclic control may also retain its group after losing a redundant generator. No group-order estimator is needed for the retention tables.

## Preparation changes the outcome

For C-A-B-C with identity tree transports and chord H from A to B, take m_A = H^(-1/3) m_C and m_B = H^(1/3) m_C using the principal root. Repeat on C-D-E-C. For 2I both loop angles are 36, giving six equal 12-degree mismatches. Random preparations below use Carbon's seeded modes instead, with the same two transports already supplied. Seed 101 is narrow, 102 wider, 103 Haar, and 104 through 112 use the 5 to 25 degree distribution. Each was crossed with four schedules. The preparation stage permits modes only and precedes contact attachment. Every trial then has 12 full sweeps.

| Mode-only sweeps | Unedited / 48 | Unedited and within 0.1 degree |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 1 | 0 |
| 2 | 3 | 0 |
| 4 | 6 | 0 |
| 8 | 15 | 0 |
| 12 | 29 | 3 |
| 24 | 39 | 32 |
| 48 | 41 | 41 |

This is imposed timing. A spontaneous separation of rates remains an open question. Carbon's seed 101 kept both transports under only one of four schedules at both 24 and 48 sweeps.

## Disturbance and recovery

I attached aligned contacts to the balanced state, held them fixed and rotated each internal mode in an independently sampled tangent direction. Each kick uses 12 paired direction and ordering seeds. The reported tolerance concerns edge angles, not recovery of absolute modes.

| Kick | Unedited 2I / 12 | Also within 0.1 degree |
|---:|---:|---:|
| 0.1 | 12 | 12 |
| 1 | 12 | 9 |
| 3 | 12 | 2 |
| 6 | 8 | 0 |
| 12 | 1 | 0 |
| 18 | 0 | 0 |

All seven balanced preparations (C5, 2T, 2O, 2I, Carbon generic, C10 and skew) accepted zero internal changes under zero drive. For the three matched pairs, A is unchanged. Write B = (w,0,-y,z) and A = (w,0,y,z). The C10 control uses inverse A and the skew control uses (w,z,-y,0). These keep both 36-degree angles and both signed j projections. The mutual axis angles differ. No finite order is assigned to skew.

| Peak along j | 2I / 12 | C10 / 12 | Skew / 12 |
|---:|---:|---:|---:|
| 0, 10, 20 each | 12 | 12 | 12 |
| 30 | 9 | 12 | 12 |
| 40 | 2 | 12 | 12 |
| 50 | 2 | 12 | 12 |
| 60 | 2 | 12 | 11 |
| 70, 80 each | 0 | 12 | 10 |

At peak 80, changing the physical drive axis with frames held fixed changes the ordering. The i and k comparisons do not keep the projections matched across pairs.

| Axis | 2I / 12 | C10 / 12 | Skew / 12 |
|---|---:|---:|---:|
| i | 0 | 0 | 0 |
| j | 0 | 12 | 10 |
| k | 12 | 12 | 1 |

There is no universal critical amplitude established here. The driven rows test seeded geometry relative to the disturbance. They do not isolate group order.

## Why equilibrium exists

With neighbors fixed, the local score is the mean plus population variance of a vector of mismatches including a zero memory slot. As a function of that vector it is convex, with partial derivative (1 + 2(ell_i - mean))/N for N slots. At the tested balanced states every derivative is positive since the largest mismatch is at most 1 - cos(24 degrees). On each triangle the two transported neighbors at a vertex have opposite tangent components, equal mismatch and thus equal derivative. Their derivative-weighted sum is a positive multiple of the current mode. An aligned contact adds a parallel contribution. Consequently the convex supporting-plane bound on the score change for any unit replacement m' is lambda times (1 - dot(m,m')), with lambda positive. This proves a strict single-mode minimum for all tested balanced pairs regardless of their mutual axis angle.

A full wedge changes one balanced edge from angle t to 2t, while a sign flip gives 180 - t. Both increase mismatch. The derivative for the changed slot starts positive and increases along the edit, so both endpoints veto either move. Mean alone gives the same veto. Dispersion is unnecessary for this particular stationary state.

## The escape and what it costs

For an edge transport U and its two-edge alternative V, add W = (U+V)/norm(U+V). Here the target is never antipodal. Independent frame rotations act by orthogonal left and right multiplication, so W transforms like U. Reverse transport is still the inverse. This introduces a fractional rotation outside the previous word operations. The old enlarged-group monotonicity argument cannot be assumed for the new bank.

On a balanced triangle a fractional geodesic move f changes the edited edge angle from t to abs(1-3f)t. Fractions strictly between zero and two thirds improve the exact score, subject to the numerical acceptance tolerance. Full sync overshoots. Half sync reduces 12 to 6. The first 18-degree loop already lies outside the original 2I geometry, whose nearest nonidentity angle is 36 degrees.

| Sequential edits on distinct edges | Absolute edge angles | Loop angle |
|---|---|---:|
| Start | 12, 12, 12 | 36 |
| Half | 6, 12, 12 | 18 |
| Half | 6, 3, 12 | 9 |
| Full | 6, 3, 3 | 0 |

Repeat on the other loop. Both endpoints strictly improve on each of six edits. All 36 within-loop order combinations passed with the first triangle processed first. The witness keeps modes fixed. The remaining nonzero mismatch illustrates why local mismatch and holonomy need separate measurements.

Separately, half_bank.py adds the halfway candidate alongside the full and sign candidates, shuffles the three and lets the same R2 rule choose, interleaving normal mode opportunities. All 12 schedules chose a half move first and ended with both loop angles below 1e-10 degrees without drive. No scripted escape order was imposed. These trials test an extension, not a requirement of the upstream contracts.

**Next question.** Which transport increments follow from the relational event model? Characterize admissible fractions and the relative frequency of mode and transport events before introducing a protective penalty. A proposal restriction chosen solely to keep 2I would encode the desired result.

## Reproduction

From this directory run the commands below with Python and NumPy in the same sibling-project layout. Carbon's package is read only. The scripts replace generated outputs here. The summary records source hashes, Python and NumPy versions. The verifier checks grid coverage, score deltas, key counts, two checkpoint comparisons and the saved witness. Rerun the scripts for full trajectory regeneration.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B audit.py
python -B followup.py
python -B escape.py
python -B half_bank.py
python -B verify.py
~~~

The 1,144 original-bank rows include four replays. The 12 autonomous extended-bank trials and 36 constructed paths are counted separately. This audit reuses Carbon's scoring code and therefore does not independently validate every line of the underlying implementation.
