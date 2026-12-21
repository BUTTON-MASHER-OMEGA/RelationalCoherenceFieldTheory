# Phase 4N | Which results survive changing the update rule?

The regular 600-cell and 3+2 both recur when the adaptive step history is removed. A third, locally stable geometry recurs as well. Neighborhood preparation greatly increased the regular-shell yield for the selected quintets. The previous claim of preparation-induced inertia remains withdrawn.

All conclusions concern the Phase 4E contact score on rigid 24-cells. The five-module clique, external contacts, isolation and the choice of modules to regroup are experimental inputs. We do not observe spontaneous 24-cell formation, spontaneous selection of five partners, projection or particle properties.

![Three five-module configurations](geometry.png)

## The return of seed 909

R denotes the regular 600-cell, T the 3+2 configuration and X the third geometry. In the independent 4B batch, start index 1 reached X under simultaneous Euler and midpoint updates. Reconstructing the earlier 4G encounter from seed 909 gave the same unordered geometry. A single rotation in four dimensions and a permutation preserving whole modules matched all 120 unit points to within 1.56e-6 maximum chord error. The search allowed reflections. The saved map has determinant +1. See match909.npz and congruence.py.

X has a useful descriptive label, **1+2+2**. One module has the same minimum angular separation of 23.8353 degrees from each of the other four. Those four form two pairs at 30.2551 degrees, with the four cross-pair separations at 30.5417 degrees. The numerical polar dual has 696 vertices, compared with 648 for T and 600 for R. All three have 120 dual cells. These are geometric diagnostics, with no implication for space filling.

Twelve small independent kicks of X, six from each origin, returned to X under each of the three main replacement rules. On one representative per geometry, a finite-difference check of midpoint at step 2 gave maximum singular values of 0.828 for R, 0.983 for T and 0.986 for X after removing the six collective rotations. All 24 internal directions contracted locally. Euler and refined midpoint also passed. This is evidence for local stability. It says little about how often random starts find X. See stability.csv and GEOMETRY.md.

## What changes on release

Holding the five selected identities fixed, we isolated them into a clique either before exposure or after 128 historical 4I neighborhood sweeps. Both branches used midpoint step 2 for release. The 80 comparisons reuse 40 initial selections across two graph conditions in eight seed families.

| Before / after | R after | T after |
|---|---:|---:|
| R before | 10 | 4 |
| T before | 49 | 17 |

Regular outcomes increased from **14/80 to 59/80**, with improvement in seven of eight seed families. Four went the other way. All 40 cases with a full shared set of rotations across the neighborhood released to R, as did 19 of the 40 others. The historical release gave 20 of those 40. Five individual release outcomes changed versus the archive. See before.csv and regroup_all.csv.

In a separate control, we reused 24 sets of left orientations and changed the right orientations directly, without neighborhood exposure. Exact common right symmetry gave 24/24 R. Independent perturbations of size .08 around the common orientation also gave 24/24 R. Independent right orientations gave 8/24 R and 16/24 T. Exact common symmetry is preserved by the unanchored gradient field in exact arithmetic (GEOMETRY.md). Recovery after perturbing it is the more informative observation. Preparation can favor compatible orientations, and this experiment also shows a route to R without prior compression. See direct.csv.

## Matched replays

The narrower mixed test starts with two R groups and three T groups on a supplied degree-eight graph. Direct release before contact by midpoint gave eight T outcomes. In the native column we evolve both neighborhood and release using the indicated method. Saved release reuses the same eight historical sweep-128 snapshots. Full means 24 shared rotations of one hand across all 25 modules before regrouping.

| Execution | Unrestricted R / T / X | Full neighborhood | R on saved release | R on native release |
|---|---:|---:|---:|---:|
| Historical reference | 2 / 14 / 0 | 2/8 | 7/8 | same as saved |
| Sequential, fresh step | 2 / 14 / 0 | 3/8 | 7/8 | 7/8 |
| Euler 2 | 2 / 13 / 1 | 4/8 | 6/8 | 7/8 |
| Midpoint 2 | 2 / 13 / 1 | 4/8 | 6/8 | 7/8 |
| Midpoint 1 | 2 / 13 / 1 | 4/8 | 6/8 | 7/8 |

The four new native runs all missed R on seed 1203. Historical release missed on 1204. Even equal full-neighborhood counts sometimes conceal different seeds. The eight native comparisons are a subset of the same families used above. Only the midpoint comparison has a directly matched pre-exposure baseline here.

All four replacement rules recovered the original R or T geometry after small perturbations of each of the 16 historical endpoints. A secondary gradient-free local candidate test yielded 2 R and 14 T on each of two schedules. Schedule 4901 needed an extended replay for three initially unresolved shapes. See five.csv, network.csv, discrete.py and extension.py.

## Shape versus stationarity

The original 1e-7 raw gradient threshold stands. Only 18/48 simultaneous five-module endpoints passed it. All 30 others were T. In the Euler run each T moved with a common generator of norm 2.96217e-7. Over another 64 steps coordinates moved by about 3.7e-5 while the entire matrix of internal dot products changed by less than 1.4e-14. The mean motion comes from the dispersion term in the individual local scores. A common turn has no internal relational signature in isolation. External contacts could make it detectable.

As a secondary diagnostic, subtract the mean generator before measuring the maximum residual. All simultaneous five-module and neighborhood cases passed that relative test. Every new neighborhood missed raw stationarity. The sequential runs missed relative tolerance in two of 48 quintets and all eight neighborhoods. Those are finite-budget observations. The historical horizons differ. See rotation.csv, solver.csv and GEOMETRY.md.

## Contact, memory and stiffness

For the six versus twelve size test every replacement rule gave the same counts. Without anchors both sides ended nearer the larger side B in 7/8 cases. Neither reference drew both sides within .20 of initial separation in any case. Seven reached 24 common right rotations. With .05 anchoring on A, both sides came close to A in 8/8 and all eight shared 24 rotations. With B anchored both sides were nearer B in 8/8, close in 7/8 and fully aligned in 7/8. Bridge density per module differs between sides. Static memory supplies an explicit preference.

All anchored new contacts passed raw stationarity. All unanchored contacts missed it. Seed 1402 also missed the relative threshold under simultaneous methods, as did seven unanchored sequential cases. Interpret these counts at the stated budget. See dominance.csv.

The median minimum relative right-sector curvature of the summed score went from -0.416 at initialization to +0.220 after relaxation. All eight changed sign, including under the three main replacement policies. The local gradient Jacobian gave the same qualitative change. Fresh states need not be stationary. This measures internal deformation. In the separate 0 versus 32 preparation test the prepared side drifted less in only 1/16 paired seeds under each synchronous integration choice. Median drifts at step 1 were about 0.11445 fresh and 0.11465 prepared. There is no support here for the former preparation-inertia interpretation. See stiffness.csv and inertia.csv.

## Verification and next question

See PLAN.md for the original scope and METHODS.md for inputs and replay order. The X investigation, relative diagnostics, direct orientation controls, 80 paired releases, finite candidate tests and inertia check are exploratory follow-ups. Run python -B tables.py and then python -B verify.py after generating the inputs. The local derivative agreed with central differences to 7.22e-12. Saved shape, contact and neighborhood frames passed unit and rigid-module checks.

Halving the midpoint step preserved the reported categories. Maximum labeled Gram differences were 2.23e-12 or less across neighborhoods and 7.0e-6 or less across contacts. One quintet, free start 15, had a large labeled difference of 0.650. Applying congruence.match to the step 2 and step 1 endpoints found a proper rotation and whole-module permutation matching both T geometries within 4.85e-13 (match15.npz). Identity assignments can change even when the final shape agrees.

The next question is whether a local measurement made before release predicts which five modules assemble. Test it on held-out seed families with matched selections and independently perturbed orientations. Keep the regular-shell classifier out of the update and retain all outcomes, including unfamiliar geometries.
