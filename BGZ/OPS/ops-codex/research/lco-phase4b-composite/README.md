# Phase 4B | Five rigid 24-cells and two recurring arrangements

**Conditional assembly succeeded.** Under a proposed overlap cost, 13 of 80 unrestricted random orientations reached the regular 600-cell within tolerance. The other 67 shared a 3+2 pattern of pair separations. The experiment assumes five intact blocks and complete contact. It does not explain their survival or why five would gather.

## Carrier test first

The same undriven Phase 4A Butterfly bank, R2 and 12 schedules (101–112) retained the prepared 2T and 2I transports in 12/12 trials each. Adding the local halfway wedge proposal unwound both loops to below 1e-8 degrees in all 12 trials for each group. This tests two generators on a five-site carrier. It is insufficient evidence for the persistence of a material 24-cell. The assembly experiments below enforce rigidity by construction and do not run that carrier dynamics inside each module.

## Model choices

H consists of the eight signed coordinate units and sixteen half-sign vertices in unit quaternion space. Restricted orientations are qH. Unrestricted rotations are qHr with independent unit quaternions q and r. Both fix the common center, size and internal structure. Initial quaternions are normalized independent Gaussian vectors. A shared frame is used. The initial contact graph connects every module pair. No 600-cell edges, generator values, matching tests or Hopf data participate in update selection.

One module at a time proposes a rigid turn in a direction of decreasing local score. The numerical search uses tangent gradients, backtracking and a 160-sweep cap. Acceptance tests only the moving module. For each module use mean plus population variance of mismatch slots with one zero per vertex. In the restricted model, symmetry makes the 24 vertex lists equivalent up to permutation. For alignment the slots are 1 minus the maximum inner product with each other block. Ties use first match, so exact symmetric controls can break ties arbitrarily. For exclusion each vertex gets a slot exp(-k(1 - x dot y)) for every vertex y of every other module. This penalizes close approaches. The free model pools all 24 lists with 24 zeros. The mechanism is a new packing hypothesis using the B1 score form. The existing LCO did not supply this repulsion or the module move set. In particular, descent here is not an R2 veto by all affected modules.

## Restricted search

Each count from 2 through 7 used 32 starts with a shared update schedule per count. Settings were paired on the same starts. At five, nearest alignment gave 0/32 matches. Exclusion gave 32/32 for each of k=4,8,16, with all eight additional five-degree perturbations returning and the exact control making zero moves per setting. The restricted representation already fixes a common right action of H. It is a substantial prior. Before the recorded runs a short exploratory check found the 36-degree separation with the same representation.

| Rigid blocks | Median closest pair angle, k=8 |
|---:|---:|
| 2 | 45.00° |
| 3 | 30.68° |
| 4 | 34.83° |
| 5 | 36.00° |
| 6 | 30.00° |
| 7 | 29.49° |

These are endpoints, not optimality claims. At k=8 all six- and seven-block trials still made moves on the last sweep. Only five supplies 120 vertices. Testing other fixed counts does not demonstrate count selection.

## Free rotations

Both left and right turns are available at each step. At k=8 with dispersion the original batch gave 2/16. Four fresh batches with different schedules gave 3, 3, 2 and 3 out of 16. The combined count is **13/80**. Only 11/64 are new follow-up starts. Reusing the first 16 starts at k=16 or omitting dispersion at k=8 recovered the same two successful indices, 5 and 13. Dispersion was unnecessary for these two cases. The initial batch rerun to 1,000 sweeps gave the same two. These repeats are excluded from the 80.

For each pair of modules take the smallest angle between their vertices. In a 600-cell all ten minima are 36°. After inspecting long-run examples I tested a second pattern, allowing permutation of the five labels. All 67 other main endpoints match it within 0.05° on every pair.

| Pair type | Number | Approximate minimum angle |
|---|---:|---:|
| Within triple | 3 | 32.50° |
| Within pair | 1 | 25.45° |
| Across | 6 | 23.924° |

This post hoc pattern alone does not imply congruence, group closure or equilibrium. All 14 nonsuccesses in the 1,000-sweep repeat still made updates at sweep 1,000. A direct follow-up would perturb both outcomes and examine the local score derivatives along the extra left and right rotation directions. Reproduce with new schedules and test whether overlap avoidance has a separate upstream justification.

## Geometry checks

The diagnostic first compares all 120 sorted inner-product rows with the target spectrum to 1e-4. After moving a vertex to identity by quaternion multiplication, it fits an oriented isometry and permutation to a reference 600-cell, checks all 720 edges, verifies 3 nearest neighbors in each other block for each vertex, and compares all 14,400 nearest-product entries with the reference multiplication table. The worst free match fit residual was below 3e-7 in unit coordinates. The nearest-neighbor action also gives 12 decagons, each traversing all five blocks and encountering antipodes five steps apart. This identifies a discrete Hopf organization after assembly. It does not establish physical spin, motion along the fibers, or the absence of quaternionic structure in the assumptions.

## Reproduce

Run from this directory with Python and NumPy, keeping the previous sibling Butterfly audit and Carbon Phase 4A package available. Each script writes only this directory. The free batch control seed 2081 repeats the first batch; seed 0 in pattern.csv labels its original short run.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B carrier.py
python -B search.py
python -B free.py
python -B batches.py
python -B verify.py
python -B pattern.py
~~~

PLAN.md records the initial conditional search. The free rotations, ablations, extra batches and 3+2 diagnostic are exploratory extensions. See results.csv and states.npz for restricted runs, free.csv and free.npz for the initial free arms, batch*.npz for extensions, certificates.csv for geometry fits and pattern.csv for the ten pair angles per state. verify.py checks gradients by finite differences, rigidity, initial nonmatches, carrier results and geometry. Classification is numerical. Agreement across these checks does not constitute a theorem about general 24-cell packings.
