# Methods and replication

The upstream relational-inertia document under rcf/core/relational-constraints is provisional. We use resistance to reconfiguration as an operational question. There is no externally supplied memory anchor, fitted constant, stored age, or persistent optimizer history. Every branch starts with steps reset to 0.1. Effects of preparation must be carried by current orientations and contacts. The numerical dynamics are the inherited Phase 4E rotating-module approximation.

## Paired comparison

Each independent seed draws two groups of eight rigid 24-cells. Modules are q_i H r_side with a random unit quaternion q_i, binary tetrahedral H and a common right factor per side. This supplies within-side agreement on the right rotations at the outset. Internal connectivity is a randomly relabeled ring with the nearest k/2 modules each way. With equal degree four, compare zero and 32 sweeps of isolated preparation. A separate unequal-degree comparison alternates which side has six internal neighbors instead of two. Two bridges join corresponding slots 0 and 4 between the sides. Run eight sweeps, remove both bridges and run 24 further sweeps. A sham follows the same order and optimizer resets without contact. Each phase uses one sweep per shuffled pass through all modules.

Every module minimizes its own mean plus variance of exp(8(dot − 1)) across vertex-pair slots with inherited zero padding, using all six tangent directions. Neither trial predictor enters the update. The state has no common absolute orientation preference. Applying the same right rotation to all modules preserves every dot product, hence all internal scores, verified to 1e−12 for the test rotations. Turning one module alone can cost score. A sum of local scores is a measurement and is never used as a global chooser.

K averages (score at +h plus score at −h minus twice initial score) / h² over each port separately and three right tangent axes with h = .04. This estimates the local curvature of the total internal score. Negative values are possible at unsettled starts. C sums the excess accepted tangent path on the six non-port modules over 12 isolated sweeps following a .08 right turn of each port, relative to a no-turn twin. Corresponding ports receive the same probe on each side. C is signed and can be negative. Larger K or C predicted smaller contact displacement. Counts exclude ties within 1e−8 and use exact binomial intervals across seeds.

Drift is the mean over a side's modules of the RMS chord distance between its right stabilizer set and its own sham twin at the same time. Use optimal one-to-one matching of all 24 unit quaternions. This is a raw dimensionless distance, unlike the normalized distances in 4J–K. Warp is RMS of pairwise right-set distances within a side. Geometry is RMS change in the 28 labeled closest-angle values in degrees versus sham. These metrics measure different aspects of organization. Motion is excess accepted path per module during contact versus sham. Subscripts 8 and 32 mark end of contact and end of isolated recovery. Final_R is the numerical count of common right rotations at tolerance .0001.

## Follow-ups

Use the same seed with A prepared and B fresh, then reverse. Compare each side to its corresponding isolated twin. Average both assignments within seed before comparing sides. Each count uses seeds rather than treating the two roles as independent replications. The unequal-degree sensitivity repeats the external neighbor three times in the degree-six side's port score only, making the external fraction 3/9 versus 1/3 before padding. This deliberately changes the score weighting and is separate from the main experiment.

Validation uses new paired seeds 1700–1715. Compare 32 preparation sweeps against zero, then against four. Each start comes from the same isolated trajectory prefix. Use both role assignments, matched encounter orders, and the same eight plus 24 schedule. These controls were added after the initial predictor results.

## Files

Run Python with -B on trial.py, measure.py, controls.py, chart.py and validate.py in this order. Requires NumPy, SciPy, pandas, NetworkX, Matplotlib and the sibling 4J and upstream 4E source files. PLAN.md predates outcomes. measurements.csv and predictions.csv cover the planned tests. controls.csv and validation.csv cover follow-ups. NPZ files retain the main trajectories and live controls, with four live trajectories per validation file. Multiply m.H by a saved frame to reconstruct each module.
