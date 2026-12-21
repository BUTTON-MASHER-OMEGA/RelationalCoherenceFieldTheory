# Phase 4W | Five established 24-cells in an oscillating neighborhood

The regular 600-cell retained its initial organization best early. None of the five arrangements retained its original geometry over two host periods. A static host produced much the same early deformation. A drop in mismatch can accompany the loss of the original shape.

![Matched entries](entry.png)

## Comparison

The Phase 4V checkpoint is mixed index 23, seed 47047, after 1920000 solver units. We used eight entry phases spaced by 1638 units. Each phase has a different common embedding and port draw. These are matched conditions in one selected network. They are not independent oscillators. All 120 guest points start in a common four-dimensional subspace of the host's 24-component representation. The 4N midpoint representatives at indices 5, 0, 1 give R, T and X. U uses independent orthogonal rotations of the five modules. H uses independent left quaternion multiplication preserving a common right symmetry. Both controls start with five exact 24-cells. No prior relaxation or composite stability was required of these controls.

All guest points interact with each other under the 4V exclusion kernel with positive reciprocal signs. Twenty-five positive reciprocal bridges connect five points per module to the 24 host points, one host point repeated. The host keeps all its mixed signs. Denominators equal degree plus one. This is a dense guest and sparse host. Entering a larger span, changing from rigid to free dynamics, and adding contacts can all matter. The model supplies the contact graph and does not implement spatial translation.

## Short exposure

Exploratory measurements at time 32 after the first planned time 128 already showed substantial distortion. Eight matched settings, step 1. Entries are medians of RMS changes in dot products. Each column uses the same labeled pairs throughout. The isolated comparison is a separate distance, not a subtraction of summary values.

| Start | Within each cell | Between cells | Between cells in isolation | Between cells versus isolated twin | Between cells, rigid |
|---|---:|---:|---:|---:|---:|
| R regular | .0182 | .0231 | .0000 | .0231 | .0072 |
| T 3+2 | .0935 | .0990 | .0933 | .0463 | .0367 |
| X 2+2+1 | .0976 | .0983 | .0879 | .0529 | .0588 |
| U independent | .1397 | .1485 | .1472 | .0539 | .1667 |
| H common right | .0485 | .1508 | .1491 | .0578 | .1509 |

R changed least between cells in all eight settings, including the rigid comparison. Relative to the isolated free twin R changed least in seven, with U winning once. The advantage over T and X narrows after accounting for free relaxation. T and X have no clear ordering in the free experiment. Across conditions R had the lowest initial internal score (.02937), yet at 32 its .02543 exceeded the other medians (.01959 to .02101). Lower score need not mean better shape preservation.

Holding host points fixed at entry gave between-cell medians .0240, .0995, .0991, .1488 and .1516 in table order. The host oscillation is unnecessary for most of the early disturbance here. With just one bridge the R median fell to .00022 at 32 but reached .205 at 128. A single contact can expose a direction outside the starting span.

## Longer exposure

By time 26208, none of the 200 original modules passed even the necessary sorted Gram row test at tolerance 1e-4. Effective dimension of the guest (participation ratio) reached 23.970 to 23.980 and mean internal score was about .00058 for every arm. Median time-sampled bridge weights spanned .000137 to .000144. No strong long-run ordering emerged. We did not search for new partitions of the 120 points.

For the host alone, the full Gram RMS change across the second reference period was about .000004. With guests it ranged from .122 to .164. RMS movement over 64-unit samples on original host links during the second period was 6.34 to 8.84 times the host-alone value. The old recurrence was disrupted. A changed period or transient remains possible. There is no test of permanent destruction here.

The rigid comparison uses projected frame motion. For module matrix A and four orthonormal rows F, coordinates are AF. Project A-transpose times the point gradients divided by six onto the row-orthonormal tangent space and use a polar retraction at midpoint and full step. Each module can select a different four-dimensional span. At 4096 all five arms approached participation ratio 20, the maximum for five rigid four-frames. Median smallest intermodule angles exceeded 89.7 degrees. Within-cell geometry remained intact by construction, while the five subspaces became nearly mutually orthogonal.

## Reproduction

From this folder run Python with -B and the 4V dependencies. Use immerse.py 4 0 1 2 3 4 5 6 7 then immerse.py 2 0. Run rigid.py 0 1 2 3 4 5 6 7 and python -B -c "from rigid import runrigid; runrigid(0,2)". Run short.py, measure.py, compare.py, check.py and plot.py. The pre-outcome plan is PLAN.md. Shorter snapshots, static and one-link comparisons, and rigid release are exploratory follow-ups. The main step was 4. Halving it for setting zero retained the loss of all regular modules and effective dimension near 24. Late labeled states and host activity differ quantitatively, so no precise long-time trajectory claim is warranted. The rigid half-step check reached the same near-20 outcome.
