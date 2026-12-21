# Phase 4Q | Small-cell recovery and assembly

A downstream exploratory pilot. The 5-cell and 16-cell both formed and recovered reliably in their own fixed-size neighborhoods. A 24-cell could form from three independently relaxed eight-point groups, and also from twelve arbitrary opposite pairs. This last control limits the inference about 16-cells as necessary precursors.

| Target | Independent starts | .16 radian kick | .40 radian kick |
|---|---:|---:|---:|
| 5-cell, 5 points | 32/32 | 16/16 | 16/16 |
| 16-cell, 8 points | 32/32 | 16/16 | 16/16 |
| 24-cell, 24 points | 0/32 | 16/16 | 8/16 |

Recovery allows relabeling. The kicks are independent uniform tangent directions per point at fixed angular magnitude. A separate 32 independent 24-point controls also had zero regular 24-cells.

## How the points arrive matters

| Initial conditions for joint relaxation | Regular 24-cell |
|---|---:|
| Three exact independently oriented 16-cells | 32/32 |
| Same starts with independent .04 radian kicks | 28/32 |
| Twelve exact opposite pairs with independent axes | 32/32 |
| Twelve opposite pairs with .04 radian kicks, fresh axes | 22/32 |
| Three groups separately relaxed from random points | 32/32 |

In the staged run all 96 initial eight-point groups reached a 16-cell. We then connected groups in threes and released all 24 points with no internal rigidity or preferential links. In 16/32 trials all three original groups kept their internal dot products within 1e-4. In four trials only one did, and in twelve none did. This is endpoint recovery and does not establish preservation along the path. Initial exact frames retained their complete original groupings in 15/32.

For a full set of antipodal pairs, replacing a point and all its neighbors by their negatives preserves dot products and reverses the tangent field. Synchronous updates therefore preserve exact antipodes. Random opposite pairs give an alternative preparation with substantial built-in symmetry. A 24-cell can be partitioned into three 16-cells by taking the signed coordinate axes, then the half-coordinate sign vectors of even and odd sign parity separately. None of these sets is prescribed in the update. The two noisy preparation arms use different axes and directions, so their difference is exploratory.

## Methods and limits

We adapted the 4E contact law to individual unit vectors in four dimensions, removing rigid modules. Every point sees all others with weights exp(8(dot - 1)) and one zero slot. Its local score is the mean plus population variance. Project its own score gradient into the unit tangent plane. Use a synchronous normalized midpoint step, predicting a normalized half step then subtracting the predicted gradient from the original state times the full step and normalizing. No anchors, geometry labels, group closure tests or shape-based stops enter the update. Stop at maximum point gradient 1e-9 or time 16000. All runs met the gradient threshold. Halving step 1 to .5 changed zero classifications. This is one proposed downstream dynamics, not the full RCF sieve or evidence of intrinsic dimension.

Verify the full Gram matrix to 1e-4 after matching signed axes and, for 24 points, the remaining half-coordinate vectors. For a simplex require all off-diagonal dots near -1/4. Failures are stationary alternatives within tolerance, not annihilations. Counts and contact graphs are imposed. This does not measure relative competition, lifetimes, spontaneous grouping, projectability or a preferred number of points.

Run python -B pilot.py, control.py, staged.py and verify.py in that order with NumPy. Seeds are fixed in each script. NPZ files store final states, residuals and match errors. Verification checks the derivative numerically, unit norms, convergence, accepted row signatures, refinement and retained groupings. Controls and staged trials were added after the initial results.

Next isolate whether antipodal organization can develop without providing groups of eight, using matched random points with local contact schedules and equally dense controls. Track opposite pairs before checking for 16-cell and 24-cell organization.
