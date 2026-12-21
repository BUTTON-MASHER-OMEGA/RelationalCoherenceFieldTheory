# Phase 4S | Removing the four-dimensional ceiling

The previous 24-cell result depends on the allowed directions. With unrestricted positive definite starts and complete contact, the same local exclusion rule approached a regular simplex at every tested size. With the 24-cell edge graph supplied, the points instead clustered into three nearly coincident groups of eight. There is no evidence here for intrinsic four-dimensional selection.

## Main experiment

Use the 4R Gram midpoint rule directly, without coordinate factors, truncation or a target-aware stop. At each size start 12 times with identity plus a random symmetric zero-diagonal perturbation of operator norm .8, 12 times with a normalized square Gaussian Gram matrix and once with identity. All starts were positive definite. Identity is a symmetry control. Each step symmetrizes roundoff. Maximum absolute continuous Gram derivative below 1e-11 is the stopping test, with solver horizon 24000. Times are numerical. The table uses step 2.

| Points | Regular simplex matches | Numerical rank | Off-diagonal limit |
|---|---:|---:|---:|
| 5 | 25/25 | 4 | -1/4 |
| 8 | 25/25 | 7 | -1/7 |
| 13 | 25/25 | 12 | -1/12 |
| 24 | 25/25 | 23 | -1/23 |

All 100 passed the speed test and had maximum Gram error below 1.4e-8. At coarse step 4 one eight-point trial (index 13) failed and oscillatory or unstable behavior is possible. Step 1 reproduced all 25 eight-point results and three checks per other size. The regular simplex has G = (n I - 11^T)/(n-1). Nonnegativity of the squared sum bounds the mean off-diagonal entry below by -1/(n-1). The simplex attains this bound with all entries equal, and thus minimizes the largest dot product. This explains its compatibility with exclusion. It is not a convergence proof for the individual local updates.

The rank of L G L^T cannot exceed the rank of G. An invertible L preserves exact rank at finite steps. Numerical rank counts eigenvalues above one millionth of the largest. Effective dimension here means participation ratio (tr G)^2 / tr(G^2), a continuous measure of spectral concentration. Neither is a claim about physical dimensions. The model still supplies a real positive semidefinite inner product, unit diagonal, contact graph and local score. With n points the maximal possible rank is n. Full Gram propagation keeps nonedge correlations too.

## Is four-dimensional stability inherited?

In six fixed-factor controls per starting rank 3, 4, 5, 8, 12, 16 and 23, numerical ranks remained at the supplied values. Respectively 6, 6, 1, 0, 6, 0 and 6 passed the stricter coordinate speed test of 1e-9 by time 24000. These are snapshots where unresolved. Rank four alone need not imply a regular 24-cell.

Mix the regular 24-cell Gram with a fraction 1e-3, 1e-6 or 1e-9 of identity or one of four random positive definite matrices. All 15 approached the rank-23 simplex at steps 2 and 4 within the shape tolerance. Extending the step-2 runs by up to 16000 brought all below the speed threshold. These perturbations supply the new directions explicitly. The exact 24-cell remains stationary.

Independent stability check using one extra coordinate. At an equilibrium X the real point field is -C(G)X, where C is the 4R tangent coefficient. Add a column epsilon z and normalize rows. Gram entries change only at second order. The first-order equation is therefore dz/dt = -C(G)z. At these regular figures C is symmetric. Four zero directions mix existing coordinates with the extra one. Excluding those rotations, a negative eigenvalue gives a growing perturbation.

| Shape | Growing | Decaying | Largest step-1 midpoint amplitude factor |
|---|---:|---:|---:|
| 5-cell | 0 | 1 | 0.999637 |
| 16-cell | 3 | 1 | 1.000671 |
| 24-cell | 19 | 1 | 1.050581 |

Direct perturbations of amplitude 1e-5 agreed with the linear midpoint factors 1 - lambda + lambda^2/2 within 1e-9. These counts refer to one added coordinate and complete contact. The 5-cell is already a regular simplex.

## Same number of neighbors, different organization

The initial 25 degree-eight random-graph runs had participation ratios 6.49 to 8.26 at time 24000 and were still evolving. A follow-up matched the first eight direct starts across three graph families. Random graphs vary by trial. The other graphs are fixed. Median participation ratios follow.

| Eight neighbors per point | Time 24000 | Time 408000 |
|---|---:|---:|
| Random regular | 7.573 | 5.235 |
| 24-cell adjacency | 3.909 | 2.00019 |
| Connected bipartite | 2.814 | 1.240 |

The random and bipartite observations are finite-time results. For late stages we increased the step after the field slowed. Matched schedules 2 then 32 and 1 then 16 differed by less than 0.000003 in participation ratio. Extending the 24-cell adjacency runs by up to 512000 with steps 64 and 32 gave convergence in all eight. Their matrices matched a rank-two target to within 4.58e-7 entrywise.

The target has dot product +1 within each of the three eight-point blocks and -1/2 between blocks. These blocks are precisely the three 16-cell vertex sets in the supplied reference graph. There are no contacts within each block. Exclusion can therefore put all eight members on top of each other without direct cost. Every edge crosses blocks. A triangle forces at least one of its three dot products to be at least -1/2, and the three-group arrangement attains this on every edge. This is a graph-coloring explanation. It does not imply that a 24-cell physically projects to a triangle. The adjacency came from the reference, while no point positions were seeded.

## Reproduction

Use the 4R Python environment with NumPy and NetworkX and keep sibling 4Q and 4R packages in place. Run python -B on experiment.py, controls.py, refine.py, wire.py, native.py and audit.py in that order. See PLAN.md for the original scope. The matched wiring study, extensions, transverse stability checks and step-1 checks were follow-ups. summary.csv includes Gram runs with stage-local times. Factor controls are in rank files. Sampled minimum eigenvalue was above -3e-14 and diagonal error below 3e-15. No clipping was applied.

A useful next test is whether the existing event machinery changes contacts when non-neighbors become almost identical. Probe this against matched fixed graphs before introducing any rank penalty or dimensional preference.
