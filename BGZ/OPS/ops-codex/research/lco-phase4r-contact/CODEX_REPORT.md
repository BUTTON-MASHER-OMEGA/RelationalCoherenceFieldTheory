# Phase 4R | Contact, partner recovery and 24-cell formation

## Contact and separation

Each of 32 matched trials starts with a regular 5-cell and a regular 16-cell at independently randomized orientations. Keep internal contacts, add 0, 5 disjoint or all 40 cross-links for 512 integration units, then remove them. The separation restores the supplied memberships. A fourth arm begins with 13 independent points and uses all 40 links. No membership discovery or physical time scale is implied.

| Links | Median internal RMS dot change, 5 / 8 points | Original pairs mutually most opposite within eight at 512 | Original pairs restored after separation | All four restored |
|---|---|---:|---:|---:|
| 0 | 0 / 0 | 128/128 | 128/128 | 32/32 |
| 5 | .147 / .024 | 128/128 | 128/128 | 32/32 |
| 40 | .380 / .363 | 66/128 | 104/128 | 24/32 |

Both exact shapes failed the 1e-4 match while connected in every nonzero-link trial at 512. No original pair then met even the .001 opposite-chord criterion. All groups recovered their respective geometries after separation, including the random controls. The random control restored just 12/128 arbitrary reference pairings at step 1 and 10/128 at step .5. Recovery of shape alone provides little evidence for memory. The eight full-contact trials with exchanges each retained exactly one of four original pairs at both resolutions. This is a final-state count. Partners need not remain mutual throughout the encounter. Contact density and per-point exposure differ between the two groups.

## Assembly at 24 points

| Initial preparation | Regular outcomes / 32 |
|---|---:|
| Three 16-cells | 32 |
| Two 16-cells plus eight independent points | 2 |
| One 16-cell plus sixteen independent points | 0 |
| One 16-cell, three 5-cells, one independent point | 1 |
| Four 5-cells plus four independent points | 2 |
| All independent | 0 |

All regular outcomes converged. One mixed and one independent trial missed tolerance at the primary budget. The independent trial resolved to another shape on extension. The mixed case remained unresolved. Refinement preserved every regular/nonregular match. The one 16-cell arm lost all 128 original strict antipodal pairs. Exact global antipodal symmetry is preserved by this field. Partial pairing has no such guarantee.

Following the two four-simplex-group successes, 128 fresh four-group trials gave zero regular outcomes. No reliable simplex advantage emerged. A matched arm of 128 fresh independent starts gave three regular outcomes, all confirmed at half step. One other independent case remained unresolved even on extension at step 1 and converged to a different shape at half step. The three successes had no strict antipodes initially. The following retrospective times are the first sampled times after which each criterion held through the last sample, on an eight-step grid ending once all three matched.

| Seed / batch index | All 12 eventual pairs mutually most opposite | All 12 within .001 chord of opposite | Full Gram match within 1e-4 |
|---|---:|---:|---:|
| 43100 / 43 | 56 | 520 | 720 |
| 43101 / 62 | 280 | 728 | 920 |
| 43102 / 45 | 48 | 552 | 760 |

This is a selected trace of successes. Threshold order partly reflects different tolerances. Mutual pairing uses only ranks. It remains to test its specificity on failed assemblies.

## Bilinear formulation

Let X hold unit row vectors and G = X X^T. A strict opposite pair satisfies G_ij near -1, since squared norm of the sum is 2+2G_ij. Mutual partners minimize each other's row within the observed group. Neither definition supplies a complex structure. Ordinary complex conjugation is antilinear and fixes the real axis. The antipodal map is linear negation. A real Gram matrix does not by itself select a quantum conjugation.

For adjacency M with no self edges, set W_ij = M_ij exp(8(G_ij - 1)), d_i = 1 + degree_i and u_i = sum_j W_ij / d_i. The local score is u_i + sum_j W_ij^2 / d_i - u_i^2. Write A_ij = 8 W_ij (1 + 2(W_ij - u_i)) / d_i. Tangent projection gives C = A - diag(row sums of A elementwise multiplied by G). The point gradient is C X. For any coefficient matrix U, row normalization divides each row by the square root of the corresponding diagonal of U G U^T. Call this N(U).

    B = N(I - h C(G)/2)
    L = N(I - h C(B G B^T) B)
    G_next = L G L^T

This eliminates coordinates from the midpoint update. Across all 128 contact trials the largest entrywise discrepancy at 32 steps was 9.52e-14 or less. The initial Gram matrix still encodes rank at most four, positive semidefiniteness and unit diagonal. The calculation uses full pair data, including nonedges. This is an equivalent representation, not evidence of dimension selection or a purely adjacency-based implementation.

## Reproduction

Use Python with NumPy and the sibling 4Q package. Run python -B on contact.py, assembly.py, analyze.py, fresh.py, verify.py, confirm.py and paths.py in order. See PLAN.md for the original scope. Fresh trials, Gram replay and successful-path analysis are follow-ups. Contact uses fixed duration, then the 4Q synchronous normalized midpoint relaxation to maximum point field 1e-9 or 16000 integration units. Main runs use steps 1 and .5. Fresh checks refine successes and unresolved cases. The stored CSVs and NPZs retain labeled inputs, snapshots, outcomes and diagnostics.
