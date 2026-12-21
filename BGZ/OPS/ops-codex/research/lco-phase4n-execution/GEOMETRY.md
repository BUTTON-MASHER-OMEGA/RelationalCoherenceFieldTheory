# What the shared rotation and the residual mean

## A common set of right rotations is preserved in exact arithmetic

Write P_i for the unordered 24 points of module i. Suppose one binary tetrahedral group H acts on every module from the right, so P_i h = P_i for each h in H. Consider the unanchored contact score when only i rotates through exp(tX) on the right. Invariance of dot products under a common right rotation and invariance of the neighbor sets under H imply

    S_i(P_i exp(tX)) = S_i(P_i exp(t Ad_h X))

for every h in H, with neighbors fixed. Thus the right gradient must be fixed under the adjoint action of H. The rotations about independent axes in this group have no common nonzero fixed vector in the three-dimensional tangent space. The right gradient vanishes. Left multiplication commutes with the right action and preserves the common subgroup. The same argument works with hands exchanged. It applies step by step to the unanchored gradient policies in exact arithmetic. Arbitrary finite candidate turns need not have that property.

Consequently group inheritance is partly built into the math once exact common alignment occurs. The right subgroup does not specify the five relative left orientations or prove that the regular shell must form. Observed T and X representatives lack the full shared set. Perturbing the common starts, testing unaligned starts and tracking the whole 120-point shell are more informative than subgroup preservation alone.

## The summed local field need not vanish along a common rotation

For a regular undirected contact graph without anchors, let mu_i and q_i denote the first and second raw contact moments with identical denominators. Then S_i = mu_i + q_i − mu_i². Write d_i for the derivative from rotating module i while holding all neighbors fixed. For each pair a simultaneous equal rotation of both ends leaves all dot products unchanged. The two endpoint contributions therefore cancel when summing d_i mu_i and when summing d_i q_i. The full local field satisfies

    sum_i d_i S_i = −2 sum_i mu_i d_i mu_i.

That right side need not vanish. In the true derivative of the summed score, neighbor-score derivatives would appear too. The optimizer uses the moving module's own derivative. Nothing in this identity implies that the total score changes along a common rotation.

At the Euler endpoints of all 30 T cases in the five-module batch (including repeated and related starts), every module's six-vector agreed with the mean to better than 6e−17. The common norm was about 2.96217e−7. Setting dispersion to zero for a single evaluation on those same states reduced the mean norm below 7e−18. This diagnoses the common component specifically. It does not show that dropping dispersion preserves the shape. Another 64 Euler steps at step 2 changed individual coordinates by about 3.7e−5 while all Gram entries changed by less than 1.4e−14. The R representatives were stationary to roundoff. This is collective motion in the chosen representation. An isolated relational measurement of internal dot products cannot see it.

## Local stability check

For one representative of each observed geometry, differentiate a synchronous update in the frame obtained by undoing the common rotation of the unperturbed shape. Use pairs of opposite tangent perturbations of 1e−5, repeat at 5e−6, then project out the six common generators. The 24 remaining independent infinitesimal directions refer to a fixed five-module graph and rigid modules. Check leakage from common to relative directions and evaluate both spectral radius and largest singular value of the reduced update. The latter below one means contraction in the chosen infinitesimal Euclidean tangent norm. The results are local numerical evidence. The 12 finite perturbations of X are separate checks.

The congruence certificate uses the first four orthonormal points of one module in the new endpoint. Enumerate ordered orthonormal frames inside every target module, construct the corresponding O(4) map, and retain only verified bijections of all 120 points mapping complete modules to complete modules. Reflections and permutations are allowed. Read match909.npz as source.reshape(120,4) @ R versus target.reshape(120,4)[permutation]. The incidence signatures and polar-dual counts provide additional checks.
