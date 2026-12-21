# Composite pilot design

After observing the carrier comparison and before running the packing search, separate two questions.

1. Does balanced 2T resist the same added half step as 2I? Use 12 paired undriven schedules, Phase 4A Butterfly.
2. Conditional on rigid modules, can free relative orientations reproduce the target geometry? Use n=2..7 modules qH for unit quaternion q and standard binary tetrahedral H, with complete module contact graph. This is a restricted orientation family and shared reference frame. No intermodule edges chosen from target geometry. Use independent normalized Gaussian starts, 32 matched trials per n. Also perturb or supply the known five-block solution as positive controls. No seeding in search.

Test two proposed local costs, neither specified by the upstream contracts. B1 over nearest matched mismatches per neighboring module tests alignment. B1 over all intermodule point overlaps exp(-k(1-dot)) tests a soft exclusion hypothesis, k=4,8,16. Both include an empty zero slot. Only the moving module tests a decrease, using tangent-gradient proposals and backtracking. No target-aware stop. Report other counts by separation and multiplicity. Detect 600-cell candidates by complete sorted dot products per point within 1e-4, independently check multiplication closure after translating to identity, the 12-neighbor graph and decagonal orbits on candidates. Report approximate results separately from exact geometry. No claim of physical symmetry selection.
