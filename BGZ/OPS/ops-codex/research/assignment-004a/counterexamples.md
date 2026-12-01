# OPS-004A explicit counterexamples

All IDs use `geometry.json`; reproducible details are in `link-results.json` and `comparison-results.json`.

1. **“A shared inscribed 24-cell is a native shared 600-cell face.” — Falsified.** Each of the 25 inscribed 24-cells contains zero native edges. Its own 96 edges are recovered from ambient graph distance two. A 600-cell facet is a four-vertex tetrahedron, not a 24-vertex object. The 24 corresponding dual dodecahedral cells are vertex-disjoint, not one dual face.

2. **“A common 24-cell boundary automatically gives a manifold overlay.” — Falsified for C1.** The exact coordinate-swap pair has two components of size 12 in the link graph of a shared vertex: two separate icosahedral links. The local link is not a single 2-sphere. Tagged colored incidence is consistent, but the overlay is not a manifold boundary.

3. **“Identifying one tetrahedron and retaining it once is sufficient face gluing.” — Falsified.** Retaining one shared tetrahedron after merging the boundaries yields four triangles of incidence degree 3. Proper boundary sewing removes the facet interiors from both boundaries; then every triangle has degree 2.

4. **“Antipodal-pair preservation or unchanged Hopf bases certifies incidence.” — Falsified.** In standard C24 swap just vertices 0 and 119 and fix the other 22. This preserves the pair partition and every H_i base label. The 24-cell edge `(0,1)` maps to a nonedge. Its raw dot product changes from 2 to −2.

5. **“Fiber phases may be shifted independently without affecting native relations.” — Falsified for the tested shift.** Shift only the first stored decagon by one step of right multiplication by root 75, fixing the other eleven fibers. All 120 Hopf base labels stay fixed, but native edge `(24,106)` is carried to a nonedge.

6. **“A full H4 operation creates a distinct uncolored 600-cell.” — Falsified.** Flipping two imaginary coordinate signs maps the full vertex set to itself. It is a symmetry control, not a second Euclidean configuration.

7. **“Qhull found some native tetrahedra on the shared-24 hull, so those facets survive.” — Falsified as an exact-facet claim.** The numerical hull triangulation contains 13 native four-vertex tuples. Exact supporting-plane checks on all 600 tetrahedra of enclosure A instead give 384 violated planes and 216 tetrahedra lying in larger flat supporting faces: **zero** are complete tetrahedral facets of the union hull. The 13 tuples are triangulation choices within larger faces.

8. **“The 4D Delaunay interior is a selected exact incidence.” — Falsified as a uniqueness claim.** All native vertices are exactly cospherical. The unperturbed SciPy run yields 580 four-simplices; perturbation seeds 4 and 17 yield 938 and 922 while retaining the same native spherical boundary. These floating outputs are diagnostic and may vary across Qhull versions. The exact degeneracy, rather than any particular count, is decisive.

9. **“Dropping one geometric coordinate gives a faithful projected 120-cell frame.” — Falsified for the declared shadow.** The native 600-cell's 120 vertices map to 75 distinct points; its polar dual's 600 vertices map to 330 points and 20 dual edges collapse. This says nothing about all possible RCMT projections, whose carrier/interface mapping is still missing.
