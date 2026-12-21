# Phase 4H | Space filling by the 3+2 polar dual

The 14 saved 3+2 geometries fail two necessary local tests for a locally finite, gap-free and overlap-free tiling of flat space. The two regular references fail too. The tests allow arbitrary rotations, reflections and non-face-to-face contacts. Numerical results concern the stored endpoints. They do not rule out deformation, additional shapes, or other realizations of the incidence pattern.

## Whole duals in four dimensions

Cut perpendicular to a generic point on a polygonal ridge. Incident tiles contribute wedges summing to 360 degrees. A facet interior contributes 180 degrees. Lower-dimensional contacts can be avoided by picking the point generically. For the polar defined by p_i dot x <= 1 with unit normals, the interior angle between facets i,j is arccos(−p_i dot p_j).

Of 768 ridges per 3+2 sample, 24 quadrilaterals measure 120 degrees to numerical precision. All other angles exceed 123 degrees. Two proper wedges leave a gap, and three including any wide wedge exceed 360 degrees. A straight angle cannot help. The 24 heptagons are all near 144.17 degrees. The regular reference has 720 ridges near 144 degrees. Angle closure at the 24 quadrilaterals alone does not demonstrate a realizable assembly.

## Rigid 3D boundary cells

For each cell i, project adjacent facet normals into the hyperplane perpendicular to p_i and normalize. For every incident triple i,j,k compute the interior angle from the projected normals j,k. The smallest angle among 3+2 cells is about 59.478 degrees. Test large edges for which at most three additional wedges fit. Allow repetitions, straight wedges and any of the 1,680 cells from the 14 samples as neighbors, even where faces would be incompatible.

Group successive angles separated by at most 0.002 degrees into closed intervals covering the input set, deliberately expanding the possibilities. Compare the required remainder to all one-, two- and three-interval sums. For each cell take the largest certified gap among its tested edges. Every cell has an obstruction exceeding 0.0035 degrees even in the pooled test. Results are numerical, not a symbolic proof for an ideal limiting geometry. The margins bound local closure errors, not the minimum strain to deform a tiling.

## Bounded 3D projection

For each sample use the eye 1.04 p_0 beyond exactly the first facet and project centrally onto that facet. Convexity gives a unique far boundary intersection for each ray through the interior. Thus the other 119 projected cells partition the selected facet. Verify containment, positive volumes and total volume agreement to relative error below 2e−15. This Schlegel construction changes shapes and selects an outer cell. It does not show how to repeat the volume or satisfy an RCMT projection contract.

Run python -B audit.py from this directory with NumPy and SciPy. Standard output gives results.csv. Pooled margins follow sample order excluding regular indices 5 and 13, then vertex index 0–119. The per-sample margin column is capped at ten degrees.
