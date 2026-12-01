# Validated Coordinate Realization and Historical Inputs

The owner-authorized 2026-10-24 maintenance pass produced `120cell_vertices.repaired.txt`. Use this explicit file for coordinate-dependent work; the original `120cell_vertices.txt` remains byte-identical historical input and is not authoritative for graph-ID alignment.

The repair derives a regular 120-cell from the existing SIM15.6 native H4-root construction: nearest-neighbor 600-cell, all 600 tetrahedra, then their face-incidence dual. A graph-isomorphism witness maps every dual vertex to a supplied 120-cell ID and preserves all 1,200 edges exactly. The 597 intact coordinate rows determine a common orthogonal frame and scale; IDs 327, 552 and 578 are severe corruptions. All 600 output rows are regenerated coherently rather than retaining the original table's small rounding inconsistencies. The maximum frame discrepancy on the 597 intact rows is below 0.0001.

The repaired data have 600 unique four-dimensional rows, uniform radius, degree-four nearest-neighbor graph equal to the supplied graph under its original IDs, and 300 antipodal pairs. These are verified numerical coordinates rounded to ten decimals, not symbolic exact values. The graph witness is an exact bijection of discrete edge sets.

`../artifacts/coordinate_repair.json` records hashes, all native roots, the tetrahedron assigned to each source ID, the frame transformation and substantive row corrections. `../tests/test_coordinate_repair.py` verifies the certificate and graph correspondence without a group census or simulation.

The legacy `parse_120cell_adjacency_v2.py` vertex generator is not the correction authority: a bounded diagnostic found nearest-neighbor degrees ranging from two to four. Its phi-weighted graph is a separate historical proposal and must not be substituted for the supplied degree-four adjacency. That generator defect remains unresolved; it has not been patched to force agreement.

The original graph-only results and frozen comparison references remain intact. This repair does not validate physical interpretations, assign a new LCO, or reproduce expensive historical simulations.
