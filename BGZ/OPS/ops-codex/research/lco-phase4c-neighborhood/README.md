# Phase 4C | Shared rotations across 24 rigid modules

A one-thread exploratory run of 24 rigid 24-cells (576 unit quaternions). Four starts were paired across four graphs. The columns below hold the initial orientations and the module update order fixed. The random graph also varies across seeds. The entries are the common right-multiplication subgroup at 480 sweeps, using a unit quaternion chord tolerance of 1e-4.

| Contact graph | 610 | 611 | 612 | 613 |
|---|---|---|---|---|
| Ring, two on either side | C4 | C2 | C2 | C2 |
| Ring, four on either side | 2T | C2 | C2 | C2 |
| Random regular, eight neighbors | C6 | C2 | 2T | C6 |
| Complete, 23 neighbors | C2 | C2 | C2 | C2 |

C2 is the built-in identity and antipodal pair. No start shared more. A common C4 allows 144 square orbits. A common C6 allows 96 hexagonal orbits. A common binary tetrahedral group 2T allows either partition. In both 2T cases all 24 modules are cosets of a single subgroup, although their union need not be a group. Each orbit stays in its own block. The free left/right initialization supplied the individual groups but did not align them. All observed extra rotations were right-handed in the code convention. Conjugating the whole system would exchange hands.

## Protocol and limits

Each block is q H r as in Phase 4B. q and r start as independently normalized Gaussian quaternions. Graph links define contact only. There is no spatial placement of centers. Reuse the Phase 4B overlap cost at k=8 with dispersion and the empty slot, one block at a time with full SO(4) rotation proposals, accepting a decrease at the moving block alone. No direct coupling between graph nonneighbors. Rigidity, contacts and the overlap penalty are assumed. These runs do not simulate constituent formation, an upstream R2 veto, or physical field dynamics.

The pilot ran 120 sweeps and was repeated through 480 with identical prefixes. All 16 runs still accepted some moves at the cap. There are 16 distinct trajectories, not 32 independent samples. The four starts per graph cannot establish graph preferences. All four graph variants took under 5 seconds per 480-sweep simulation on this machine. Thread limits apply inside the launched processes.

## Checks

For each block P and anchor x in P, P times inverse x gives its left stabilizer and inverse x times P gives its right stabilizer. Intersect these sets numerically. At 0, 120 and 480 also screen both hands for multipliers taking the first point to any of the 576, then check bijections on the entire set, permitting block exchanges. No additional exchanges occurred. General two-sided rotations were not classified.

The five nontrivial groups were present at 120, 240 and 480. The maximum nearest-generator drift from 120 to 480 was below 0.000011 degrees. Final shared-transform residuals were below 2e-14. The test checks closure, angle multiplicities, rigidity and distinct vertices. This is evidence of orientation agreement over the measured window, not proof of asymptotic stability.

At sweeps 0, 20, 60, 120, 240 and 480, screen all 42,504 five-block subsets per run by pruning on pair minima. No subset matched all ten 36-degree minima or the Phase 4B 3+2 minima (32.50, 25.45, 23.924 degrees), within 0.05 degrees. This only rules out those tight signatures in those snapshots. Sparse graphs may lack the coupling needed for isolated five-block structures.

## Files and reproduction

Run from this directory with the sibling Phase 4B package, NumPy and NetworkX available. The first command recreates the 120-sweep prefixes. The second repeats them to 480. The diagnostics write summary.csv and groups.csv. Each NPZ stores the graph, orientation snapshots, and per-sweep accepted count and largest tangent step. These commands replace the corresponding generated files.

~~~powershell
python -B pilot.py
python -B -c "from pilot import run; [run(g,s,480) for s in range(610,614) for g in ['ring4','random8','ring2','complete']]"
python -B analyze.py
python -B verify.py
~~~
