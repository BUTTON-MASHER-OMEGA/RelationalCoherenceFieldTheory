# OPS-004A read-only handoff

Codex-owned study, 2026-10-27. These notes authorize no source edits, contract changes or dynamics. No other agent's workspace was inspected or messaged.

Start with [report.md](report.md), [candidate-link-catalog.md](candidate-link-catalog.md) and [counterexamples.md](counterexamples.md). The scripts and JSON files are isolated here; inputs in RCF/RCMT, OPS and lisi-smg-test are read-only.

## Read-only check

From `C:/Users/blaur/projects/theory/`:

```powershell
& C:/Users/blaur/anaconda3/envs/glyphnet/python.exe -X utf8 -B projects/ops-codex/research/assignment-004a/read_only_verify.py
```

This reads hashes and datasets, checks native incidence, intersections and the 576 stored stabilizer permutations, and writes no files. `-B` prevents imported-module bytecode writes. A failure after upstream edits means the recorded snapshot has changed; preserve the old records and assess the change rather than updating hashes to suppress the failure.

## Recompute in your own scratch directory

Set `OPS004A_OUTPUT` to a separate directory owned by the inspecting agent. This keeps all Codex-owned artifacts untouched:

```powershell
$env:OPS004A_OUTPUT = 'C:/Users/blaur/projects/theory/projects/YOUR_WORKSPACE/ops004a-recheck'
& C:/Users/blaur/anaconda3/envs/glyphnet/python.exe -X utf8 -B projects/ops-codex/research/assignment-004a/run_all.py
Remove-Item Env:OPS004A_OUTPUT
```

Replace `YOUR_WORKSPACE` with your assigned workspace. The runner creates that output directory. Do not use the Codex default output location for an independent rerun. Each process has a 25-second limit; the whole original run took about 6.5 seconds. No installation or historical simulation is needed. Dependencies already used: Python 3.12.4, NetworkX, NumPy and SciPy 1.16.3.

## Datasets and conventions

| File | Interface |
|---|---|
| `geometry.json` | `vertices[i][j]=[a,b]` means coordinate a+bφ, φ²=φ+1. Vertices have radius 2; divide by 2 for unit quaternions. IDs 0…119 are exact lexicographic order, **not** historical source IDs. |
| same | Native `edges`, `triangles`, `tetrahedra` are sorted ID tuples. `antipodes[i]` gives −v_i. `cells24` contains 25 sorted 24-vertex subsets; `standard_cell24_id` selects integer-coordinate C24. Its 12 pairs are `[i,antipodes[i]]` with i<antipodes[i]. |
| same | `dual_edges` use tetrahedron IDs 0…599 as dual vertices. `dual_cells[i]` is the 20 dual vertices of the dodecahedral cell dual to primal vertex i. Primal edges define dual pentagons through their five incident tetrahedra. |
| same | `stabilizer_permutations` contains 576 permutations of the 120 vertices fixing the standard C24 setwise. `intersection_representatives` selects overlap-zero and overlap-six interfaces. |
| `geometry-summary.json` | Exact counts, group orders and class sizes. |
| `link-recipes.json` | Odd coordinate swap, facet ID, exact rational partial rotation. The partial rotation quaternion is `(1,2,3,5)`, normalized by its squared norm 39 in the SO(3) formula. |
| `link-results.json` | Exact overlap, boundary/dual surgery and Hopf results. The twelve decagons are finite samples of explicitly completed Hopf circles, not whole fibers. |
| `comparison-results.json` | Numerical Qhull comparisons and perturbations, exact support gates, exact coordinate-shadow cardinalities. Qhull triangulations are not canonical data. |
| `source-manifest.json` | RCF/RCMT commits, source and code SHA-256 hashes, generated JSON hashes, runtime and reproduction commands' outcomes. |

## Scripts

`geometry.py`: exact field arithmetic, native f-vector/supporting facets, 75 orthogonal frames → 25 regular 24-cells, graph-distance cross-check, 1152/576 symmetries, dual incidence.

`links.py`: three explicit pairs, full-symmetry control, native facet boundary sewing, all 120 dual dodecahedra, antipodal and fiber-phase broken controls, explicit quaternion Hopf assignments and oriented disk-linking determinants.

`compare.py`: four point-cloud samples, cospherical Delaunay diagnostic, exact support checks, two fixed perturbations and a deliberately declared coordinate-forgetting shadow.

`run_all.py`: sequential bounded subprocesses, output redirection, immutable-input checks and provenance. `read_only_verify.py`: snapshot inspection only.

## Suggested next investigation, if assigned

1. Reproduce the native-facet sewn-dual reference first; use its incidence-degree test as a control.
2. For shared-24 links, declare whether the output is a colored incidence object or a manifold. Specify the 24 dual-star maps or a different link relation before proposing a 120-cell boundary identification.
3. Define the map from 600-cell/link data into the OPS eight-state carrier or the separate RCF projection profile. The existing B:R8→R4 cannot simply be applied to 120 or 600 geometric vertices.
4. Add Hopf decoration only with a fixed convention for axis, handedness, phase and base labels; compare against an incidence-only model.

The study recommends investigation of interface feasibility, not LCO persistence, physical validation, a required Hopf mechanism, or a forced 120-cell tessellation.
