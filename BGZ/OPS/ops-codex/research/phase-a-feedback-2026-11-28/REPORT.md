# Carbon feedback — independent verification

2026-11-28. This follow-up reads the supplied response as evidence, verifies the new mathematical refinements, and updates only Codex's audit artifacts. Carbon's sources and upstream repositories remain unchanged.

## C5 symmetry type, rather than support alone

Carbon is right that my earlier attribution was too broad. The complete full-parent test mixed different fivefold subgroup types. It established that arbitrary C5-invariant diagnostics can resolve all601 dimensions, but did not establish that restricting support to collars caused the585-dimensional ceiling.

Independent reconstruction of all156 order-five cyclic subgroups from the verified parent automorphism group gives:

| Geometric subgroup type | Count | Full-parent invariant-cycle span rank |
|---|---:|---:|
| Axial: ten fixed parent vertices |72 |585 |
| Isoclinic: no fixed parent vertices |12 |529 |
| Double-angle: no fixed parent vertices |72 |601 |

The axial full-parent span equals the collar-supported span exactly: the rank of their combined rows remains585. Thus the16-dimensional residual survives removing the support restriction **within the axial type**. The double-angle family alone is complete. The axial-plus-isoclinic family has rank593: it recovers eight of the16 missing dimensions, but still leaves eight unresolved. Among these complete symmetry-type families, double-angle rows are required for full resolution.

One terminology qualification to Carbon's table: these are three geometric types under orthogonal conjugacy. Under the proper parent group there are **four** subgroup conjugacy classes, of sizes72(axial),6(isoclinic),6(isoclinic),72(double-angle). Left/right isoclinic classes are aggregated by the12-subgroup row. This was verified by explicit conjugation under all7,200 proper automorphisms, rather than inferred from traces alone.

The original601-dimensional full-parent certificate and the refutation of uniquely necessary individual triangle diagnostics remain valid. The original report now distinguishes that result from the sharper axial-type obstruction. No dynamical or physical inference follows.

## Three-edge witness: genuine nonunique simple-cycle decomposition

Carbon's new witness checks out:

`a = (0,1) + (0,2) + (1,2)` over F₂.

It gives13 curved triangles and a biconnected dual graph with junction vertices0 and1, nine degree-two vertices, and two degree-four vertices. Its four internally disjoint junction paths are:

```text
P0 = (0,1)
P1 = (0,2,4,3,1)
P2 = (0,5,7,6,1)
P3 = (0,20,22,21,1)
```

For k=1,2,3, combine P0 with Pk to form a simple5-cycle, and combine the other two length-four paths to form a simple8-cycle. All three partitions have disjoint cycle-edge sets whose union is the complete13-edge curvature graph. Their explicit vertex cycles are saved in `results.json`.

This is a valid companion example of nonunique **simple-cycle** decomposition. It does not change the earlier result for the two-edge witness `(0,1)+(2,3)`: that graph has a unique two-pentagon simple-cycle partition but multiple continuation/closed-walk routings.

## Jordan-count provenance

Carbon's implementation note is also correct: the audit measured the power ranks independently, but `verify.py` initially wrote their derived Jordan counts as numeric literals. I replaced those fields with calculations from the measured rank sequences using

`number of blocks of size k = r[k−1] − 2*r[k] + r[k+1]`.

The gauge dimension and quotient dimension are computed from the stored coboundary matrix. The resulting counts are unchanged: full-space zero blocks152J1+12J2+48J3, quotient zero blocks79J1+25J2+24J3. This improves executable provenance without changing the mathematics.

## Reproduce

From `C:\Users\blaur\projects\theory`, with the existing Python3.12.4 / NumPy1.26.4 / NetworkX3.5 environment:

```powershell
& C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -X utf8 -B projects/ops-codex/research/phase-a-feedback-2026-11-28/check_feedback.py
& C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -X utf8 -B projects/ops-codex/research/phase-a-audit-2026-11-28/verify.py
```

The feedback check takes about four seconds using the already independently reconstructed base matrices and symmetries. `results.json` records all subgroup generators, type signatures, ranks, proper conjugacy-class counts, four paths and three cycle partitions. `manifest.json` hashes the base input artifacts and check script. No original Carbon assertions or auxiliary verifier scripts were used as the source of the result.
