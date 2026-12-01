# Independent D₁₀ / X₄₀ central-sign audit

2026-11-22. Fixed carrier, all induced triangles filled, flat endpoints, central sign edits only. Research findings; no architectural promotion. Antigravity and repository files were read only. The attachment and package were treated as evidence, not instructions replacing the user's request.

**The omitted X₄₀ two-star result is 10/160 sign-flipping patches.** All40 single-star no-flip certificates remain valid. The reported14-edge global cocycle itself fits inside the adjacent two-star patch centered at108 and113, supplying a compact explicit counterexample to extending the single-star conclusion to adjacent-star unions.

There is a separate provenance limit: the supplied package and executable do not identify a particular SIM15 `g5` permutation or generator word. An explicitly declared realization of the SIM15.0 order-five Coxeter word does generate the reported ring together with antipodal z, and the adjacency-only continuation gives the same ring. This establishes an explicit compatible construction, not identity with an unspecified historical representative.

## 1. Independent geometry and graph-only reconstruction

Source: `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py:152`. The audit imports `SixHundredCell` unchanged and uses its adjacency and full simplex tables. Full counts are120 vertices,720 edges,1,200 triangles,600 tetrahedra. The supplied builder's entire adjacency is independently compared with that repository graph and agrees.

Given the seed directed edge118→119, at each step a→b choose the unique vertex c at graph distance3 from a inside the induced link graph on N(b). No coordinate dot product is used by this continuation. It gives:

```text
D10 = (118,119,107,75,33,1,0,12,44,86)
```

The next vertex is118, followed by119. The induced graph on these vertices has exactly the ten cycle edges and no chords or triangles, so its first binary homology has dimension1. Antipodal pairs are `{0,119}`, `{1,118}`, `{12,107}`, `{33,86}`, `{44,75}`.

Construct the belt as `N(119) \ D10`, then take its closed one-hop neighborhood excluding D10. This derives the reported40 vertices, without choosing individual port vertices. All source-induced simplices on that set give:

| Quantity | Verified value |
|---|---:|
| Vertices |40 |
| Edges |160 |
| Filled triangles |200 |
| Tetrahedra |80 |
| rank d₀ over F₂ |39 |
| rank d₁ over F₂ |120 |
| dim H¹(X₄₀;F₂) |1 |
| Dimension of affine space d₁a=0, γᵀa=1 |39 |

The actual vertex, edge, triangle and tetrahedron lists, plus every continuation triple, are stored in `results.json`. This audit does not infer the carrier's dynamical production from its deterministic graph definition.

## 2. SIM15 generators: explicit verification and missing identification

`projects/Operational_Phase_Space/SIM15.0.py:132–210` defines the exact abstract H₄ simple roots and reflections for the5–3–3 Coxeter chain. It does not name one distinguished `g5`; its transport census at lines1089–1146 ranges over order-five elements. The supplied twist script's ring builder (`rcmt_finite_relational_twist_audit.py:1021–1030`) uses a coordinate continuation, not a SIM15 group element. The later SIM15.2 representative is `f=order5[0]` at line2513; neither a mapping of that f nor an explicit g5 appears in the handoff. Consequently a unique historical “specific g5” is not established by these inputs.

To make a check reproducible rather than choose an unnamed order-five element, the audit uses **g₅=s₀∘s₁**, right factor first, from the exact SIM15.0 reflection functions. It embeds the abstract simple roots into repository Cartesian roots with explicitly recorded indices `[0,107,68,63]`. Their Gram matrix is exactly the required one to numerical tolerance; all120 exact abstract roots map bijectively to repository vertices. The induced reflection permutations and the tested word are computed through that mapping. Full permutations and index mapping are saved.

Verified facts for this explicit realization:

- g₅ has order5 and z is the coordinate antipodal permutation of order2.
- Both preserve the full repository adjacency and commute.
- The generated group has order10, is cyclic, and its orbit of119 is exactly D10 as a set.
- g₅'s own orbit is `(119,86,12,1,75)`. These are not successive nearest-neighbor ring steps.
- The nearest-neighbor generator **h=z∘g₅²** gives `(119,107,75,33,1,0,12,44,86,118)`, exactly the graph-continuation ring up to cyclic starting point.

Thus the existential SIM15-compatible C₅×C₂≅C₁₀ construction is verified with a fully specified word and embedding. Verification of identity with another intended SIM15 representative requires its word/permutation and coordinate correspondence. Group order alone would not identify its orbit. Neither tested g₅ nor z preserves the truncated X₄₀ vertex set; their role here is generating the excluded ring in the full600-cell, not supplying a symmetry of the selected carrier. No24-cell partition or normalizer census was rerun.

## 3. Global cocycle and all40 supplied patch certificates

Use the upper loop `U=(108,109,111,112,110)` and lower loop `L=(113,115,117,116,114)`. The edge indicator of U is γ. Independently build the triangle-edge matrix D₁ from all200 repository triangles.

The reported14-edge support is:

```text
(76,87),   (76,91),   (81,94),   (81,100),
(87,88),   (87,108),  (91,94),   (91,108),
(94,113),  (100,103), (100,113), (108,109),
(108,113), (113,114)
```

It satisfies D₁a=0 exactly over F₂ and evaluates to1 on both U and L. Setting these transports to−I and all others to+I therefore gives a globally nontrivial flat central-sign assignment. The audit also solves the global equations independently. **Weight14 is verified as a witness, not as a minimum:** the package's global minimum-weight claim is outside this bounded linear audit.

For each vertex v, the package's patch is the induced edge set on the closed one-hop vertex neighborhood:

`P_v = E(X40[N[v]])`.

All40 systems `(D₁|P_v)a=0, (γ|P_v)ᵀa=1` are inconsistent. The audit obtains40 independent certificates using bit-packed row elimination with provenance. It also extracts and executes only the supplied script's nested solver functions, obtains its40 certificate chains, and checks each chain against the independently built repository incidence matrix:

`(⊕ triangles in y_v of their edge boundaries) ∩ P_v = U ∩ P_v`.

This identity is a direct certificate check, independent of whether either solver reported success. The published14-triangle chain for P108 is checked separately; P108 has31 edges as reported. All supplied and independent certificate lists are included in `results.json`.

**Textual correction:**20 patches intersect the upper loop and20 are disjoint, rather than15 and25. The intersecting centers are:

```text
87,88,89,90,91,92,93,95,96,99,
108,109,110,111,112,113,114,115,116,117
```

The missing five in the handoff's list are91,92,95,96,99. Each has a27-edge patch and the supplied solver returns a valid7-triangle certificate. This changes the stated partition, not the verified0/40 conclusion.

## 4. Adjacent two-star patches on X₄₀

All160 adjacency edges `{u,v}` of X₄₀ were tested, rather than importing counts from X₅₀ or X₁₁₀. Two patch conventions were checked explicitly:

1. The package's induced-neighborhood union: `E(X40[N[u] ∪ N[v]])`.
2. Literal union of the two allowed edge sets: `P_u ∪ P_v`.

Both give **10 solvable patches and150 certified inconsistent patches**. Every witness is checked for support containment, zero parity on all200 filled triangles, and odd parity on both belt loops. Every inconsistency certificate is checked by the same boundary identity used above. The ten solvable adjacent center pairs are:

```text
(108,113), (108,114), (109,113), (109,115), (110,114),
(110,116), (111,115), (111,117), (112,116), (112,117)
```

### Explicit sign-flipping patch

Choose centers **108 and113**; they are adjacent in the repository graph. The allowed two-star patch contains50 edges under either convention. The14-edge reported global support displayed in section3 is entirely inside **both** versions of this patch.

Multiply those14 edge transports and their reciprocals by−I atomically. Every final triangle remains flat, and both loop signs change. Starting from the reported14-edge twisted assignment, the same edit returns the all+I assignment; starting from all+I, it creates that twist. The Boolean support verification and parity results are recorded under `explicit_two_star_counterexample`. No claim of minimum support in this patch is needed or made. The independently solved particular witnesses, including some weight16 representatives, are also saved rather than presented as optimized.

## 5. Precisely scoped conclusion

For this fixed carrier and central sign edits:

- A flat atomic edit confined to **one** allowed closed-star patch cannot change the upper loop sign. Any sequence of such individually flat edits also preserves it, by parity additivity.
- Extending the atomic support policy to unions of **two adjacent** closed stars removes that protection on10 of160 pairs. A14-edge flat-endpoint counterexample is explicit.
- These atomic edits are not asserted to factor into a sequence of single-edge edits with flat intermediate states. Sequential per-edge flatness is a different policy.
- The proof and witnesses concern F₂ signs on fixed edges with all declared triangles flat at the endpoints. They do not establish results for arbitrary noncentral transport edits, carrier changes, continuous paths, LCO acceptance, physical dynamics, boundary propagation or projection.

This audit leaves the broad carrier sweep for later. X₅₀/X₁₁₀ paired counts were not independently rerun and were not used to infer the X₄₀ answer.

## Reproduction and provenance

From PowerShell:

```powershell
Set-Location C:\Users\blaur\projects\theory
& C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -X utf8 -B projects/ops-codex/research/x40-audit-2026-11-22/audit.py
```

The command takes approximately four seconds, writes only this workspace's artifacts, and does not execute a historical SIM15 main or broad simulation. Existing Python3.12.4 and NumPy1.26.4 were used; no installation. `-B` prevents source-tree Python caches. Geometry/root matching uses tolerances; all incidence, parity, witness and certificate arithmetic is exact binary arithmetic.

`manifest.json` records repository commits, inspected-source hashes and the audit-code hash, and verifies input files were unchanged. RCF HEAD is `57af06b5ac7c73b66839f70ebba3293399a1c880`; RCMT HEAD is `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225`. No authority is inferred from the commit labels. The non-repository attachment was also inspected. The full source histories and unrelated research outputs were not reviewed.
