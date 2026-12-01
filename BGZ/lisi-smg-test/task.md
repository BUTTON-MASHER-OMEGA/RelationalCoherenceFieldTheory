# Task: Verify 24-cell → 600-cell → 120-cell → SMGv2 Mapping

## Objective

Determine whether the 24-cell particle/lepton mapping described in:

`references/cpt_and_triality_lisi.pdf`

can be embedded into the supplied 600-cell representation, transported through the existing 600-cell → 120-cell mapping, and matched consistently to the mode structure described in:

`references/smg_v2.1_concat.md`

This is an integration and verification task.

Do not invent new physics.
Do not modify reference artifacts to force a successful result.
A clean failure is a valid outcome.

The goal is falsification-quality integration testing.

---

## Required First Step: Repository Audit

Before modifying any source files:

1. Inspect the entire repository.
2. Read all relevant files in `reference_geometry/` and `references/`.
3. Write `PLAN.md` describing:
   - what geometry representations already exist;
   - what 600-cell → 120-cell implementation already exists;
   - what index conventions are in use;
   - what the Lisi paper actually maps;
   - what SMGv2 expects;
   - which parts of the task are directly supported by existing artifacts;
   - which parts require new code;
   - any ambiguities or missing dependencies.

Do not begin implementation until `PLAN.md` exists.

Proceed automatically after the plan unless a genuinely blocking ambiguity prevents further work.

---

## Repository Layout

### `reference_geometry/`

Contains existing geometry and adjacency artifacts including:

- `120cell_adjacency.txt`
- `120cell_vertices.txt`
- `600cell_adjacency.txt`
- `parse_120cell_adjacency_v2.py`
- `parse_600cell_adjacency.py`
- supporting 5-demicube, dual 5-demicube, and E8 utilities

Treat these as reference inputs.

Prefer reproducible algorithmic reconstruction over manually encoded tables where practical.

Existing adjacency/index files may be used for verification and fast loading, but newly implemented algorithms should be able to regenerate equivalent structures where possible.

### `references/`

Contains:

- `cpt_and_triality_lisi.pdf`
- `smg_v2.1_concat.md`

Treat these documents as authoritative for the mappings being tested.

Do not strengthen, reinterpret, or silently repair their claims.

### `src/`

Implement all new reusable code here.

### `tests/`

Implement all tests here.

---

## Phase 1 — Inventory and Normalize Geometry

### 1. Inspect Existing 600-cell Representation

Determine:

- how vertices are represented;
- whether coordinates are available;
- how adjacency is encoded;
- how vertex indices are assigned;
- whether antipodal relations are represented;
- whether the current representation is compatible with algorithmic substructure detection.

Construct a canonical in-memory 600-cell representation with:

- stable vertex IDs;
- vertex coordinates if available;
- adjacency;
- edges;
- antipodal relationships if recoverable;
- local neighborhoods.

Validate it against the supplied reference adjacency.

Do not assume two files use the same ordering simply because they describe the same polytope.

---

### 2. Inspect Existing 120-cell Representation

Determine:

- vertex representation;
- adjacency representation;
- indexing conventions;
- existing 600-cell → 120-cell relationship;
- whether the projection is vertex-based, cell-based, dual-based, adjacency-based, or another construction.

Normalize the representation sufficiently to support automated comparison.

---

### 3. Recover Existing 600-cell → 120-cell Mapping

Locate the supplied implementation or algorithm.

Do not replace it with a different construction merely because another method is mathematically valid.

Document explicitly:

- domain;
- codomain;
- mapping cardinality;
- whether the mapping is one-to-one, many-to-one, dual, quotient-like, or otherwise;
- orientation handling;
- antipodal handling;
- adjacency preservation;
- what information is preserved;
- what information is lost.

Add independent tests for this mapping before using it for particle-label transport.

---

## Phase 2 — Recover the 24-cell Structure Inside the 600-cell

### 4. Detect Inscribed 24-cells Programmatically

Programmatically identify all inscribed 24-cell substructures of the 600-cell.

Do not hard-code the expected count.

For each detected 24-cell, record:

- canonical ID;
- member 600-cell vertex IDs;
- induced adjacency;
- antipodal vertex pairs if applicable;
- structural invariants;
- overlap with every other detected 24-cell.

Verify the detected structures independently.

If the expected count is recovered, report it as a result rather than an assumption.

---

### 5. Analyze Relations Among Detected 24-cells

Build a 24-cell relation graph.

Determine:

- which 24-cells are disjoint;
- which intersect;
- intersection cardinalities;
- whether natural partitions emerge;
- whether natural dual relationships emerge;
- whether a 12-pair + 1 residual organization is supported by the actual geometry.

Do not assume such a decomposition exists.

If multiple valid decompositions exist, enumerate or classify them.

If "dual pair" requires a specific definition, define it explicitly and test that definition.

---

## Phase 3 — Extract the Lisi 24-cell Mapping

### 6. Read `cpt_and_triality_lisi.pdf` Carefully

Extract the exact 24-cell-based particle/lepton mapping used by Lisi.

Do not rely on memory, secondary sources, or general knowledge.

Determine precisely what mathematical objects carry the labels:

- vertices;
- roots;
- weights;
- antipodal pairs;
- triality-related structures;
- quaternionic elements;
- or another object.

Record:

- the exact label set;
- any chirality distinction;
- charge assignments;
- generation structure if present;
- triality action if present;
- orientation conventions;
- duality conventions;
- all assumptions required for the mapping.

If the paper presents multiple related mappings, preserve them separately.

Implement the mapping in code without altering its semantics.

Any ambiguity must be documented rather than guessed.

---

## Phase 4 — Embed the Lisi 24-cell Into the 600-cell

### 7. Search for Valid Embeddings

Determine whether the 24-cell structure used by Lisi can be embedded into one or more of the detected inscribed 24-cells.

If symmetry gives multiple equivalent embeddings:

- enumerate or classify them;
- do not arbitrarily select one;
- test whether label transport is invariant under equivalent embeddings.

For each valid embedding, record:

- source Lisi object;
- target 600-cell vertex/object;
- orientation;
- antipodal relation;
- any required symmetry transformation.

---

## Phase 5 — Transport Through the 600-cell → 120-cell Map

### 8. Compose the Maps

Compose:

```text
Lisi 24-cell object
→ 600-cell embedding
→ existing 600-cell → 120-cell map
```

Record exactly where every labeled object lands.

Detect explicitly:

* collisions;
* degeneracies;
* missing images;
* orientation reversals;
* antipodal identifications;
* symmetry-equivalent outputs;
* non-preserved labels.

Do not reinterpret the Lisi mapping to force compatibility.

---

## Phase 6 — Compare Against SMGv2

### 9. Extract the Relevant SMGv2 Mode Mapping

Read `smg_v2.1_concat.md`.

Extract the current 120-cell mode definitions relevant to:

* leptons;
* quarks;
* mode identities;
* dual pairings;
* generation structure;
* chirality or polarity;
* any 12-mode organization.

Do not modify or reinterpret SMGv2 to improve agreement.

---

### 10. Compare the Transported Labels

For every transported Lisi label, compare its 120-cell image to the corresponding SMGv2 mode definition.

Classify each result as:

* `EXACT`
* `EQUIVALENT_UNDER_DECLARED_SYMMETRY`
* `PARTIAL`
* `AMBIGUOUS`
* `INCOMPATIBLE`

Every classification must include the reason.

---

## Central Verification Question

Determine whether the following representation chain is compatible:

```text
Lisi 24-cell particle representation
        │
        ▼
inscribed 24-cell in 600-cell
        │
        ▼
existing 600-cell → 120-cell map
        │
        ▼
SMGv2 120-cell mode representation
```

The objective is not merely visual similarity.

The relevant labels and structural relations must survive the composition in a mathematically defensible way.

Where possible, represent this as a commuting diagram and identify exactly which structures are preserved.

---

## Secondary Questions

If the primary mapping succeeds or partially succeeds, investigate:

1. Whether the 12 antipodal pairs or other natural 24-cell structures correspond to the 12 SMGv2 modes.
2. Whether the result depends on a particular inscribed 24-cell embedding.
3. Whether the result is invariant under 600-cell automorphisms.
4. Whether dual-pair structure is preserved through projection.
5. Whether Hopf-related structure is already encoded in the supplied 600-cell → 120-cell implementation.
6. Whether the mapping suggests a cleaner canonical indexing scheme for future fast loading.

Do not promote any of these to conclusions unless supported by the implementation.

---

## Deliverables

### `PLAN.md`

Repository audit and implementation plan.

### `src/`

Reusable implementation code.

Suggested responsibilities only:

```text
src/
├── geometry_loader.py
├── cell600.py
├── cell24_detector.py
├── cell24_relations.py
├── lisi_mapping.py
├── projection_600_120.py
├── smg_mapping.py
└── mapping_verifier.py
```

Use a simpler structure if appropriate.

### `tests/`

Tests must cover at minimum:

* 600-cell geometry validation;
* 120-cell geometry validation;
* adjacency/index normalization;
* 600 → 120 mapping consistency;
* 24-cell validity;
* detected 24-cell count;
* deterministic 24-cell identification;
* 24-cell overlap relations;
* Lisi mapping extraction;
* valid embedding(s);
* label transport;
* SMGv2 comparison.

Every load-bearing structural claim should have an executable test where practical.

### `REPORT.md`

Include:

1. artifact inventory;
2. geometry conventions;
3. detected 24-cell structure;
4. 24-cell relationship graph;
5. exact Lisi mapping recovered;
6. embedding results;
7. 600 → 120 projection semantics;
8. composed mapping results;
9. SMGv2 comparison;
10. preserved structures;
11. lost structures;
12. ambiguities;
13. negative results;
14. final verdict.

Final verdict must be one of:

* `SUPPORTED`
* `PARTIALLY_SUPPORTED`
* `NOT_SUPPORTED`
* `INDETERMINATE`

Explain the verdict.

---

## Machine-Readable Summary

Also write `RESULT.json` containing at least:

```json
{
  "detected_24_cells": null,
  "lisi_mapping_recovered": null,
  "valid_embeddings": null,
  "projection_verified": null,
  "smgv2_mapping_recovered": null,
  "commutes": null,
  "verdict": null,
  "preserved_structures": [],
  "lost_structures": [],
  "ambiguities": [],
  "negative_results": []
}
```

Populate actual values after analysis.

---

## Hard Rules

* Do not optimize for success.
* Do not invent missing mappings.
* Do not modify reference artifacts.
* Do not modify the supplied 600-cell → 120-cell implementation merely to force agreement.
* Do not treat numerical coincidence as structural equivalence.
* Do not treat aesthetic similarity as mathematical equivalence.
* Do not promote speculation into established structure.
* Distinguish source-derived facts from inferred relationships.
* Preserve negative results.
* Prefer reproducible algorithms over opaque lookup tables.
* Use lookup/cache artifacts only when they can be regenerated.
* If a branch fails, preserve the failure and explain exactly why.
* If required evidence is absent, report `INDETERMINATE` rather than guessing.
