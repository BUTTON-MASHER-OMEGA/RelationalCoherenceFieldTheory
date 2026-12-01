# Lisi-SMG Integration Verification Plan

## Historical planning snapshot

The following plan retains its planning-time inventory and assumptions. Its empty src/tests and unfinished-phase statements are historical, not the current state. Completed phase reports and tests are indexed separately. The frozen SMG reference remains byte-identical; current split-module prose is not silently substituted into the recorded comparison.


## 1. Scope and Operating Rule

This project is a falsification-oriented integration test. It must determine whether independently supplied representations compose without modifying their semantics or repairing failures.

This plan was based only on artifacts present in this project directory at planning time. Phases 1, 2, 3A, and the requested Lisi embedding work are complete. The enriched embedding has now been composed through tetrahedral incidence and the verified dual map. Subsequent comparison phases have not begun. Reference artifacts remain read-only.

Evidence must be classified as:

- source-derived: stated directly by a supplied reference;
- artifact-derived: measured from supplied geometry data or existing implementation;
- implementation-derived: established later by reproducible code and tests;
- unresolved: unsupported or ambiguous in the current repository.

## 2. Repository Audit

### Top-Level State

- `README_FIRST.md` defines the project as an integration experiment, not a new particle theory.
- `task.md` defines the required mapping chain and deliverables.
- `src/` is empty.
- `tests/` is empty.
- No package configuration, dependency lockfile, test configuration, report, or prior result file is present.

### Authoritative References

- `references/cpt_and_triality_lisi.pdf` is the required authority for the Lisi mapping.
- `references/smg_v2.1_concat.md` is the required authority for SMGv2.1 claims and semantic mappings.

### Geometry References

- `reference_geometry/600cell_adjacency.txt`
- `reference_geometry/120cell_adjacency.txt`
- `reference_geometry/120cell_vertices.txt`
- `reference_geometry/parse_600cell_adjacency.py`
- `reference_geometry/parse_120cell_adjacency_v2.py`
- supporting 5-demicube, dual 5-demicube, and E8 utilities

The supporting demicube and E8 files are not part of the primary 24-cell to 600-cell to 120-cell chain. They may provide style or cross-check context, but they must not become hidden dependencies.

## 3. Existing Geometry Representations

### 600-Cell

The supplied 600-cell artifact is an adjacency list with:

- 120 unique vertex IDs;
- one-based IDs spanning `1..120`;
- non-sequential row order in the file;
- degree 12 at every vertex;
- 1,440 directed adjacency entries, hence 720 undirected edges;
- symmetric adjacency with no observed missing reverse entries.

`parse_600cell_adjacency.py` converts the one-based IDs to a zero-based `120 x 120` NumPy matrix and forces symmetry.

The repository does not supply 600-cell coordinates. It also does not supply an explicit antipodal table, orientation convention, edge list, automorphism representation, or stable geometric coordinate ordering. These must not be inferred from row order.

Graph-theoretic antipodes may be recoverable, but that requires an independently tested definition. Coordinate-based detection of inscribed 24-cells requires either a reproducible canonical 600-cell reconstruction or an authoritative coordinate artifact.

### 120-Cell Adjacency

The supplied adjacency artifact has:

- 600 unique vertex IDs;
- one-based IDs spanning `1..600`;
- degree 4 at every vertex;
- 2,400 directed adjacency entries, hence 1,200 undirected edges;
- symmetric adjacency with no observed missing reverse entries.

`parse_120cell_adjacency_v2.py` converts these IDs to a zero-based `600 x 600` matrix and forces symmetry.

### 120-Cell Coordinates

`120cell_vertices.txt` supplies 600 parsable four-dimensional coordinate rows labeled `1..600`. The file cannot yet be treated as a canonical coordinate realization aligned with the adjacency IDs:

- rounded norms range from approximately `1.4976708593` to `1.4977320954`;
- only 597 distinct coordinate keys remain at eight-decimal rounding;
- duplicate coordinate ID groups are `326/327`, `551/552`, and `575/578`;
- adjacency edge `326-327` has zero coordinate length;
- 1,188 of 1,200 adjacency edges occupy the dominant squared-distance class near `0.164`;
- the remaining 12 edges occupy outlier classes near `0`, `0.428`, `1.978`, `3.365`, `5.179`, and `6.729`;
- exact rounded antipodal lookup is incomplete.

This pattern is consistent with a small number of corrupted, duplicated, or misindexed coordinate rows, but that explanation is not yet proven. The adjacency graph and coordinate table must be validated independently before they are joined by ID.

### Algorithmic 120-Cell Generator

`parse_120cell_adjacency_v2.py` also contains an algorithmic 600-vertex coordinate generator and a phi-weighted angular adjacency constructor.

Important boundaries:

- generated vertices are sorted independently and therefore do not automatically share the file's IDs;
- the weighted angular graph is not the same contract as the supplied degree-4 adjacency graph;
- its default `15.5`, `36`, and `72` degree weights are proposed representational weights, not a verified topological reconstruction;
- it must not substitute for the supplied adjacency when verifying the dual map.

## 4. Existing 600-Cell to 120-Cell Construction

The existing implementation is in `parse_600cell_adjacency.py` under `run_inversion_protocol()`.

Its construction is:

1. Load the 600-cell graph.
2. Enumerate maximal cliques.
3. Retain 4-cliques as tetrahedral cells of the 600-cell.
4. Create one output node for each tetrahedral cell.
5. Connect two output nodes when their tetrahedra share exactly three 600-cell vertices.

The intended result is the graph dual:

- domain objects: tetrahedral cells of the 600-cell, not individual 600-cell vertices;
- codomain objects: vertices of the dual 120-cell;
- expected domain/codomain cardinality: 600 tetrahedra to 600 dual vertices;
- expected output graph: 600 vertices, 1,200 edges, degree 4;
- adjacency preservation rule: shared triangular face becomes a dual edge.

This is not a vertex-to-vertex projection from 120 source vertices to 600 target vertices. Any Lisi label attached to a 600-cell vertex cannot pass through this map without an additional, explicitly owned incidence or aggregation rule.

The existing implementation does not establish:

- a canonical ordering of the 600 tetrahedra;
- correspondence between generated dual-node IDs and `120cell_adjacency.txt` IDs;
- correspondence to `120cell_vertices.txt` IDs;
- orientation transport;
- antipodal transport;
- a reverse incidence map suitable for label recovery;
- graph isomorphism to the supplied 120-cell adjacency;
- information-loss semantics for vertex-attached labels.

The generated node order inherits clique enumeration order and must be treated as implementation-local until canonicalized.

## 5. Lisi Reference Status

The 16-page PDF was extracted directly with native PyMuPDF text extraction. The findings below are source-derived from the supplied paper, not from OCR, memory, or external summaries.

### Source-Derived Representation

The paper does not present one 24-cell as a catalog of 24 different fermion species. It presents the 24 vertices as three generations of the states of one fermion type:

- the CPT Group acts projectively on eight quantized Dirac-fermion states represented as a cube;
- those cube vertices carry fermion weights `(omega_S, h, q)`;
- the CPTt Group acts projectively on 24 weights represented as the vertices of a four-dimensional 24-cell;
- the four selected 24-cell weight coordinates are `(omega_t, omega_S, h, q)`, with `omega_t = 4 omega_S h q`;
- each generation contributes one eight-state CPT cube;
- triality `t` cycles corresponding states among the three generations;
- the second- and third-generation weights are related to first-generation weights by triality and are not to be interpreted directly as first-generation Lorentz weights;
- the CPTt Group has order 96 and preserves the combined CPT/triality action described by the paper.

The complete Standard Model organization discussed by the paper requires eight disjoint 24-cells, one for each fermion type: neutrinos, electron-type leptons, three colors of up-type quarks, and three colors of down-type quarks. This gives 192 fermion weights in total. The paper associates this eight-24-cell organization with its E8 unification proposal.

### Structural Relations Carried by the 24-Cell

The load-bearing source structure is not vertex count alone. At minimum, the paper supplies a labeled relational object containing:

- 24 vertex weights;
- a partition into three generation-specific eight-vertex CPT cubes;
- projective C, P, and T actions within each generation cube;
- triality actions connecting corresponding states across the three cubes;
- spin, helicity, and charge weight data;
- a four-dimensional 24-cell realization using the selected weight coordinates;
- fermion-type identity external to each individual 24-cell when the eight-cell Standard Model organization is considered.

The paper also relates creation and annihilation states, particles and antiparticles, chirality, momentum direction, C/P/T conjugation, and weight sign changes. Which of these relations must survive the repository's geometric bridge must be formalized before embedding search.

### Structural Preservation Gate

Before any SMG comparison, define and test the exact Lisi object to preserve. Candidate preservation levels must be evaluated separately:

1. vertex-weight preservation;
2. preservation of the three CPT-cube subgraphs;
3. preservation of C/P/T generator actions or their induced edge relations;
4. preservation of eight triality orbits linking corresponding states across generations;
5. preservation of weight signs, chirality, charge, helicity, and generation labels;
6. preservation of antipodal relations if they are derived explicitly from the weight realization or group action;
7. preservation of fermion-type separation when multiple disjoint 24-cells are compared.

An embedding that preserves only 24 vertices, or only abstract 24-cell adjacency, is insufficient unless the analysis proves that the discarded labels and actions are irrelevant to the comparison being claimed.

### Boundary of the Paper

The paper does not define:

- an embedding of its projective 24-cell into the supplied 600-cell;
- a map from Lisi weights to 600-cell vertex IDs or tetrahedral cells;
- a 600-cell to 120-cell transport;
- a map from its weights or triality orbits to SMGv2.1 base modes;
- a commuting diagram involving the repository's geometry artifacts.

Constructing and falsification-testing the `Lisi 24-cell -> 600-cell -> 120-cell` bridge is therefore the purpose of this repository, not a source-derived claim from the paper.

## 6. SMGv2.1 Expectations

The supplied SMGv2.1 concatenation explicitly scopes its Standard Model labels as downstream semantic labels. It imports or claims:

- `BaseMode_Index = [1..12]`;
- `Gamma_Plateaus = [A, B, C]`;
- `Survivor_Modes = BaseMode_Index x Gamma_Plateaus`;
- 36 composite modes;
- an `8 + 3 + 1` partition of the 12 base modes;
- plateau A/B/C as generation 1/2/3 semantic labels.

The semantic table maps, per plateau:

- modes `1..8` collectively to a quark-family label;
- modes `9..11` collectively to a charged-lepton-family label;
- mode `12` to a neutrino-family label.

The document does not provide:

- a mapping from `BaseMode(1..12)` to 120-cell vertex IDs;
- a mapping to 120-cell cells, antipodal pairs, or automorphism orbits;
- individual quark/color labels for each of modes `1..8`;
- an explicit chirality or polarity assignment per mode;
- a definition of a 12-pair organization in the supplied 120-cell graph;
- a transport map from the 600-cell dual construction into Chromatic-12;
- the upstream `gcm_interface` and `physics_interface` source artifacts referenced by its bindings.

SMGv2.1 mentions the 120-cell/600-cell boundary as part of its model-local Dual Closure thesis, but it does not itself define the combinatorial mapping required by this task.

Consequently, comparison against SMGv2.1 is currently possible only at the abstract cardinality and subset-label level. A vertex- or orbit-level comparison is unsupported until a missing bridge from 120-cell objects to `BaseMode_Index` is supplied or derived under an explicit, testable rule.

## 7. Directly Supported Work

The current artifacts directly support:

- deterministic parsing of both adjacency lists;
- validation of graph order, degree, symmetry, and edge count;
- enumeration of tetrahedral 4-cliques in the 600-cell graph;
- construction of the dual graph by shared triangular faces;
- graph-isomorphism testing between the generated dual and supplied 120-cell adjacency;
- incidence records from each generated dual vertex to its four source 600-cell vertices;
- extraction of the abstract SMG `12 x 3` index and `8 + 3 + 1` semantic partition;
- preservation of negative and ambiguous results.

## 8. Work Requiring New Implementation

New reusable implementation will be required for:

- canonical graph loaders with explicit one-based source IDs and zero-based internal IDs;
- normalized edge, neighborhood, cell, and provenance records;
- independent dual-map validation and canonical graph isomorphism mapping;
- 120-cell coordinate repair/reconciliation or explicit rejection of the coordinate table;
- reproducible 600-cell coordinate reconstruction if geometric 24-cell detection requires it;
- antipodal recovery and validation in both polytopes;
- programmatic inscribed 24-cell detection;
- 24-cell canonical IDs, overlap graph, partitions, and dual-pair tests;
- exact, page-provenanced Lisi weight, CPT-cube, generator-action, and triality-orbit records;
- embedding enumeration modulo declared symmetries;
- label transport through cell incidence and the dual map;
- an explicit 120-cell-object to SMG base-mode bridge, if one can be justified;
- result classification, report generation, and machine-readable output.

No new implementation should encode a preferred successful mapping.

## 9. Ambiguities and Missing Dependencies

### Blocking or Potentially Blocking

1. The exact minimum Lisi structure that the composed map must preserve has not yet been formalized.
2. The repository contains no canonical 600-cell coordinates.
3. The existing dual construction maps tetrahedral cells, not 600-cell vertices; compatibility with Lisi's weight vertices and group actions is unknown.
4. No canonical isomorphism maps generated dual nodes to supplied 120-cell IDs.
5. The 120-cell coordinate file contains duplicate or misindexed rows and adjacency-distance outliers.
6. SMGv2.1 has no mapping from 120-cell objects to its 12 base modes.
7. Referenced upstream GCM and physics interface artifacts are absent from this repository.

### Definitions Required Before Testing

- exact definition of an inscribed 24-cell in the representation being used;
- exact definition of a dual pair of 24-cells;
- allowed symmetry group for embedding equivalence;
- orientation and chirality preservation criteria;
- antipodal preservation criteria;
- what counts as `EQUIVALENT_UNDER_DECLARED_SYMMETRY`;
- whether labels are transported by vertices, cells, incidence sets, or orbits;
- whether aggregate SMG subset labels are sufficient for comparison to individual Lisi labels.

## 10. Implementation Sequence

### Gate 0: Formalize the Lisi Preservation Contract

- Use only the native extraction of the supplied PDF.
- Record page, equation, table, and figure provenance for every recovered mapping fact.
- Encode the 24 weight vertices, three CPT cubes, C/P/T actions, triality orbits, and attached weight labels as distinct source structures.
- Determine which structures are mandatory for each claimed comparison.
- Define antipodal preservation only if it is explicitly derived from the source weight realization or group action.
- Stop before SMG comparison if the proposed geometric bridge preserves cardinality but not the declared Lisi structure.

### Phase 1: Normalize and Validate Geometry (Complete)

- Parse adjacency IDs without relying on row order.
- Preserve source IDs alongside internal IDs.
- Validate simple undirected graph properties, degree distributions, edge counts, and connectivity.
- Reconcile or reject the supplied 120-cell coordinate table.
- Reconstruct canonical coordinates only if needed, and prove graph correspondence rather than assuming ordering.
- Recover antipodes with independently tested graph or coordinate criteria.

### Phase 2: Verify the Existing Dual Construction (Complete)

- Enumerate all 600 tetrahedral cells independently.
- Build the cell-incidence dual graph.
- Verify expected order, degree, edge count, and connectedness.
- Prove graph isomorphism to the supplied 120-cell adjacency.
- Store all valid isomorphisms or classify them under automorphisms; do not select one arbitrarily.
- Document preserved incidence and lost vertex-level information.

### Phase 3A: Detect and Characterize 24-Cells (Complete)

- Determine from the paper whether detection must be geometric, root-theoretic, or graph-theoretic.
- Define a 24-cell validity predicate before search.
- Detect candidates without hard-coding their expected count.
- Validate each candidate by independent structural invariants.
- Canonicalize candidates and build their overlap/relation graph.
- Test, rather than assume, any 12-pair plus residual organization.

### Phase 4: Recover and Encode the Requested Lisi Structure (Complete)

- Encode exact source weights, generation partitions, CPT actions, triality actions, charges, helicities, chirality relations, and any derived antipodal conventions.
- Preserve multiple mappings separately if the paper presents more than one.
- Attach page/figure/table provenance to each encoded fact.
- Represent ambiguity explicitly rather than choosing a convenient interpretation.

### Phase 5: Test Pre-Dual Embeddings (Complete for Requested Structure)

- Search all structurally valid embeddings into detected 24-cells.
- Classify embeddings under the declared 600-cell automorphism action.
- Preserve orientation and antipodal metadata.
- Report zero embeddings as a valid negative result.

### Phase 6: Compose Through the Dual Map (Complete)

- Determine whether each Lisi carrier can legally enter the tetrahedral-cell domain of the existing dual construction.
- If an additional incidence lift is required, treat it as a new explicit map and test its uniqueness.
- Record collisions, missing images, degeneracies, orientation changes, antipodal identifications, and information loss.
- Reject composition if no canonical or symmetry-invariant lift exists.

### Phase 7: Recover the SMG Bridge

- Do not begin this phase until the Lisi preservation contract has been tested through the geometric composition.
- Encode only the supplied abstract `12 x 3` and `8 + 3 + 1` mappings initially.
- Seek an authoritative or structurally forced map from 120-cell objects to `BaseMode(1..12)`.
- If none exists, classify vertex-level SMG comparison as `INDETERMINATE` rather than inventing a partition.
- Keep aggregate family matches separate from exact individual-label matches.

### Phase 8: Compare and Report

- Classify every comparison as `EXACT`, `EQUIVALENT_UNDER_DECLARED_SYMMETRY`, `PARTIAL`, `AMBIGUOUS`, or `INCOMPATIBLE`.
- Require a reason and provenance for every classification.
- Produce `REPORT.md` and `RESULT.json` only after executable evidence exists.
- Use the required final verdict: `SUPPORTED`, `PARTIALLY_SUPPORTED`, `NOT_SUPPORTED`, or `INDETERMINATE`.

## 11. Test Strategy

Tests should be layered so failure localization is unambiguous:

1. raw artifact parsing and ID coverage;
2. graph invariants for both polytopes;
3. coordinate/adjoinment consistency;
4. tetrahedral-cell enumeration;
5. generated dual graph validation;
6. generated-to-reference 120-cell isomorphism;
7. antipodal recovery;
8. 24-cell validity and deterministic canonicalization;
9. 24-cell overlap relations;
10. source-provenanced Lisi mapping extraction;
11. embedding validity and symmetry classification;
12. composed-map collision and loss accounting;
13. SMG abstract mapping extraction;
14. any proposed 120-cell-to-SMG bridge;
15. final comparison classifications and verdict consistency.

Every randomized or order-sensitive operation must be removed, seeded only for exploratory diagnostics, or converted to a canonical result before it becomes load-bearing.

## 12. Initial Feasibility Assessment

The geometry-dual portion is directly testable with the current adjacency artifacts. The full particle-label composition is not yet directly supported.

The three most consequential unresolved links are:

1. a preservation contract specifying which combination of Lisi weights, CPT cubes, generator actions, triality orbits, labels, and antipodal relations must survive;
2. a defensible embedding and transport of that structure through the 600-cell cell-dual construction;
3. a defensible map from 120-cell objects to SMGv2.1's 12 base modes.

Unless both links are recovered, the final commuting-diagram question cannot receive `SUPPORTED` or `NOT_SUPPORTED` at full semantic resolution. The appropriate result would remain `INDETERMINATE`, with any verified geometry subchain reported separately.
