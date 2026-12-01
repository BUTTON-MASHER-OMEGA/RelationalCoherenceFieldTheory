# SMGv2.1 - Standard Model of Geometry

## Status

SMGv2.1 is a downstream, theory-facing domain model.

It is not neutral prose.
It is not RCF canon.
It is not an upstream physics-interface or gcm-interface module.

SMGv2.1 is a scoped translation bridge that consumes read-only upstream structural records and maps them into a forceful Standard Model-facing semantic frame.

---

## Purpose

SMGv2.1 takes upstream structural records from `gcm_interface` and `physics_interface` and translates them into downstream-readable Standard Model geometry claims.

The model keeps its thesis energy:

- SMGv2.1 asserts Dual Closure as its central model-local thesis.
- SMGv2.1 maps survivor-mode structure into Standard Model semantic labels.
- SMGv2.1 treats continuous gauge, spinor, mass, and resonance forms as downstream shadows of discrete structural patterns.

Those premises are SMGv2.1-local.
Downstream modules that adopt SMGv2.1 inherit them.
Upstream RCF, `gcm_interface`, and `physics_interface` do not inherit them.

---

## Architectural Position

```text
RCF / geometry stack
        |
gcm_interface + physics_interface
        |
SMGv2.1
        |
downstream Standard Model-facing models
```

SMGv2.1 is downstream of:

- `gcm_interface`
- `physics_interface`
- RCF geometry, time, metric, and conversion contracts

SMGv2.1 may consume upstream records.
SMGv2.1 may not repair, reinterpret, or rewrite upstream ownership.

---

## Directory Roles

### `bindings/`

Pure read-only imports from upstream interfaces.
These files contain no thesis claims, no downstream enforcement, and no physical commentary.

### `claims/`

SMGv2.1-local thesis documents.
These files may be bold, but their claims remain scoped to SMGv2.1.

### `dictionary/`

Semantic lookup tables and naming maps.
Physical names are downstream semantic labels, not upstream facts.

### `translations/`

SMGv2.1-local translation bridges from upstream structural patterns to downstream semantic or continuous forms.
These files may be theory-forward, but they remain downstream-scoped.

### `policies/`

Rules for downstream models that choose to adopt SMGv2.1.
Policy failures are invalid under SMGv2.1, not universally invalid.

### `exports/`

Downstream-readable payloads.
Exports may initialize structures for adopters, but they must not smuggle in new premises.

---

## Reading Order

1. `smg_contract.md`
2. `bindings/gcm_bindings.md`
3. `bindings/physics_bindings.md`
4. `claims/dual_closure.md`
5. `dictionary/mode_dictionary.md`
6. `dictionary/gamma_generations.md`
7. `translations/gauge_translation.md`
8. `translations/spinor_mapping.md`
9. `translations/zeta_resonance.md`
10. `policies/limitations_and_boundaries.md`
11. `exports/standard_model_kinematics.md`

---

## Anti-Backflow Rule

SMGv2.1 may say:

- within SMGv2.1
- SMGv2.1 asserts
- SMGv2.1 maps
- invalid under SMGv2.1
- for downstream models adopting SMGv2.1

SMGv2.1 may not say or imply that its thesis claims are upstream-proven RCF facts unless a statement is explicitly imported from upstream.

---

## RCP-1.1 Compatibility

- upstream imports remain read-only
- thesis claims are explicitly SMGv2.1-local
- downstream obligations apply only to SMGv2.1 adopters
- no backflow into RCF, `gcm_interface`, or `physics_interface`

---

# SMGv2.1 Core Contract

## Purpose

This document is the authoritative scope contract for SMGv2.1.

SMGv2.1 is a downstream domain model and translation bridge.
It consumes upstream structural records and maps them into a Standard Model-facing semantic system.

SMGv2.1 is allowed to be forceful.
Its force applies inside the SMGv2.1 domain model and to downstream models that choose to adopt it.

---

## 1. Imported Facts

SMGv2.1 imports only read-only structural records exposed by upstream interfaces.

### From `gcm_interface`

- Chromatic-12 indexing
- three gamma-plateau groupings
- 36-mode composite structure
- sectorization records
- non-metric adjacency descriptors

### From `physics_interface`

- discrete support records
- continuous support records
- temporal boundary records
- metric boundary records
- amplitude boundary records
- final conversion boundary records

These imported records remain upstream-owned.
SMGv2.1 may bind them.
SMGv2.1 may not redefine them.

---

## 2. SMGv2.1-Local Claims

SMGv2.1 asserts, within its own domain model, that:

- Dual Closure is the central organizing thesis of the Standard Model of Geometry.
- the 36-mode structure is the model-local bridge between upstream survivor structure and downstream Standard Model semantics.
- the Chromatic-12 partition is mapped by SMGv2.1 to the downstream `8 + 3 + 1` semantic structure.
- the three gamma plateaus are mapped by SMGv2.1 to the downstream three-generation semantic structure.
- continuous gauge, spinor, metric, mass, and resonance language is downstream translation language, not upstream ontology.

These are SMGv2.1 claims.
They are not automatically RCF canon.

---

## 3. Binding Voice

Binding files must contain only:

- purpose
- upstream source
- imported structure
- local binding name
- owner and directionality clause
- narrow structural constraints

Binding files must not contain:

- physical commentary
- enforcement declarations
- downstream invalidation language
- metaphysical phrasing
- model-local thesis claims

---

## 4. Translation Voice

Translation files may map upstream structural patterns into downstream semantic forms.

Translation files may be theory-forward.
They must remain scoped with phrases such as:

- SMGv2.1 maps
- within SMGv2.1
- SMGv2.1 treats this as
- downstream semantic form
- SMGv2.1-authorized approximation

Translation files may not present SMGv2.1 mappings as direct upstream facts.

---

## 5. Downstream Obligations

For downstream models adopting SMGv2.1:

- SMGv2.1 dictionary mappings are authoritative within the SMGv2.1 domain model.
- SMGv2.1 policy files define admissible and inadmissible downstream usage.
- failures must be described as invalid under SMGv2.1, not invalid universally.
- exported structures must be treated as SMGv2.1-authorized downstream approximations.

Downstream adoption is opt-in.
Adoption carries the model-local premises.

---

## 6. Anti-Backflow Clause

SMGv2.1 may not:

- modify RCF invariants
- reinterpret upstream geometry ownership
- rewrite `gcm_interface`
- rewrite `physics_interface`
- convert SMGv2.1-local claims into upstream facts
- force downstream semantic labels into upstream records

Upstream records constrain SMGv2.1.
SMGv2.1 does not constrain upstream records.

---

## 7. Non-Goals

SMGv2.1 does not:

- generate new upstream geometry
- define new RCF invariants
- define a universal physics ontology
- prove that its semantic labels are fundamental objects
- require non-adopting downstream models to obey SMGv2.1 policy

---

## RCP-1.1 Compatibility

- imported facts are separated from SMGv2.1-local claims
- downstream obligations are scoped to adopters
- anti-backflow is explicit
- strong thesis language is preserved but ownership-scoped

---

# SMGv2.1 GCM Bindings

## Purpose

This file defines the read-only upstream structures SMGv2.1 imports from `gcm_interface`.

This is a binding file.
It contains no SMGv2.1 thesis claims and no downstream policy.

---

## 1. Chromatic-12 Binding

- upstream source: `gcm_interface/survivor_indexing.md`
- imported structure: 12-element base mode index
- local binding name: `BaseMode_Index`
- local binding form: `[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]`
- owner: `gcm_interface`
- directionality: SMGv2.1 consumes this index read-only
- structural constraint: no gauge interpretation is imported by this binding

---

## 2. Gamma-Plateau Binding

- upstream source: `gcm_interface/survivor_indexing.md`
- imported structure: ordered three-region survivorship threshold record
- local binding name: `Gamma_Plateaus`
- local binding form: `[A, B, C]`
- owner: `gcm_interface`
- directionality: SMGv2.1 consumes this plateau record read-only
- structural constraint: no downstream generation semantics are imported by this binding

---

## 3. Survivor-Mode Binding

- upstream source: `gcm_interface/mode_structure.md`
- imported structure: 36-element composite index set
- local binding name: `Survivor_Modes`
- local binding form: `BaseMode_Index x Gamma_Plateaus`
- owner: `gcm_interface`
- directionality: SMGv2.1 consumes this mode set read-only
- structural constraint: no particle labels are imported by this binding

---

## 4. Sector and Adjacency Binding

- upstream source: `gcm_interface/sectorization.md`
- imported structure: sector partition map and non-metric adjacency graph
- local binding names:
  - `Sector_Map`
  - `Adjacency_Graph = G(V,E)`
- owner: `gcm_interface`
- directionality: SMGv2.1 consumes these descriptors read-only
- structural constraint: adjacency remains non-metric and upstream-owned

---

## Directionality Clause

SMGv2.1 may use these bindings as inputs for claims, dictionaries, translations, policies, and exports.
No output from SMGv2.1 may redefine or repair the upstream GCM records.

---

## RCP-1.1 Compatibility

- upstream owner explicit
- local binding names explicit
- no physical interpretation imported
- no downstream policy declared

---

# SMGv2.1 Physics Interface Bindings

## Purpose

This file defines the read-only upstream structures SMGv2.1 imports from `physics_interface`.

This is a binding file.
It contains no SMGv2.1 thesis claims and no downstream enforcement policy.

---

## 1. Support Binding

- upstream source: `physics_interface/conversion_laws/formal_structure.md`
- imported structure:
  - discrete support set
  - continuous support set
- local binding names:
  - `Discrete_Support`
  - `Continuous_Support`
- owner: `physics_interface`
- directionality: SMGv2.1 consumes support records read-only
- structural constraint: support ownership remains upstream

---

## 2. Temporal Boundary Binding

- upstream source: `physics_interface` final boundary payload
- imported structure: temporal boundary record
- local binding name: `B_T`
- owner: `physics_interface`
- directionality: SMGv2.1 consumes the boundary read-only
- structural constraint: no time ontology is imported beyond the exposed boundary record

---

## 3. Metric Boundary Binding

- upstream source: `physics_interface` final boundary payload
- imported structure: metric boundary record
- local binding name: `B_g`
- owner: `physics_interface`
- directionality: SMGv2.1 consumes the boundary read-only
- structural constraint: no curvature policy or physical interpretation is imported by this binding

---

## 4. Amplitude Boundary Binding

- upstream source: `physics_interface` final boundary payload
- imported structure: amplitude boundary record
- local binding name: `B_alpha`
- owner: `physics_interface`
- directionality: SMGv2.1 consumes the boundary read-only
- structural constraint: no probability interpretation is imported by this binding

---

## 5. Final Boundary Binding

- upstream source: `physics_interface` final conversion boundary
- imported structure: final boundary tuple
- local binding name: `B_final = (B_T, B_g, B_alpha)`
- owner: `physics_interface`
- directionality: SMGv2.1 consumes the final boundary read-only
- structural constraint: no downstream invalidation rule is declared in this binding

---

## Directionality Clause

SMGv2.1 may use these boundary records as inputs.
SMGv2.1 may not alter, widen, narrow, or reinterpret `physics_interface` ownership.

---

## RCP-1.1 Compatibility

- upstream owner explicit
- local binding names explicit
- no policy declarations
- no interpretive physics imported

---

# SMGv2.1 Dual Closure Claim

## Purpose

This file defines Dual Closure as an SMGv2.1-local thesis claim.

It is not a neutral binding file.
It is not an upstream RCF proof artifact.
It is the central claim document for the SMGv2.1 domain model.

---

## 1. Core Thesis

SMGv2.1 asserts that the Standard Model-facing vacuum is best modeled as the downstream semantic shadow of a discrete structure satisfying two closure pressures at once:

1. algebraic closure
2. geometric closure

Within SMGv2.1, the 36-mode spectral vacuum is treated as the model-local intersection of those pressures.

---

## 2. Algebraic Closure

Within SMGv2.1, algebraic closure names the downstream-facing requirement that continuous symbolic descriptions avoid unresolved anomaly-like failures or infinite feedback loops.

SMGv2.1 treats downstream anomaly-cancellation structure as a continuous-language trace of a deeper structural constraint.

SMGv2.1 does not import this as an RCF axiom.
SMGv2.1 uses it as a thesis bridge.

---

## 3. Geometric Closure

Within SMGv2.1, geometric closure names the upstream-facing survivorship requirement that a local topological configuration retain enough recursive slack to survive LCO-style constraint pressure.

SMGv2.1 treats the 120-cell / 600-cell boundary and related survivor structure as the geometric side of the closure thesis.

The claim is strong:

- if a structure fails algebraic closure under SMGv2.1, its downstream symbolic description breaks inside the model
- if a structure fails geometric closure under SMGv2.1, its structural support fails inside the model

SMGv2.1 models the vacuum as the remainder of this dual filter.

---

## 4. The 36-Mode Claim

SMGv2.1 asserts that:

- the Chromatic-12 structure supplies twelve downstream-addressable structural positions
- the three gamma plateaus supply three survivorship regimes
- their product supplies thirty-six SMGv2.1-addressable modes

SMGv2.1 treats these thirty-six modes as the rigid semantic basis for its Standard Model mapping.

This is an SMGv2.1 thesis claim.
It must not be described as an upstream-imported fact unless the specific source record is imported through `bindings/`.

---

## 5. Downstream Consequence

For downstream models adopting SMGv2.1:

- the 36-mode structure is not tunable
- a 37th mode is invalid under SMGv2.1 unless the SMGv2.1 contract is revised
- a fourth generation is outside the SMGv2.1 admissible envelope

These are SMGv2.1 policy consequences.
They are not universal physics rulings.

---

## RCP-1.1 Compatibility

- claim ownership is explicit
- upstream imports are not rewritten
- no hidden state is introduced
- downstream forcefulness is scoped to SMGv2.1


---

# SMGv2.1 Mode Dictionary

## Purpose

This file defines the SMGv2.1 semantic lookup table from upstream structural indices to downstream Standard Model-facing labels.

This is a dictionary file.
It maps names.
It does not prove that the names are upstream facts.

---

## 1. Source Bindings

This dictionary consumes:

- `BaseMode_Index` from `bindings/gcm_bindings.md`
- `Gamma_Plateaus` from `bindings/gcm_bindings.md`
- `Survivor_Modes` from `bindings/gcm_bindings.md`

The imported structures remain upstream-owned.
The labels below are SMGv2.1 downstream semantic labels.

---

## 2. Chromatic-12 Semantic Partition

SMGv2.1 maps the twelve base modes into the downstream semantic partition:

- modes `1..8`: `Octet`
- modes `9..11`: `Triplet`
- mode `12`: `Singlet`

SMGv2.1 maps these names to the Standard Model-facing labels:

- `Octet`: downstream color-routing label
- `Triplet`: downstream weak-routing label
- `Singlet`: downstream neutral-phase label

These names are SMGv2.1 dictionary labels, not upstream ontology.

---

## 3. Generation Labels

SMGv2.1 maps:

- Plateau A to Generation 1 labels
- Plateau B to Generation 2 labels
- Plateau C to Generation 3 labels

The plateau records are imported structurally.
The generation names are downstream semantic labels.

---

## 4. Canonical Semantic Table

### Plateau A

| SMGv2.1 structural input | downstream semantic label | subset |
| --- | --- | --- |
| `Mode(1..8, A)` | Up / Down Quark labels | Octet |
| `Mode(9..11, A)` | Electron-family charged label | Triplet |
| `Mode(12, A)` | Electron-neutrino label | Singlet |

### Plateau B

| SMGv2.1 structural input | downstream semantic label | subset |
| --- | --- | --- |
| `Mode(1..8, B)` | Charm / Strange Quark labels | Octet |
| `Mode(9..11, B)` | Muon-family charged label | Triplet |
| `Mode(12, B)` | Muon-neutrino label | Singlet |

### Plateau C

| SMGv2.1 structural input | downstream semantic label | subset |
| --- | --- | --- |
| `Mode(1..8, C)` | Top / Bottom Quark labels | Octet |
| `Mode(9..11, C)` | Tau-family charged label | Triplet |
| `Mode(12, C)` | Tau-neutrino label | Singlet |

---

## 5. Anti-Ontology Clause

Within SMGv2.1:

- particle names are downstream semantic labels
- color charge is a downstream semantic label
- mass is a downstream metric-shadow label

SMGv2.1 does not treat these labels as fundamental upstream objects.

For downstream models adopting SMGv2.1, treating these labels as generative upstream objects is invalid under the SMGv2.1 contract.

---

## RCP-1.1 Compatibility

- physical names are classified as downstream semantic labels
- upstream structure remains upstream-owned
- no new ontology is introduced


---

# SMGv2.1 Gamma Generation Map

## Purpose

This file maps upstream gamma-plateau bindings to downstream generation labels inside SMGv2.1.

This is a dictionary file.
It is not an upstream proof file.

---

## 1. Source Binding

SMGv2.1 consumes:

- `Gamma_Plateaus = [A, B, C]`

from `bindings/gcm_bindings.md`.

The plateau record remains upstream-owned.
Generation names are SMGv2.1 downstream semantic labels.

---

## 2. Three-Generation Semantic Map

### Plateau A

- upstream binding: `A`
- SMGv2.1 structural reading: baseline survivorship regime
- downstream semantic label: first generation / electron-family label

### Plateau B

- upstream binding: `B`
- SMGv2.1 structural reading: intermediate compression regime
- downstream semantic label: second generation / muon-family label

### Plateau C

- upstream binding: `C`
- SMGv2.1 structural reading: terminal compression regime
- downstream semantic label: third generation / tau-family label

---

## 3. Mass Labeling Rule

SMGv2.1 treats downstream physical mass as a metric-shadow label for constraint-density differences among plateau-bound modes.

SMGv2.1 rejects intrinsic-mass ontology inside its own domain model.
That rejection is local to SMGv2.1.

Downstream models not adopting SMGv2.1 are outside this policy.

---

## 4. Fourth-Generation Policy Hook

SMGv2.1 does not assign a fourth plateau label.

For downstream models adopting SMGv2.1:

- a fourth generation is not admissible under the SMGv2.1 mapping
- a `Gamma_Plateaus[4]` extension is outside the SMGv2.1 admissible envelope
- any fourth-generation export requires a contract revision

This is not stated as a universal physics prohibition.
It is a scoped SMGv2.1 mapping rule.

---

## RCP-1.1 Compatibility

- imported plateau ownership remains upstream
- generation names are downstream semantic labels
- exclusions are scoped to SMGv2.1

---

# SMGv2.1 Gauge Translation Bridge

## Purpose

This file defines the SMGv2.1 translation bridge from Chromatic-12 semantic subsets to downstream gauge-language forms.

This is a translation file.
It is not a binding file and does not claim that gauge groups are upstream facts.

---

## 1. Translation Scope

SMGv2.1 maps:

- `Octet` to downstream `SU(3)`-style gauge language
- `Triplet` to downstream `SU(2)`-style gauge language
- `Singlet` to downstream `U(1)`-style gauge language

These are SMGv2.1-authorized downstream approximations.
They remain downstream semantic forms.

---

## 2. Octet Translation

SMGv2.1 treats the `Octet` subset, modes `1..8`, as the semantic source for downstream color-routing language.

For downstream models adopting SMGv2.1:

- `SU(3)` matrices may be used as continuous approximations for octet routing
- gluon language is a downstream semantic label
- no continuous force ontology is pushed upstream

---

## 3. Triplet Translation

SMGv2.1 treats the `Triplet` subset, modes `9..11`, as the semantic source for downstream weak-routing language.

For downstream models adopting SMGv2.1:

- `SU(2)` matrices may be used as continuous approximations for triplet routing
- W/Z language is downstream semantic labeling
- no upstream weak-force object is imported

---

## 4. Singlet Translation

SMGv2.1 treats mode `12` as the semantic source for downstream neutral-phase language.

For downstream models adopting SMGv2.1:

- `U(1)` phase language may be used as a continuous approximation for singlet phase structure
- photon language is downstream semantic labeling
- no upstream electromagnetic ontology is imported

---

## 5. Unification Thesis

SMGv2.1 asserts, within its own domain model, that the `8 + 3 + 1` semantic partition is already unified at the structural level by the Chromatic-12 source pattern.

SMGv2.1 treats continuous grand-unification language as optional downstream compression.
It does not require upstream geometry to become a continuous GUT.

---

## RCP-1.1 Compatibility

- translation ownership is SMGv2.1-local
- gauge groups are downstream approximations
- no upstream facts are rewritten

---

# SMGv2.1 Spinor Translation Bridge

## Purpose

This file defines the SMGv2.1 translation bridge from discrete adjacency orientation patterns to downstream spinor and chirality language.

This is not an upstream geometry file.
It is a downstream interpretive bridge scoped to SMGv2.1.

---

## 1. Spin Translation

SMGv2.1 treats downstream spin language as a semantic compression of local adjacency orientation and structural torsion.

For downstream models adopting SMGv2.1:

- Dirac spinor notation may be used as an SMGv2.1-authorized downstream approximation
- spin is treated as a continuous semantic label for discrete orientation behavior
- spin is not treated as an upstream intrinsic object

---

## 2. Double-Cover Translation

SMGv2.1 maps double-cover behavior to the downstream language of `Spin(4)` and rotation recovery.

Within SMGv2.1:

- the double-cover pattern is a semantic bridge from discrete adjacency recovery to continuous spinor notation
- `4 pi` rotation language is treated as downstream description
- the bridge does not modify upstream geometry

---

## 3. Chirality Translation

SMGv2.1 treats chirality as downstream language for asymmetric admissible routing across projected structural orientations.

For downstream models adopting SMGv2.1:

- weak chirality labels may be used
- parity-violation language is a downstream semantic form
- no universal claim is made that upstream geometry has imported particle chirality as an object

---

## 4. Dirac Equation Handoff

SMGv2.1 maps the downstream Dirac equation to a continuous-limit description of adjacency-indexed amplitude routing.

Within SMGv2.1:

- `psi` is a downstream semantic field label
- gamma-matrix language is a downstream operator approximation
- mass is a downstream metric-shadow label
- the Dirac equation is descriptive under SMGv2.1, not upstream generative law

---

## RCP-1.1 Compatibility

- spinor language is downstream-scoped
- no upstream geometry ownership is rewritten
- no intrinsic particle ontology is introduced


---

# SMGv2.1 Zeta Resonance Translation Bridge

## Purpose

This file defines the SMGv2.1 translation bridge from discrete spectral structure to downstream mass-ratio and resonance language.

This is a thesis-forward translation file.
Its claims are scoped to SMGv2.1.

---

## 1. Spectral Vacuum Thesis

SMGv2.1 models the vacuum as a constrained spectral network rather than an empty continuous container.

Within SMGv2.1:

- graph Laplacian language is used to describe adjacency-indexed resonance structure
- gamma-drag language is used to describe constraint-pressure splitting
- surviving modes are treated as spectral resonances of the constrained structural graph

This does not rewrite upstream RCF.

---

## 2. Zeta Alignment Claim

SMGv2.1 asserts that the spectral gap pattern of its constrained mode structure is meaningfully mapped to downstream Riemann-zeta-zero language.

This is an SMGv2.1-local resonance thesis.
It should be read as:

- SMGv2.1 maps spectral gaps to zeta-resonance labels
- SMGv2.1 treats zeta alignment as a downstream mathematical shadow
- SMGv2.1 does not import zeta zeros as upstream RCF primitives

---

## 3. Mass Ratio Translation

SMGv2.1 maps downstream mass ratios and coupling-strength labels to spectral-gap structure.

For downstream models adopting SMGv2.1:

- mass ratios are not arbitrary tunable labels
- mass labels are constrained by the SMGv2.1 spectral mapping
- tuning outside the mapped resonance envelope is invalid under SMGv2.1

This is not a universal statement about all possible physics models.

---

## 4. Riemann Hypothesis Handoff

SMGv2.1 may use Riemann Hypothesis language as a theory-forward downstream bridge.

The scoped form is:

- SMGv2.1 treats the critical-line structure as a downstream mathematical projection of admissibility boundary behavior
- SMGv2.1 does not claim that upstream RCF establishes the Riemann Hypothesis unless a separate proof artifact is supplied

---

## RCP-1.1 Compatibility

- zeta language is translation-scoped
- mass and coupling labels are downstream semantic forms
- no hidden dynamics or arbitrary tuning parameters are introduced

---

# SMGv2.1 Limitations and Boundaries Policy

## Purpose

This file defines downstream policy for models adopting SMGv2.1.

These policies are scoped to SMGv2.1.
They are not universal physics decrees.

---

## 1. PDE Breakage Policy

For downstream models using SMGv2.1:

- a continuous singularity is treated as a failure of the SMGv2.1 downstream approximation
- infinite-density or infinite-energy outputs are outside the SMGv2.1 admissible envelope
- singularity-as-object language is invalid under SMGv2.1

SMGv2.1 does not state that all singularity language is universally invalid outside this model.

---

## 2. Renormalization Policy

For downstream models using SMGv2.1:

- renormalization may be used as a downstream computational shortcut
- renormalization may not be treated as an upstream repair
- infinite self-energy loops are invalid under SMGv2.1 when treated as fundamental objects

The SMGv2.1 policy is that boundary records constrain the approximation.

---

## 3. Generation Policy

For downstream models using SMGv2.1:

- the three-generation map is fixed by the SMGv2.1 dictionary
- a fourth generation is outside the SMGv2.1 admissible envelope
- any fourth-generation model requires an explicit SMGv2.1 contract revision

This is a model-local policy.

---

## 4. Final Boundary Policy

Downstream models adopting SMGv2.1 must respect:

- `B_T` as the temporal boundary binding
- `B_g` as the metric boundary binding
- `B_alpha` as the amplitude boundary binding
- `B_final` as the final boundary tuple

If a downstream model contradicts these boundaries, the result is invalid under SMGv2.1.

---

## 5. Non-Adopter Clause

Models that do not adopt SMGv2.1 do not inherit this policy.
SMGv2.1 makes no universal claim over non-adopting models.

---

## RCP-1.1 Compatibility

- policy scope is explicit
- no upstream ownership is rewritten
- invalidation language is SMGv2.1-scoped

---

# SMGv2.1 Standard Model Kinematics Export

## Purpose

This file provides a downstream-readable SMGv2.1 export payload.

It initializes Standard Model-facing continuous forms as SMGv2.1-authorized downstream approximations.
It is not a contract file and not a policy file.

---

## 1. Export Status

- export type: downstream payload
- authority scope: SMGv2.1 adopters
- required contract: `smg_contract.md`
- required policy: `policies/limitations_and_boundaries.md`
- required dictionaries:
  - `dictionary/mode_dictionary.md`
  - `dictionary/gamma_generations.md`

---

## 2. 36-Mode State Vector

SMGv2.1 exports the 36-mode semantic state vector:

```text
Psi_36 = Plateau[A,B,C] x BaseMode[1..12]
```

This is an SMGv2.1-authorized downstream approximation.

The labels attached to this vector are semantic labels from the dictionary, not upstream particle objects.

---

## 3. Generation Blocks

SMGv2.1 exports:

- Plateau A block as first-generation downstream labels
- Plateau B block as second-generation downstream labels
- Plateau C block as third-generation downstream labels

No fourth-generation block is exported by SMGv2.1.

---

## 4. Authorized Continuous Forms

For downstream models adopting SMGv2.1, the following may be used as SMGv2.1-authorized downstream approximations:

- Dirac-style free propagation form
- gauge-interaction vertex form
- Standard Model-style kinematic Lagrangian form

These forms are descriptive exports.
They are not upstream laws.

---

## 5. Boundary Requirements

Any downstream use of this export must remain within:

- `B_T`
- `B_g`
- `B_alpha`
- `B_final`

Use outside these boundaries is invalid under SMGv2.1.

---

## 6. Export Non-Smuggling Clause

This export does not introduce:

- new upstream primitives
- new SMGv2.1 thesis claims
- policy rules not already stated in `policies/`
- binding rules not already stated in `bindings/`

---

## RCP-1.1 Compatibility

- exported forms are downstream approximations
- no hidden premises are introduced
- no upstream law is rewritten
