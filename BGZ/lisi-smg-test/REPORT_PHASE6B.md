# Phase 6B Admissible Refinement Space

## Scope

Phase 6B treats the transported object as primary and asks which additional mathematical structures can be added without contradicting Phases 1-6. It does not compare against an external model, assign interpretations, or alter any verified object.

All 14 prior machine-readable artifacts and both supplied reference sources were read only. Their SHA-256 hashes are recorded in `artifacts/refinement_space.json` and checked by executable tests.

This report uses three classifications:

| Classification | Meaning |
|---|---|
| Mathematically required | Present in and forced by the verified object |
| Mathematically admissible | Consistent additional structure not selected by the verified object |
| Mathematically unconstrained | Outside the extension language fixed by existing data; arbitrary decorations form an unbounded family |

For this phase, an intrinsic refinement means invariant under the verified order-96 transported action. The larger order-576 fiber-preserving geometry action remains part of the verified record. An extension may reduce a symmetry only by adding an explicit datum and recording the datum's stabilizer; it may not erase or replace the original action.

## Boundary Result

The transported mathematics forces a rich three-part organization but stops short of a canonical local `3+1` distinction.

Required structure includes:

- one fixed partition of the 24 fibers into three blocks of 8;
- four antipodal pair carriers inside each block;
- three compatible intermediate size-4 block systems;
- a tripartite quotient incidence pattern;
- transitive local action on the four pairs in every generation.

The remaining design freedom begins exactly where one member must be distinguished inside a transitive local orbit, where carriers must be assigned names or roles, or where an additional projection, boundary condition, or operator must be chosen.

## Required Generation Structure

The verified order-96 action induces a transitive cyclic action `C3` on the three 8-fiber blocks. It does not fix an ordering of those blocks.

The quotient graph is strongly organized by this partition:

- no quotient edge lies within a generation block;
- exactly 32 quotient edges join each pair of generation blocks;
- each fiber has four neighbors in each of the other two blocks;
- all 96 quotient triangles contain one fiber from each generation;
- all 24 quotient octahedra contain two fibers from each generation;
- all 24 residual stars attach to two fibers from each generation.

Contracting the antipodal fiber pairs produces a 12-vertex quotient. As a simple graph it is `K4,4,4`; each simple edge has multiplicity 2 in the original fiber quotient.

These are mathematical necessities of the verified structure. They organize the generation partition but provide no one-of-four discriminator within a generation.

## Natural Block Refinements

The invariant block-system lattice supplies four generation-level paths:

```text
generation[8] -> antipodal pairs[4 x 2] -> fibers
```

and three paths of the form:

```text
generation[8] -> quads[2 x 4] -> antipodal pairs[4 x 2] -> fibers
```

Within each generation, the three quad systems exhaust the three perfect matchings of its four antipodal-pair carriers. The collective three-member family is forced by the verified action. No member is preferred by the recovered mathematics.

Consequently, the admissible invariant choices are:

- refine directly to antipodal pairs;
- retain all three quad refinements as a family;
- select one quad refinement as an explicit additional choice.

The first two retain only recovered structure. The third is admissible but adds a selection not forced by the object.

## Other Natural Refinements

### Orbit Predicates

Any union of complete verified-action orbits defines an invariant predicate. Available orbit partitions include:

- 11 target-vertex orbits;
- 16 target-edge orbits;
- three star orbits;
- three triangle orbits;
- three octahedron orbits;
- three pentagon orbits;
- one bridge orbit.

The 480 fiber vertices meet five target-vertex orbits, each contributing four vertices to every fiber. Two of those global orbits contain bridge endpoints; three contain internal-only fiber vertices. This is a natural carrier refinement under the order-96 action.

Orbit predicates cannot separate members of a transitive orbit. In particular, they cannot select one bridge from the 96 bridges or one local pair from the four pairs in a generation.

### Incidence Signatures

Existing incidence supports invariant refinements by:

- fiber-star attachment;
- bridge-cycle membership;
- bridge-facet membership;
- quotient distance and bridge multiplicity;
- residual-star and octahedral-facet correspondence.

These relations can classify sets or construct incidence quotients without changing the verified object. Because the generation stabilizer preserves all existing incidence while acting transitively on four local pairs, no existing incidence signature yields a local `3+1` split.

### Equivariant Quotients

Generation, antipodal-pair, and orbit quotients are admissible when their kernel classes are invariant under the action being retained. A quotient must retain an explicit projection map and list the relations it preserves and discards.

## Unconstrained Structures

The verified object does not determine:

- names or interpretations of any carrier;
- a linear ordering of the three generation blocks;
- a preferred member of the three size-4 refinement systems;
- one distinguished pair among the four pairs in a generation;
- meanings for bridges, stars, facets, cycles, or boundary records;
- a projection codomain or labels on projection fibers;
- an additional operator or spectral selection rule;
- implementation indices, random seeds, or representative choices.

Arbitrary labels, weights, operators, and relations are not finitely enumerable without a declared extension language. Phase 6B therefore classifies those additions by mathematical source and symmetry effect rather than pretending to enumerate them.

## Generation Refinement Possibilities

The fixed three-generation partition admits the following distinct organizational layers:

| Layer | Forced structure | Remaining freedom |
|---|---|---|
| Generation set | Three blocks of 8 with induced `C3` action | Six linear orderings; no fixed ordering |
| Intermediate blocks | Three compatible systems of two quads per generation | No preferred system |
| Pair carriers | Four antipodal pairs per generation | No preferred pair |
| Fibers | Eight fibers per generation | No intrinsic individual labeling |
| Incidence | `32+32+32` inter-generation edges and transversal motifs | No assigned role for an incidence class |

The six generation orderings split into two order-96-action orbits of size 3. This records a residual orientation class, but no individual ordering is fixed.

Choosing one antipodal pair per generation gives 64 sections. Under the verified action, these sections split into four orbits of size 16. Every representative has stabilizer order 6. No section is fixed by the full order-96 action.

The four section orbits classify inequivalent ways to introduce the same type of marked-section datum. They do not select a preferred orbit or representative.

## Carrier-Map Requirements

A coherent carrier map cannot be recovered until its carrier domain, codomain, and preservation contract are stated. Candidate discriminator locations classify as follows:

| Source | Result | Boundary |
|---|---|---|
| Existing automorphism invariants | Insufficient | Constant on each four-pair local orbit |
| Existing incidence signatures | Insufficient for `3+1` | Preserved by the transitive local stabilizer |
| New marked boundary | Conditionally admissible | Must provide subset and covariance rule |
| New projection | Conditionally admissible | Must provide map, fibers, and preserved relations |
| New operator | Conditionally admissible | Must provide domain, operator, covariance, and selection rule |
| Implementation selection | Admissible but noncanonical | Must record stable IDs and symmetry loss |

No operator was invented in this phase. An invariant scalar cannot separate points in a transitive local orbit. An operator-based distinction therefore requires either a non-invariant operator or an additional selection inside a degenerate invariant subspace.

## Symmetry-Breaking Classes

### Intrinsic

An intrinsic local `3+1` split is ruled out. Each generation stabilizer has order 32 and induces a transitive order-4 action on its four antipodal pair carriers.

### Induced

A marked section selecting one pair in each generation is admissible. The original action remains recorded, while the extended object retains the stabilizer of the selected section.

### Boundary-Defined

A boundary predicate can distinguish a pair if its restriction has one selected local carrier. The boundary and its covariance law are additional payload.

### Operator-Defined

An explicit operator and selection rule may distinguish carriers. Whether symmetry is retained depends on commutation and degeneracy. Existing data supply no such operator.

### Projection-Defined

A projection with one distinguished local fiber may induce `3+1`. The projection, its kernel classes, and preserved relations must be supplied.

### Implementation-Defined

A stable table or seeded choice is mathematically consistent but noncanonical. It must never be reported as recovered structure.

## Minimal Additional Information

For the specific partition-level construction using eight fiber carriers and four antipodal-pair carriers per generation, the minimum new discriminator is:

```text
a section selecting one of four antipodal pairs in each generation
```

There are `4^3 = 64` such sections, requiring six bits to index. Once selected:

- the three selected pairs provide one marked carrier per generation;
- the remaining pairs provide three unmarked pair carriers per generation;
- the eight fibers remain the eight fiber carriers per generation.

This is only a partition-level construction. A completely labeled 36-record map additionally requires:

- a bijection from generation blocks to three generation labels;
- a bijection from each set of eight fibers to eight local slots;
- a bijection from each set of three unselected pairs to three local slots;
- an incidence-preservation contract;
- an explicit declaration that the carrier family is heterogeneous and that pair carriers contain fibers already used as separate records.

If homogeneous disjoint carriers are required, the heterogeneous construction is insufficient and a new carrier construction must be supplied. That requirement is not decided by the transported mathematics.

## Admissible Extension Families

Major extension families are:

- invariant block refinements;
- invariant orbit-union predicates;
- incidence-signature refinements;
- equivariant quotients and projections;
- symmetry-breaking marked sections;
- boundary- or projection-defined discriminators;
- operator-derived discriminators;
- noncanonical implementation labelings.

No family is ranked. Their precise preservation requirements and failure boundaries are recorded in `artifacts/admissible_extensions.json`.

## Recommended Implementation Directions

These are contract directions, not preferences among mathematical refinements:

- represent the verified transported object as an immutable base record;
- store refinements as overlays referencing canonical carrier IDs;
- tag every added field as required, invariant-admissible, symmetry-breaking, or implementation-only;
- record the retained stabilizer whenever an extension selects an orbit member;
- require quotient and projection records to declare kernels and preserved relations;
- keep carrier-rank and containment information explicit;
- reject any extension that silently rewrites prior adjacency, incidence, action, or transport data;
- validate extensions against the stored SHA-256 manifest and executable invariance checks.

This structure keeps mathematical necessity separate from design freedom and allows multiple incompatible extensions to coexist without modifying the verified base.

## Negative Results

- No intrinsic generation ordering was recovered.
- No preferred size-4 intermediate system was recovered.
- No invariant one-of-four pair discriminator was recovered.
- No existing incidence class resolves the local `3+1` freedom.
- No interpretation of bridges, residual stars, facets, or cycles is forced.
- No coherent labeled carrier map is determined without a codomain and preservation contract.
- No new operator is recoverable from existing artifacts alone.
- The 64 marked sections are not a single order-96 orbit; they form four orbits of 16, with no preferred orbit.

## Verification

Artifacts are generated with:

```powershell
& 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe' -B -m src.phase6b_verify
```

Phase 6B tests verify source immutability, generation incidence, the complete invariant block-refinement lattice, section orbit counts, and minimum discriminator size.

## Deliverables

- `REPORT_PHASE6B.md`
- `artifacts/refinement_space.json`
- `artifacts/admissible_extensions.json`
- `artifacts/minimal_discriminators.json`

Phase 6B stops here. No verified artifact, transported-object input, SMG source, or Lisi source was modified.
