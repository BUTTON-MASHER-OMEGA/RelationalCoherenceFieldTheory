# Phase 6C Intrinsic Configuration Space

## Scope

Phase 6C studies abstract configurations on the verified transported structure. It adds no transition rule, projection rule, or interpretation, and it does not compare the object against any external model.

All 17 prior artifacts were treated as immutable inputs. Their SHA-256 hashes are recorded in `artifacts/configuration_space.json` and checked by executable tests.

## Configuration Definition

Let

```text
F = {F00, F01, ..., F23}
```

be the 24 canonical transported fibers. An **active configuration** is a subset

```text
A subseteq F.
```

Membership in `A` is only an abstract binary marking. It has no assigned meaning.

Two configurations are equivalent when they lie in the same orbit under the verified order-96 transported action on the fibers. The canonical representative of an orbit is its minimum 24-bit mask, where bit `i` marks `Fi`.

This carrier choice is explicit. Vertex-level, edge-level, motif-level, and heterogeneous markings define different configuration theories and are not inferred here. Fiber markings are the carrier level on which fiber, bridge, quotient, residual-star, partition, and invariant-subset incidence are simultaneously available without adding a projection.

## Enumeration Result

The complete raw configuration space contains

```text
2^24 = 16,777,216 configurations.
```

Exact orbit enumeration under the order-96 action recovers:

```text
177,976 mathematically distinct configuration orbits.
```

Every raw configuration belongs to exactly one recorded orbit. The sum of all orbit sizes is `16,777,216`, and every record satisfies

```text
orbit_size * stabilizer_order = 96.
```

### Occupancy Families

Occupancy `k = |A|` is invariant but not complete. Orbit counts by occupancy are:

| k | Raw configurations | Symmetry classes |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 24 | 1 |
| 2 | 276 | 6 |
| 3 | 2,024 | 32 |
| 4 | 10,626 | 132 |
| 5 | 42,504 | 484 |
| 6 | 134,596 | 1,490 |
| 7 | 346,104 | 3,729 |
| 8 | 735,471 | 7,851 |
| 9 | 1,307,504 | 13,886 |
| 10 | 1,961,256 | 20,744 |
| 11 | 2,496,144 | 26,348 |
| 12 | 2,704,156 | 28,568 |
| 13 | 2,496,144 | 26,348 |
| 14 | 1,961,256 | 20,744 |
| 15 | 1,307,504 | 13,886 |
| 16 | 735,471 | 7,851 |
| 17 | 346,104 | 3,729 |
| 18 | 134,596 | 1,490 |
| 19 | 42,504 | 484 |
| 20 | 10,626 | 132 |
| 21 | 2,024 | 32 |
| 22 | 276 | 6 |
| 23 | 24 | 1 |
| 24 | 1 | 1 |

Complementation explains the symmetry between occupancies `k` and `24-k`, but does not make a configuration generally equivalent to its complement.

## Orbit Analysis

The stabilizer-order distribution among the 177,976 orbits is:

| Stabilizer order | Orbit count |
|---:|---:|
| 1 | 171,882 |
| 2 | 5,428 |
| 3 | 114 |
| 4 | 490 |
| 6 | 8 |
| 8 | 26 |
| 12 | 6 |
| 16 | 12 |
| 24 | 6 |
| 32 | 2 |
| 96 | 2 |

Thus most configuration classes have minimal symmetry: 171,882 have trivial stabilizer and full orbit size 96.

The only configurations fixed by the complete order-96 action are the empty and full configurations. This follows both from enumeration and from transitivity of the action on the 24 carriers.

There are 56 self-complementary orbits. For every other orbit, complementation gives a distinct partner orbit of complementary occupancy.

Canonical representatives, orbit sizes, stabilizers, and occupancies for all 177,976 classes are recorded in `artifacts/configuration_orbits.json`.

## Incidence Analysis

For a configuration `A`, the recovered incidence data define:

- active fibers: members of `A`;
- internal active bridges: quotient edges with both endpoints in `A`;
- boundary bridges: quotient edges with exactly one endpoint in `A`;
- active quotient graph: the quotient subgraph induced by `A`;
- residual-star overlap: the number of each star's six attached fibers in `A`;
- generation, quad, and antipodal-pair profiles: occupancies in recovered blocks;
- motif containment: quotient triangles or octahedra whose complete carrier sets lie in `A`.

The boundary-bridge count is derived from occupancy and induced quotient edges:

```text
boundary(A) = 8|A| - 2 edges(A).
```

The following quantities depend only on occupancy `k`:

- `k` active fibers;
- `20k` target vertices in their fiber union;
- `30k` internal dodecahedral edges before cross-fiber bridges;
- quotient degree sum `8k`;
- `4k` vertices in each of the five verified 96-vertex fiber orbits;
- `24-k` inactive fibers.

Induced edges, boundary bridges, connected components, star overlap, partition profiles, motif containment, orbit size, and stabilizer are not determined by occupancy alone.

Occupancy 2 already has six symmetry classes. The four previously recovered fiber-separation types account for these only partially: the separation class `(quotient distance 2, full-fiber distance 5, no bridge)` splits into three order-96 orbits.

## Configuration Structures

The full configuration set is simultaneously:

- the Boolean algebra `B24`;
- a Boolean lattice under subset inclusion;
- the face poset of a 23-simplex;
- the vertex set of the 24-cube under one-bit adjacency.

Its operations are:

```text
meet       = intersection
join       = union
complement = F \ A
rank       = occupancy
```

The inclusion Hasse diagram has `24 * 2^23 = 201,326,592` edges. Every raw configuration has 24 one-bit neighbors.

### Orbit Poset

Symmetry classes form a graded orbit poset by

```text
[A] <= [B] iff representatives A' in [A] and B' in [B] exist with A' subset B'.
```

This poset has:

- 177,976 nodes;
- 2,102,680 cover edges;
- rank equal to occupancy;
- canonical upper neighborhoods recorded in compressed sparse-row form.

The orbit poset is **not** a lattice. An explicit witness is:

```text
orbit 2:  {F00, F01}
orbit 3:  {F00, F02}
```

They have two distinct minimal upper-bound classes:

```text
orbit 5:  {F00, F01, F02}
orbit 12: {F00, F03, F04}
```

Therefore join is not well-defined on all orbit classes, even though union remains well-defined on raw configurations.

## Distinguished Configurations

### Maximal Symmetry

The empty and full markings have stabilizer order 96 and orbit size 1. They are the only globally fixed configurations.

### Minimal Symmetry

Configurations with stabilizer order 1 form 171,882 orbit classes. No unique minimal-symmetry class exists.

### Maximum Independent Configurations

The maximum occupancy of an edge-free induced quotient configuration is 8. All maximum independent configurations form one orbit, represented by:

```text
{F05, F06, F09, F12, F13, F14, F16, F20}
```

This is the orbit of the three recovered generation blocks. Its orbit size is 3 and stabilizer order is 32. Thus the maximum-independent property recovers the generation partition as an orbit, but does not choose one generation block.

### Residual-Star Attachments

The 24 six-fiber star-attachment configurations form three order-96 orbits, matching the recovered star-orbit decomposition. No one orbit is selected by the configuration space.

### Complement Symmetry

Fifty-six orbit classes contain a representative equivalent to its complement. Self-complementarity is exceptional but not unique.

## Invariant Summary

Each orbit was evaluated using:

- occupancy;
- induced quotient edge and boundary counts;
- component count and induced degree histogram;
- canonical generation occupancy under the induced `C3` action;
- antipodal-pair occupancy histogram;
- residual-star overlap histogram;
- contained triangle and octahedron counts;
- occupancy profiles for all three quad systems.

Together these produce 100,569 structural signatures. They uniquely identify 54,493 orbits, but they are not complete: collision classes have sizes up to 24.

### Minimal Complete Descriptors

The smallest self-contained complete descriptor recovered here is the canonical 24-bit orbit representative under the named order-96 action.

If the canonical orbit table is shared, the orbit ID alone is complete. Since there are 177,976 orbits, at least 18 bits are required information-theoretically to index them. The 24-bit canonical mask is larger but self-decoding against the carrier order.

No tested collection of coarse scalar and histogram invariants replaces the canonical representative.

### Derived and Redundant Data

- occupancy is the population count of the canonical mask;
- boundary bridges derive from occupancy and induced edges;
- stabilizer order derives from `96 / orbit_size`;
- orbit size derives from the canonical mask and group action;
- complementary occupancy derives from `24-k`.

These fields remain recorded because they support validation and efficient queries, not because they are independent descriptors.

## Necessity and Freedom

| Property | Classification | Boundary |
|---|---|---|
| Fiber carrier set | Required by the Phase 6C definition | Other carrier-level theories remain unconstrained |
| Subset space and Boolean operations | Mathematically required | Forced by binary marking |
| Occupancy | Mathematically required invariant | Not a complete classifier |
| Orbit class, size, and stabilizer | Equivalent under symmetry | Fixed by the order-96 action |
| Quotient and star incidence signatures | Mathematically required | Derived from verified relations |
| Generation, quad, and pair profiles | Mathematically required | Derived from recovered partitions |
| Numeric canonical representative | Equivalent under symmetry | Minimum-mask choice is deterministic convention |
| Particular active configuration | Mathematically unconstrained | No selection rule exists |
| Meaning of activity | Mathematically unconstrained | Activity is set membership only |
| Preferred one-bit neighbor | Mathematically unconstrained | Hypercube adjacency has no preferred direction |
| Alternate carrier family | Mathematically unconstrained | Requires a new configuration definition |

## Negative Results

- Occupancy does not classify configurations.
- The tested incidence and partition signature is not a complete invariant.
- The orbit poset is not a lattice.
- No nontrivial configuration is fixed by the full order-96 transported action.
- No single generation block is selected, despite generation blocks being the unique maximum-independent orbit.
- No residual-star orbit or self-complementary orbit is uniquely distinguished.
- No active configuration is selected by the transported object.
- One-bit adjacency supplies neighborhoods but no preferred neighbor or direction.

## Verification

Artifacts are generated with:

```powershell
& 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe' -B -m src.phase6c_verify
```

The Phase 6C tests verify:

- byte-level immutability of all prior artifacts;
- complete enumeration of all `2^24` configurations;
- orbit-stabilizer identities;
- occupancy and complement symmetry;
- incidence identities and distinguished classes;
- Boolean-lattice structure;
- the explicit orbit-poset non-lattice witness;
- descriptor completeness boundaries.

## Deliverables

- `REPORT_PHASE6C.md`
- `artifacts/configuration_space.json`
- `artifacts/configuration_orbits.json`
- `artifacts/configuration_lattice.json`
- `artifacts/configuration_invariants.json`

Phase 6C stops here. No verified artifact, transported structure, or external source was modified.
