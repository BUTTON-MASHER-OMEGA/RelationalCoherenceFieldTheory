# Phase 6D Local Four-Carrier Configuration Space

## Scope

Phase 6D isolates one recovered generation and studies only its four antipodal-pair carriers. No global configuration is constructed, and no interpretation or transition structure is added.

The canonical generation used for reproducible IDs is:

```text
{F00, F01, F07, F08, F15, F19, F21, F23}
```

Its four global pair carriers are relabeled locally as:

```text
P0 = P00
P1 = P05
P2 = P06
P3 = P10
```

This relabeling is deterministic bookkeeping. All recovered local conclusions apply to any generation by the verified transported action.

All 21 prior artifacts were read only. Their SHA-256 hashes are recorded in `artifacts/local_four_configuration_space.json` and checked by executable tests.

## Local Configurations

Let

```text
P = {P0, P1, P2, P3}.
```

A local configuration is an abstract subset `A` of `P`. The complete local space is therefore the power set `2^P` with 16 elements.

Raw configurations by occupancy are:

| Occupancy | Count |
|---:|---:|
| 0 | 1 |
| 1 | 4 |
| 2 | 6 |
| 3 | 4 |
| 4 | 1 |

Every subset and its canonical bit mask are recorded in `artifacts/local_four_configuration_space.json`.

## Local Symmetry

The containing generation has setwise stabilizer order 32 inside the verified order-96 transported action. Restriction to the four pair carriers has:

- kernel order 8;
- image order 4;
- regular action on the four carriers;
- group type `V4`, the Klein four group.

In zero-based image notation, the restricted group is:

```text
e  = [0, 1, 2, 3]
a  = [1, 0, 3, 2] = (P0 P1)(P2 P3)
b  = [2, 3, 0, 1] = (P0 P2)(P1 P3)
ab = [3, 2, 1, 0] = (P0 P3)(P1 P2)
```

The pair `{a,b}` generates all four elements. Every nonidentity element has cycle type `[2,2]`; hence the image is `V4`, not a cyclic order-4 action.

The local action was independently reconstructed from saved fiber permutations, the generation stabilizer, and the recovered pair partition. No prior result was regenerated.

## Complete Orbit Table

The 16 configurations form seven local symmetry orbits:

| Orbit | Representative | Members as masks | Occupancy | Orbit size | Stabilizer | Complement | Quad system |
|---|---|---|---:|---:|---:|---|---|
| `L0` | `{}` | `0x0` | 0 | 1 | 4 | `L6` | none |
| `L1` | `{P0}` | `0x1,0x2,0x4,0x8` | 1 | 4 | 1 | `L5` | none |
| `L2` | `{P0,P1}` | `0x3,0xc` | 2 | 2 | 2 | `L2` | `Q0` |
| `L3` | `{P0,P2}` | `0x5,0xa` | 2 | 2 | 2 | `L3` | `Q1` |
| `L4` | `{P1,P2}` | `0x6,0x9` | 2 | 2 | 2 | `L4` | `Q2` |
| `L5` | `{P0,P1,P2}` | `0x7,0xb,0xd,0xe` | 3 | 4 | 1 | `L1` | none |
| `L6` | `{P0,P1,P2,P3}` | `0xf` | 4 | 1 | 4 | `L0` | none |

Every row satisfies

```text
orbit_size * stabilizer_order = 4.
```

Occupancy completely classifies occupancies 0, 1, 3, and 4. It fails exactly at occupancy 2, where three distinct orbits occur.

## Occupancy Two

The six occupancy-two subsets split into three complementary pairs:

```text
L2 / Q0: {P0,P1} and {P2,P3}
L3 / Q1: {P0,P2} and {P1,P3}
L4 / Q2: {P1,P2} and {P0,P3}
```

These are exactly the three perfect matchings of four carriers and exactly the three recovered quad refinements. Each local orbit contains the two four-fiber quad blocks contributed by one global quad system to the selected generation.

Thus the occupancy-two distinction is not an added labeling. It is the local form of the verified three-member quad-refinement family. The three classes remain equally admissible; no class is preferred.

### Adjacency and Incidence

The four pair carriers inherit no adjacency edges within one generation. This is the local restriction of the verified complete tripartite pair quotient: carriers in the same generation form an independent set.

Three different combinatorial relations must remain separate:

- Boolean cover adjacency changes occupancy by adding or removing one carrier;
- inherited carrier adjacency has no local edges;
- equal-occupancy exchange adjacency joins two 2-subsets when they differ by one carrier.

The occupancy-two exchange graph is the Johnson graph `J(4,2)`, equivalently the octahedral graph. It has six vertices, 12 edges, and degree 4. Each local `V4` orbit is one pair of opposite, nonadjacent octahedral vertices. Between every two distinct local orbits there are four exchange edges.

No additional incidence distinction exists within one occupancy-two orbit: its two members are complements and are exchanged by the local group.

## Complement Analysis

Set complementation acts on local orbits by:

```text
L0 <-> L6
L1 <-> L5
L2  -> L2
L3  -> L3
L4  -> L4
```

No raw subset equals its own complement. The three occupancy-two **orbits** are self-complementary because complement exchanges their two members.

Complement introduces no new orbit partition. At occupancy two it recovers the same three perfect matchings already supplied by the quad refinements.

## Local Lattices

### Raw Configuration Lattice

The 16 raw configurations form:

- the Boolean algebra `B4`;
- the Boolean lattice under inclusion;
- the face poset of a 3-simplex;
- the vertex set of the 4-cube under one-bit adjacency.

Its Hasse diagram has 32 cover edges and rank counts `1,4,6,4,1`.

### Orbit Lattice

Unlike the global orbit poset from Phase 6C, the local orbit poset is a lattice. Its diagram is:

```text
             L6
              |
             L5
           /  |  \
         L2   L3   L4
           \  |  /
             L1
              |
             L0
```

The middle interval from `L1` to `L5` is the five-element diamond lattice `M3`. Consequently, the seven-element local orbit lattice is not distributive. For example:

```text
L2 meet (L3 join L4) = L2
(L2 meet L3) join (L2 meet L4) = L1
```

Complement descends to an order-reversing involution on orbit classes. It is not a lattice complement: each occupancy-two node is fixed, so its meet with its image is itself rather than the lattice bottom.

## Distinguished Configurations

### Maximal Symmetry

`L0` and `L6` have stabilizer order 4 and are fixed by the entire local group.

### Minimal Symmetry

`L1` and `L5` have trivial stabilizer and full orbit size 4. Neither orbit is preferred; they are complements.

### Exceptional Middle Rank

`L2`, `L3`, and `L4` have stabilizer order 2. They are the only occupancy classes not determined by occupancy and the only nontrivial self-complementary orbit classes.

Each corresponds uniquely to one quad-refinement system, but the three-system family has no preferred member.

### Canonical Representatives

Minimum masks provide deterministic representatives. They depend on the local carrier order and are not additional intrinsic distinctions.

## Lifting Interface

Phase 6D does not perform a global lift. It identifies the information boundary required by any later lift.

| Local orbit | Survives | Lost without embedding data | Becomes available only after placement |
|---|---|---|---|
| `L0` | Occupancy 0; `V4` orbit; stabilizer class | Generation identity; local/global ID map | Cross-generation incidence; full-action stabilizer |
| `L1` | Occupancy 1; `V4` orbit; trivial local stabilizer | Selected global pair ID; generation identity | Pair-contained fibers; bridge, star, and motif incidence |
| `L2` | Occupancy 2; `Q0` matching class; order-2 stabilizer | Which `Q0` member; generation identity | Global quad block; cross-generation incidence |
| `L3` | Occupancy 2; `Q1` matching class; order-2 stabilizer | Which `Q1` member; generation identity | Global quad block; cross-generation incidence |
| `L4` | Occupancy 2; `Q2` matching class; order-2 stabilizer | Which `Q2` member; generation identity | Global quad block; cross-generation incidence |
| `L5` | Occupancy 3; `V4` orbit; trivial local stabilizer | Omitted global pair ID; generation identity | Pair-contained fibers; bridge, star, and motif incidence |
| `L6` | Occupancy 4; `V4` orbit; stabilizer class | Generation identity; local/global ID map | Complete generation incidence; full-action stabilizer |

Every lift interface requires at minimum:

- the containing generation ID; and
- a bijection from `P0..P3` to that generation's four global pair carriers.

Local occupancy, local orbit class, and local stabilizer conjugacy class survive. Local labels and representative choice do not. Global placement additionally exposes cross-generation pair-quotient incidence, the fibers contained by each pair, bridge incidence, residual-star incidence, motif incidence, and the stabilizer inside the complete transported action.

## Negative Results

- Occupancy fails to classify configurations only at occupancy two.
- No occupancy-two orbit is preferred.
- The local carriers have no inherited adjacency edges.
- Complement adds no new partition beyond the three quad matchings.
- No raw configuration is self-complementary.
- The local orbit lattice is not distributive.
- Orbit complementation is not a lattice-complement operation.
- Local data do not identify a containing generation or global carrier IDs.
- Local data alone do not contain cross-generation, bridge, residual-star, or motif incidence.

## Verification

Artifacts are generated with:

```powershell
& 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe' -B -m src.phase6d_verify
```

Executable tests verify:

- byte-level immutability of all prior artifacts;
- all 16 raw configurations;
- independent recovery of the `V4` restriction and its generators;
- all seven configuration orbits and stabilizers;
- exact correspondence between occupancy-two orbits and quad systems;
- Johnson-graph incidence;
- complement behavior;
- raw and orbit lattice claims;
- completeness of the seven-row lifting interface.

## Deliverables

- `REPORT_PHASE6D.md`
- `artifacts/local_four_configuration_space.json`
- `artifacts/local_four_orbits.json`
- `artifacts/local_four_lattice.json`

Phase 6D stops here. No prior artifact or transported structure was modified.
