# OPS Research Report — Complete 600-Cell Operational Ensemble
## Phase A: Static Characterization and Dual Curvature Calibration

- **Status:** Exploratory static mathematical characterization and calibration (pending independent audit)
- **Authority:** Research findings only; no upstream RCF or RCMT contract modifications or promotions
- **Package Location:** [`phase_a_600cell_ensemble/`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble)
- **Primary Executable:** [`ops_phase_a_600cell_ensemble.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/ops_phase_a_600cell_ensemble.py)
- **Reproducibility Manifest:** [`reproducibility_manifest.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/reproducibility_manifest.json)

---

## 1. Executive Summary & Architectural Compliance

This Phase A investigation expands the Operational Phase Space (OPS) domain from isolated or pairwise-coupled finite $X_{40}$ subcomplexes to the **complete 600-cell simplicial complex $K_{600}$**, treating all native $X_{40}$ embeddings as overlapping diagnostic views into one shared parent complex.

All constraints of Section 2 and Section 13 are strictly enforced:
1. **Upstream Preservation:** Upstream [`rcf/`](file:///C:/Users/blaur/OneDrive/Desktop/theory/rcf) (`HEAD: c419353214ee83d83376747064912544aee257b9`) and [`rcmt/`](file:///C:/Users/blaur/OneDrive/Desktop/theory/rcmt) (`HEAD: 842669de01485ab018bbc910939cdb988ae3f6df`) remain untouched with clean working trees.
2. **Repository Geometry & Pure Adjacency Derivation:** Operational structures, simplices, axial geodesics, $X_{40}$ carriers, automorphisms, dual incidences, coboundary operators, and belt loops are derived directly from native adjacency and incidence, cross-verified via exact combinatorial graph isomorphisms between [`SixHundredCell`](file:///C:/Users/blaur/OneDrive/Desktop/theory/rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py#L152-L218), [`600cell_adjacency.txt`](file:///C:/Users/blaur/OneDrive/Desktop/theory/rcf/src/existing_python/600cell_adjacency.txt), and [`120cell_adjacency.txt`](file:///C:/Users/blaur/OneDrive/Desktop/theory/rcf/src/existing_python/120cell_adjacency.txt). Vertex coordinates are used exclusively for independent verification (e.g., orthogonal determinant signs) and exact projection figures.
3. **Unrestricted Static Parent Domain:** Axial vertices are retained in $K_{600}$; triangle flatness is **not** imposed; and no LCO scoring, memory policies, dynamical recruitment, quaternionic dynamics, or downstream SMG/physical interpretations are introduced.

---

## 2. Task A1 — Independent $X_{40}$ Ensemble Reconstruction

### 2.1 Adjacency-Only Link-Antipode Tracing & Ensemble Enumeration

For every directed primal edge $a \to b$ in $K_{600}$ ($120$ vertices of degree $12 \implies 1{,}440$ directed seeds):
1. Construct the induced link graph $G(N(b))$ on the $12$ neighbors of $b$ (an icosahedral graph of diameter $3$).
2. Locate all vertices $c \in N(b)$ at shortest-path distance $d_{G(N(b))}(a, c) = 3$. Across all $1{,}440$ seeds and all steps, $c$ is **strictly unique**.
3. Advance $b \to c$ until closure; canonicalize cycles up to cyclic rotation and reversal.
4. For each canonical axial cycle $D$ and center vertex $v \in D$, compute:
   $$B(v, D) = N(v) \setminus D, \qquad V_X(v, D) = N[B(v, D)] \setminus D$$
   and take all induced $K_{600}$ simplices on $V_X(v, D)$, canonicalizing carriers by sorted vertex tuple.

| Task A1 Verification Metric | Verified Result | Notes |
| :--- | :---: | :--- |
| Directed-edge seeds $(a \to b)$ | **1,440** | $120 \times 12$, zero exceptions |
| Distinct unoriented axial cycles $D$ | **72** | Uniformly traced by $20$ directed seeds each ($10$ shifts $\times 2$ orientations) |
| Axial cycle length & chord count | **Length 10, 0 chords** | All $72$ are strictly **isometric geodesics** in $K_{600}$ ($d_{K_{600}}(u,w) = d_D(u,w)$) |
| Parent simplex coverage by axial cycles | **6 per vertex, 1 per edge** | The $72$ axial decagons partition $E(K_{600})$ into $72$ edge-disjoint $10$-cycles |
| Center-and-cycle combinations $(v, D)$ | **720** | $72 \text{ cycles} \times 10 \text{ vertices/cycle}$ |
| Distinct $X_{40}$ vertex sets $V_X(v, D)$ | **720** | Every $(v, D)$ produces a distinct $40$-vertex carrier |
| Route multiplicity from $(v, D)$ pairs | **1** (uniform) | Bijective correspondence $(v, D) \leftrightarrow V_X(v, D)$ |
| Route multiplicity from directed seeds | **2** (uniform) | Each $V_X(v, D)$ arises from $(v \to d_-)$ and $(v \to d_+)$ where $N(v)\cap D = \{d_-, d_+\}$ |
| Induced simplex counts $(|V|, |E|, |T|, |\text{Tet}|)$ | **(40, 160, 200, 80)** | Identical across all $720 / 720$ embeddings ($\chi = 0$) |
| Binary cohomology $\dim_{\mathbb{F}_2} H^*(X_{40}; \mathbb{F}_2)$ | **(1, 1, 0, 0)** | $\dim H^0 = 1, \dim H^1 = 1, \dim H^2 = 0, \dim H^3 = 0$ for all $720 / 720$ |
| Construction exceptions | **0** | Verified identically on both `SixHundredCell` and `600cell_adjacency.txt` |

### 2.2 Exact Punctured 2-Ball Theorem ($V_X(v, D) = B_2(v) \setminus D$)

In $K_{600}$ (diameter $5$), the distance-shell sizes around every vertex $v$ are $(1, 12, 32, 42, 32, 1)$, so the closed two-hop graph ball $B_2(v) = \{w \in V(K_{600}) : d_{K_{600}}(v, w) \le 2\}$ contains exactly $1 + 12 + 32 = 45$ vertices. Because $D$ is an isometric geodesic $10$-cycle passing through $v$, $D \cap B_2(v) = \{d_{--}, d_-, v, d_+, d_{++}\}$ is a $5$-vertex diametral geodesic arc. Across all $720$ embeddings, exact set equality holds:
$$V_X(v, D) = N[B(v, D)] \setminus D = B_2(v) \setminus D = B_2(v) \setminus \{d_{--}, d_-, v, d_+, d_{++}\}.$$
Geometrically, $B_2(v)$ is a discrete $3$-ball of $45$ vertices and $X_{40}(v, D)$ is obtained by drilling out the $5$-vertex axial diameter $D \cap B_2(v)$, yielding a discrete solid torus ($|V| = 45 - 5 = 40$, $H^1(X_{40}; \mathbb{F}_2) \cong \mathbb{F}_2$).

See [`figures/fig1_x40_embedded_in_600cell.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/figures/fig1_x40_embedded_in_600cell.png) and [`data/canonical_axial_cycles_and_x40_ensemble.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/canonical_axial_cycles_and_x40_ensemble.json).

---

## 3. Task A2 — Ensemble Incidence, Overlap Classification, and Non-Partitionability

### 3.1 Uniform Parent Simplex Participation Multiplicities

Let $I_0 \in \{0,1\}^{720 \times 120}$, $I_1 \in \{0,1\}^{720 \times 720}$, $I_2 \in \{0,1\}^{720 \times 1200}$, and $I_3 \in \{0,1\}^{720 \times 600}$ denote the ensemble-to-parent simplex incidence matrices ([`data/ensemble_incidence_and_overlap.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/ensemble_incidence_and_overlap.npz)). Column sums are **strictly uniform** at every dimension:

| Simplex Dimension $k$ | Parent Count $N_k$ | Per-$X_{40}$ Count $n_k$ | Participation Multiplicity per Parent Simplex | Ensemble Density $n_k / N_k$ |
| :--- | :---: | :---: | :---: | :---: |
| $0$-simplices (Vertices) | $120$ | $40$ | **240** (uniform across all $120$ vertices) | $1/3 \approx 33.33\%$ |
| $1$-simplices (Edges) | $720$ | $160$ | **160** (uniform across all $720$ edges) | $2/9 \approx 22.22\%$ |
| $2$-simplices (Triangles) | $1,200$ | $200$ | **120** (uniform across all $1,200$ triangles) | $1/6 \approx 16.67\%$ |
| $3$-simplices (Tetrahedra) | $600$ | $80$ | **96** (uniform across all $600$ tetrahedra) | $2/15 \approx 13.33\%$ |

### 3.2 Pairwise Overlap Distributions & Relational Isomorphism Classification

Across all $\binom{720}{2} = 258{,}840$ unordered carrier pairs $\{X_i, X_j\}$, pairwise overlaps $O_k = I_k I_k^T$ take $21$ distinct values on vertices, $29$ on edges, $27$ on triangles, and $18$ on tetrahedra:
- **Vertex overlaps $|V_i \cap V_j|$:** `0: 10,080`, `1: 18,000`, `5: 10,800`, `6: 21,600`, `7: 10,800`, `9: 7,200`, `10: 15,120`, `11: 3,600`, `12: 21,600`, `13: 7,200`, `14: 28,800`, `16: 7,200`, `17: 18,000`, `18: 14,400`, `19: 18,000`, `20: 15,120`, `21: 3,600`, `26: 14,400`, `27: 10,800`, `30: 720`, `36: 1,800`.
- **Simplex-cardinality vs. relational isomorphism vs. ambient symmetry orbits:**
  - The $258{,}840$ unordered pairs partition into **43 ambient $\text{Aut}(K_{600})$ pair-orbits**.
  - They realize **35 distinct relational (simplicial/graph) isomorphism classes** of induced intersection subcomplexes $X_i \cap X_j$, and **33 distinct simplex-cardinality tuples** $(|V|, |E|, |T|, |\text{Tet}|)$.
  - **Every non-empty intersection $X_i \cap X_j$ ($34$ classes) is connected** ($\dim_{\mathbb{F}_2} H^0 = 1$).
  - **Crucial Structural Splits (Cardinality Does Not Determine Isomorphism):**
    1. Tuple **`(10, 22, 18, 5)`** ($14{,}400$ pairs) splits into **two non-isomorphic subcomplexes**: Class 9 ($7{,}200$ pairs, internal degree histogram `{2:3, 4:1, 5:2, 6:4}`) and Class 10 ($7{,}200$ pairs, degree histogram `{2:3, 5:4, 6:3}`).
    2. Tuple **`(17, 46, 44, 14)`** ($10{,}800$ pairs) splits into **two non-isomorphic subcomplexes**: Class 17 ($3{,}600$ pairs, degree histogram `{3:4, 5:4, 6:4, 7:4, 8:1}`) and Class 18 ($7{,}200$ pairs, degree histogram `{3:4, 5:6, 6:2, 7:2, 8:3}`).
    3. Tuple **`(18, 49, *, *)`** has identical vertex and edge counts (`V=18, E=49`) across two distinct classes with different higher-simplex closures: `(18, 49, 45, 13)` ($7{,}200$ pairs) vs. `(18, 49, 46, 15)` ($7{,}200$ pairs).
  - **Conversely, Ambient Inequivalence Does Not Imply Intrinsic Non-Isomorphism:** Five intrinsic isomorphism classes each merge multiple distinct $\text{Aut}(K_{600})$ pair-orbits: `(0,0,0,0)` ($4$ orbits: $360+720+1{,}800+7{,}200$), `(1,0,0,0)` ($3$ orbits: $3{,}600+7{,}200+7{,}200$), `(6,9,4,0)` ($2$ orbits: $7{,}200+14{,}400$), `(7,12,6,0)` ($2$ orbits: $3{,}600+7{,}200$), and `(16,50,56,21)` ($2$ orbits: $3{,}600+3{,}600$).
  - **Maximum Overlap Class `(36, 130, 148, 56)` ($1{,}800$ pairs = $120 \times \binom{6}{2}$):** Occurs when two carriers share the **same center vertex $v$** with distinct axial cycles $D_a \ne D_b$. By the punctured 2-ball theorem, $X_{40}(v, D_a) \cap X_{40}(v, D_b) = B_2(v) \setminus (D_a \cup D_b)$ removes two transverse $5$-vertex diameters meeting at $v$ ($9$ vertices total, $45 - 9 = 36$), leaving the complement of a $4$-ray star in a $3$-ball—a **genus-3 handlebody** with verified cohomology $\dim_{\mathbb{F}_2} H^* = (1, 3, 0, 0)$ and $\chi = 36 - 130 + 148 - 56 = -2$.

Complete records of all $35$ isomorphism classes and $43$ pair-orbits are provided in [`data/ensemble_overlap_catalog.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/ensemble_overlap_catalog.json).

### 3.3 Disjointness & Constructive Proof of Non-Partitionability

| Disjointness Criterion | Unordered Disjoint Pairs | Partners per $X_{40}$ | Max Mutually Disjoint Clique Size | Parent Partitionable? |
| :--- | :---: | :---: | :---: | :---: |
| Vertex-disjoint ($V_i \cap V_j = \varnothing$) | **10,080** | $28$ | **2** (e.g., `[0, 519]`) | **No** (despite $120 / 40 = 3$) |
| Edge-disjoint ($E_i \cap E_j = \varnothing$) | **28,080** | $78$ | **2** (e.g., `[0, 355]`) | **No** ($720 / 160 = 4.5 \notin \mathbb{Z}$) |
| Triangle-disjoint ($T_i \cap T_j = \varnothing$) | **28,080** | $78$ | **2** (e.g., `[0, 355]`) | **No** (despite $1200 / 200 = 6$) |
| Tetrahedron-disjoint ($\text{Tet}_i \cap \text{Tet}_j = \varnothing$) | **79,200** | $220$ | **3** (e.g., `[0, 379, 711]`) | **No** ($600 / 80 = 7.5 \notin \mathbb{Z}$) |

**Constructive Proof That $V(K_{600})$ Cannot Be Partitioned Into Three Disjoint $X_{40}$ Carriers:**  
Although $120 = 3 \times 40$ and $10{,}080$ vertex-disjoint pairs exist, for **every** vertex-disjoint pair $\{X_0, X_j\}$ across all $4$ disjoint ambient orbits ($28 = 1 + 2 + 5 + 20$ partners of $X_0$), the $40$-vertex complement $C = V(K_{600}) \setminus (V_0 \cup V_j)$ induces strictly fewer than $160$ edges:
1. Same axial cycle $D$, antipodal center $d_{K_{600}}(v_0, v_j) = 5$ ($360$ pairs, $1$ partner/$X_{40}$): $|E(C)| = \mathbf{90} < 160$.
2. Same axial cycle $D$, $d_{K_{600}}(v_0, v_j) = 4$ ($720$ pairs, $2$ partners/$X_{40}$): $|E(C)| = \mathbf{120} < 160$.
3. Distinct axial cycle $D' \ne D$, antipodal center $d_{K_{600}}(v_0, v_j) = 5$ ($1{,}800$ pairs, $5$ partners/$X_{40}$): $|E(C)| = \mathbf{88} < 160$.
4. Distinct axial cycle $D' \ne D$, $d_{K_{600}}(v_0, v_j) = 4$ ($7{,}200$ pairs, $20$ partners/$X_{40}$): $|E(C)| = \mathbf{121} < 160$.

Hence no third $X_{40}$ can ever fit inside $V(K_{600}) \setminus (V_i \cup V_j)$ (see [`figures/fig2_ensemble_overlap_and_partition_obstruction.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/figures/fig2_ensemble_overlap_and_partition_obstruction.png)).

---

## 4. Task A3 — Symmetry, Intrinsic Automorphisms, and Equivariance Obstruction

### 4.1 Explicit Structural Distinctions

To avoid conflating distinct mathematical categories:
- **Simplicial Complex:** $K_{600}$ ($120$ vertices, $720$ edges, $1{,}200$ triangles, $600$ tetrahedra) and each induced subcomplex $X_{40} \subset K_{600}$ ($40, 160, 200, 80$).
- **Symmetry Group Acting on a Complex:** Combinatorial automorphism group $G = \text{Aut}(K_{600}) \cong W(H_4)$ of order $14{,}400$ (enumerated purely from $4$-clique flag propagation across shared triangular faces, splitting into $7{,}200$ proper rotations $G^+ \cong W^+(H_4)$ and $7{,}200$ reflections), and the intrinsic graph automorphism group $\text{Aut}(X_{40})$ of order $20$.
- **Orbit of Embedded Subcomplexes:** The $720$-element ensemble $\mathcal{E}_{720} = \{X_{40}^{(0)}, \dots, X_{40}^{(719)}\}$ as a transitive $G$-set.
- **Algebraic Subgroups / Cosets:** Unit icosians $2I \subset SU(2)$ ($120$ elements) where axial cycles passing through the identity correspond to order-$10$ cyclic subgroups $D_{10} \subset 2I$, and $\mathcal{E}_{720} \cong G / \text{Stab}_G(X_{40}^{(0)})$ as a left-coset space of $W(H_4)$ (which is **not** a group because $\text{Stab}_G(X_{40}^{(0)})$ is not normal in $G$).

### 4.2 Verified Orbit, Stabilizer, and Extension Properties

1. **Single Transitive Orbit:** $\mathcal{E}_{720}$ forms **one single orbit** of size $720$ under the full group $\text{Aut}(K_{600})$ ($14{,}400$) **and** remains a single transitive orbit of size $720$ under the orientation-preserving subgroup $\text{Aut}^+(K_{600})$ ($7{,}200$).
2. **Stabilizers of Representative $X_{40}^{(0)}$:**
   - Setwise stabilizer in $\text{Aut}(K_{600})$: $|\text{Stab}_G(X_{40}^{(0)})| = 14{,}400 / 720 = \mathbf{20}$ ($\cong D_5 \times \mathbb{Z}_2 \cong D_{10}$), with $|\text{Stab}_{G^+}(X_{40}^{(0)})| = 10$ ($\cong D_5$).
   - Pointwise stabilizer in $\text{Aut}(K_{600})$: $|\text{Stab}_{\text{pw}}(X_{40}^{(0)})| = \mathbf{1}$ (every non-identity parent automorphism moves at least one vertex of $X_{40}^{(0)}$).
3. **Intrinsic Automorphism Group & Complete Extension:** Purely intrinsic graph automorphism search on $X_{40}^{(0)}$ yields $|\text{Aut}(X_{40}^{(0)})| = \mathbf{20}$ (partitioning its $40$ vertices into four $10$-vertex orbits of internal degrees $10, 9, 7, 6$). **Every intrinsic automorphism (`20 / 20`) extends uniquely to a parent automorphism in $\text{Aut}(K_{600})$.**

### 4.3 Cardinality Trap & Equivariant Correspondence Theorem

Both $\mathcal{E}_{720}$ and the primal edge set $E(K_{600})$ (as well as the dual pentagonal face set $F(K_{120}^*)$) have cardinality **$720$** and are transitive $G$-sets with point stabilizers of order **$20$**. However, two transitive $G$-sets $X, Y$ admit a $G$-equivariant bijection **if and only if** their point stabilizers are conjugate subgroups in $G$:
- Every element of $\text{Stab}_G(X_{40}(v, D))$ fixes the center vertex $v$ and its antipode $-v$: $|\text{Fix}_{V(K_{600})}(\text{Stab}_G(X_{40}))| = \mathbf{2}$ (for $X_{40}^{(0)}$, vertices `{11, 108}`).
- Every edge stabilizer $\text{Stab}_G(e)$ contains endpoint-swapping symmetries and fixes **zero** parent vertices: $|\text{Fix}_{V(K_{600})}(\text{Stab}_G(e))| = \mathbf{0}$.

Because conjugation in $\text{Aut}(K_{600})$ (and even in $\text{Sym}(V_{120})$) preserves the number of fixed points on $V(K_{600})$, **$\text{Stab}_G(X_{40})$ and $\text{Stab}_G(e)$ are non-conjugate**. Therefore:
> **Theorem (No Edge/Pentagon Equivariant Bijection):** Despite $|\mathcal{E}_{720}| = |E(K_{600})| = |F(K_{120}^*)| = 720$, **no $\text{Aut}(K_{600})$-equivariant bijection exists** between the $X_{40}$ ensemble and primal edges or dual pentagonal faces.

Conversely, $\text{Stab}_G(X_{40}(v, D)) = \text{Stab}_G(v, D)$ yields **exact, verified $\text{Aut}(K_{600})$-equivariant bijections** between $\mathcal{E}_{720}$ and:
1. **Pointed axial cycles** $\{(v, D) : v \in D\}$ ($72 \times 10 = 720$),
2. **Vertex-link antipodal pairs** $\{(v, \{d_-, d_+\}) : d_{G(N(v))}(d_-, d_+) = 3\}$ ($120 \times 6 = 720$),
3. **Opposite pentagonal face pairs of dual dodecahedral 3-cells** $\{(c^*, \{f_-^*, f_+^*\})\}$ ($120 \times 6 = 720$).

---

## 5. Task A4 — Exact Combinatorial Dual ($K_{120}^*$)

Derived strictly from native simplex incidence in [`ops_phase_a_600cell_ensemble.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/ops_phase_a_600cell_ensemble.py) and exported in [`data/primal_to_dual_mapping.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/primal_to_dual_mapping.json):

| Primal $K_{600}$ Simplex | Count | Dual $K_{120}^*$ Cell | Count | Verified Combinatorial Incidence Structure |
| :--- | :---: | :--- | :---: | :--- |
| Tetrahedron ($\tau$) | $600$ | Dual Vertex ($\tau^*$) | $600$ | Uniform degree **$4$** in dual $1$-skeleton ($4$ boundary triangles per $\tau$) |
| Triangle ($t$) | $1,200$ | Dual Edge ($t^*$) | $1,200$ | Each $t$ is shared by **exactly $2$** primal tetrahedra ($\tau_0^*, \tau_1^*$) |
| Edge ($e$) | $720$ | Pentagonal Face ($e^*$) | $720$ | Each $e$ is incident to **$5$** triangles and **$5$** tetrahedra forming a unique $5$-cycle; **$3$** faces meet at each dual edge |
| Vertex ($v$) | $120$ | Dodecahedral $3$-Cell ($v^*$) | $120$ | Each $v^*$ has **$20$** dual vertices, **$30$** internal degree-$3$ dual edges, **$12$** pentagonal faces ($\chi(\partial v^*) = 2$); **$2$** cells share each face |

Global dual Euler characteristic: $\chi(K_{120}^*) = 600 - 1200 + 720 - 120 = 0$. Purely combinatorial $5$-cycle angle propagation verifies an **exact $600$-vertex graph isomorphism** between the derived dual $1$-skeleton and repository [`120cell_adjacency.txt`](file:///C:/Users/blaur/OneDrive/Desktop/theory/rcf/src/existing_python/120cell_adjacency.txt).

---

## 6. Task A5 — Binary Transport, Coboundary Operators, and Dual Curvature Closure

For binary central-sign edge transport $a \in C^1(K_{600}; \mathbb{F}_2) \cong \mathbb{F}_2^{720}$ ($0 \leftrightarrow +I$, $1 \leftrightarrow -I$), the $\mathbb{F}_2$ coboundary complex
$$C^0(\mathbb{F}_2^{120}) \xrightarrow{D_0} C^1(\mathbb{F}_2^{720}) \xrightarrow{D_1} C^2(\mathbb{F}_2^{1200}) \xrightarrow{D_2} C^3(\mathbb{F}_2^{600})$$
satisfies $D_1 D_0 = 0 \pmod 2$ and $D_2 D_1 = 0 \pmod 2$, with verified exact dimensions:

| Operator | Matrix Shape | $\text{rank}_{\mathbb{F}_2}$ | $\dim_{\mathbb{F}_2} \ker$ | Resulting Cohomology Dimension |
| :--- | :---: | :---: | :---: | :--- |
| $D_0$ | $720 \times 120$ | **119** | **1** | $\dim H^0(K_{600}; \mathbb{F}_2) = 1$ |
| $D_1$ | $1200 \times 720$ | **601** | **119** | $\dim H^1(K_{600}; \mathbb{F}_2) = 119 - 119 = \mathbf{0}$ |
| $D_2$ | $600 \times 1200$ | **599** | **601** | $\dim H^2(K_{600}; \mathbb{F}_2) = 601 - 601 = \mathbf{0}$, $\dim H^3 = 600 - 599 = \mathbf{1}$ |

### Dual Curvature Identity & Degree-4 Junction Qualification

1. **Exact Operator Equality ($D_2 \equiv \partial_1^*$):** Entry-by-entry comparison confirms that $D_2 : C^2(K_{600}; \mathbb{F}_2) \to C^3(K_{600}; \mathbb{F}_2)$ is **identically equal** to the dual $1$-chain boundary operator $\partial_1^* : C_1(K_{120}^*; \mathbb{F}_2) \to C_0(K_{120}^*; \mathbb{F}_2)$.
2. **Algebraically Guaranteed Closure vs. Emergent Organization:** For **any** edge assignment $a \in \mathbb{F}_2^{720}$, triangle curvature $f = D_1 a$ maps to a dual edge set $\text{supp}(f^*)$ satisfying $\partial_1^* f^* = D_2 D_1 a = 0 \pmod 2$. Thus every dual vertex has even marked degree ($\in \{0, 2, 4\}$), and because $H^2(K_{600}; \mathbb{F}_2) = 0$, $\text{im}(D_1) = \ker(\partial_1^*) = Z_1(K_{120}^*; \mathbb{F}_2)$—meaning **every** Eulerian subgraph of the dual $120$-cell is realizable by some primal transport $a$ (unique up to the $119$-dimensional gauge subspace $\text{im } D_0$). This closure is an algebraic coboundary identity (discrete Bianchi identity), **not** an emergent dynamical property.
3. **Non-Unique Loop Decomposition at Degree-4 Junctions:** Flipping two opposite edges of primal tetrahedron $\tau_0 = (0, 1, 2, 11)$ (`(0,1)` and `(2,11)`) produces $10$ curved triangles whose dual pentagons meet at dual vertex $\tau_0^*$ with **degree $4$** ($8$ dual vertices of degree $2$, $1$ of degree $4$, $591$ of degree $0$). At $\tau_0^*$, the $4$ incident marked dual edges admit $3$ distinct local pairings ($1$ pair of $5$-cycles vs. $2$ figure-eight $10$-edge trails), proving that marked dual curvature subgraphs do **not** decompose uniquely into simple loops once degree-$4$ junctions occur.

---

## 7. Task A6 — $X_{40}$ Holonomy Diagnostic Mapping & Unresolved Curvature Space

### 7.1 Intrinsic Belt-Loop Matrix $L_{\text{belt}}$ & Cone Curvature Factorization

For every $X_{40}(v, D)$, the two native pentagonal belt loops $\gamma_-(v, D) = \text{Lk}(v, d_-)$ and $\gamma_+(v, D) = \text{Lk}(v, d_+)$ are recoverable **both** from $(v, D)$ and **purely intrinsically** from $X_{40}$ alone (as the two connected components of single-triangle rim edges inside the $10$-vertex internal-degree-$10$ antiprism orbit). Stacking both belt loops for all $720$ carriers gives $L_{\text{belt}} \in \mathbb{F}_2^{1440 \times 720}$ ([`data/coboundary_and_loop_matrices.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/coboundary_and_loop_matrices.npz)):

| Task A6 Diagnostic Property | Verified Value | Mathematical Characterization |
| :--- | :---: | :--- |
| Total loop records (rows of $L_{\text{belt}}$) | **1,440** | $2$ native pentagonal belt loops (`belt_0`, `belt_1`) per $X_{40}$ |
| Distinct loop edge-supports | **720** | Identically the $720$ primal edge-link pentagons $\{\text{Lk}_{K_{600}}(e) : e \in E(K_{600})\}$ |
| Multiplicity of each distinct loop | **2** (uniform) | $\text{Lk}(u, w)$ appears once in $X_{40}(u, D(u,w))$ and once in $X_{40}(w, D(u,w))$ |
| Deduplicated matrix $L_{\text{unique}}$ ($720 \times 720$) | **Symmetric, 5-regular** | $(L_{\text{unique}})_{e, e'} = 1 \iff e \cup e'$ is a primal tetrahedron ($e, e'$ opposite edges) |
| Local frame-sign invariance $L_{\text{belt}} D_0$ | **$0$** ($1440 \times 120$) | Verified algebraically and numerically |
| Curvature factorization $L_{\text{belt}} = W_{\text{belt}} D_1$ | **Exact ($\pmod 2$)** | Each row of $W_{\text{belt}} \in \mathbb{F}_2^{1440 \times 1200}$ sums the $5$-triangle apex-$v$ cone capping that belt loop; hence $h = L_{\text{belt}} a = W_{\text{belt}} f$ |
| $\text{rank}_{\mathbb{F}_2}(L_{\text{belt}})$ | **508** | Strictly less than $\dim(C^1 / \text{im } D_0) = \text{rank}_{\mathbb{F}_2}(D_1) = \mathbf{601}$ |
| Distinguishes all gauge-inequivalent $a$? | **No** | Leaves an exact **93-dimensional** unresolved gauge-inequivalent curvature space |

### 7.2 Characterization of the 93-Dimensional Unresolved Subspace

Because $\text{im}(D_0) \subset \ker(L_{\text{belt}})$ with $\dim \text{im}(D_0) = 119$ and $\dim \ker(L_{\text{belt}}) = 720 - 508 = 212$, the quotient space of **non-flat, gauge-inequivalent central-sign transport configurations with trivial holonomy ($h = L_{\text{belt}} a = 0$) on every pentagonal belt loop of every $X_{40}$** has exact dimension:
$$\dim_{\mathbb{F}_2}\!\left(\frac{\ker(L_{\text{belt}})}{\text{im}(D_0)}\right) = 212 - 119 = 601 - 508 = \mathbf{93}.$$
- **Explicit Witness (`12` Primal Edges, `60` Curved Triangles):** Imposing a $119$-edge spanning-tree gauge condition yields an explicit $93 \times 720$ basis of $\ker(L_{\text{belt}}) \oplus_{\text{gauge}} 0$ whose $93$ curvature vectors $D_1 a$ are linearly independent over $\mathbb{F}_2$. Its minimum-weight basis witness flips $12$ vertex-disjoint edges forming a $24$-vertex matching (`(3,5), (4,6), (11,12), (19,33), (27,41), (28,42), (37,54), (38,55), (43,74), (58,93), (66,101), (67,102)`), producing $|D_1 a| = 60$ curved triangles while every belt loop in $K_{600}$ reads $h = 0$.
- **Invariance Across Extended Coaxial Loop Families:** Appending all Shell-$C_1$ collar pentagons ($1{,}440$ rows), all antiprism cross-belt $10$-cycles ($720$ rows), all Shell-$C_2$ degree-$7$ $10$-cycles ($720$ rows), and all $72$ axial $10$-cycles leaves the $\mathbb{F}_2$ rank unchanged at **$508$**. Even appending **all $18{,}000$ $C_5$-rotationally-invariant $1$-cycles** across all $720$ $X_{40}$ carriers reaches rank **$585 / 601$** ($16$ unresolved dimensions). Full $601$-dimensional resolution requires reading non-$C_5$-symmetric local $3$-cycles (individual triangle curvatures $D_1 a$).
- **Homologous Loop Divergence in Non-Flat Parents:** Because $K_{600}$ is not constrained to be flat, $\gamma_-(X_i) + \gamma_+(X_i) = \partial(\text{10-triangle belt cylinder}) \implies h_{2i} \oplus h_{2i+1} = \sum_{t \in \text{cyl}(X_i)} f_t \pmod 2$. Whenever an odd number of curved triangles pierce the belt cylinder of $X_i$, $h_{2i} \ne h_{2i+1}$, confirming that an $X_{40}$ in a curved parent **cannot** be reduced to a single scalar twist bit.

---

## 8. Task A7 — Single-Edge Calibration Across All 720 Primal Edges

Repeating the elementary edit $a = e_k$ ($k = 0, \dots, 719$) across all $720$ primal edges yields **one strictly uniform response class** ([`data/single_edge_calibration.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/single_edge_calibration.json), [`figures/fig3_single_edge_primal_dual_calibration.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/figures/fig3_single_edge_primal_dual_calibration.png)):

| Diagnostic Domain | Calibration Metric for Single-Edge Flip $a = e_k$ | Exact Value (Uniform for All $720$ Edges) |
| :--- | :--- | :---: |
| **Primal Simplices** | Changed primal edges | **1** |
| | Changed triangle curvatures ($f_t = 1$) | **5** (the $5$ triangles incident to $e_k$) |
| | Affected primal tetrahedra (containing $e_k$ or $\ge 1$ curved triangle) | **5** (identical $5$-tetrahedron bipyramid around $e_k$) |
| **Primal Ensemble** | $X_{40}$ carriers containing edited edge $e_k$ | **160** |
| | $X_{40}$ carriers containing $\ge 1$ affected triangle | **160** (the **exact same** $160$ carriers, by induced closure) |
| | Multiplicity of curved triangles inside those $160$ $X_{40}$ carriers | **40** ($\times 5$ tris), **50** ($\times 4$ tris), **60** ($\times 3$ tris), **10** ($\times 2$ tris), **0** ($\times 1$ tri) |
| | Changed $L_{\text{belt}}$ holonomy rows / responding $X_{40}$ carriers | **10 rows across 10 distinct $X_{40}$ carriers** |
| | Belt loops flipped per responding $X_{40}$ carrier | **1 of 2** (`h_belt0 != h_belt1` in all $10$ responding carriers!) |
| **Dual $120$-Cell** | Marked dual edges ($f^* = 1$) | **5** (forming $1$ connected simple $5$-cycle) |
| | Match with dual pentagonal face boundary $\partial e_k^*$ | **100% exact match (`720 / 720`)** |
| | Dual vertex degree parity distribution | **5 vertices of degree 2**, **595 vertices of degree 0** (all even) |

> **Calibration Baseline Warning:** One shared primal edge edit simultaneously alters curvature inside **$160$** overlapping $X_{40}$ carriers and flips belt-loop holonomy readouts in **$10$** $X_{40}$ carriers (those whose axial edge is opposite $e_k$ in one of the $5$ incident tetrahedra). Correlated diagnostic shifts of this pattern are static shared-simplex readouts, **not** independent events or dynamical propagation.

---

## 9. Task A8 — Equivalence and Consistency Controls

All four mathematical consistency controls passed with zero discrepancies ([`data/symmetry_and_controls_verification.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/symmetry_and_controls_verification.json)):
1. **Identity Control:** $a = 0 \implies D_1(0) = 0 \in \mathbb{F}_2^{1200}$ and $L_{\text{belt}}(0) = 0 \in \mathbb{F}_2^{1440}$.
2. **Local Frame-Sign Control:** Verified via exact matrix identities ($D_1 D_0 = 0$, $L_{\text{belt}} D_0 = 0$) and $125$ seeded random gauge trials $a' = a \oplus D_0 s$ ($s \in \mathbb{F}_2^{120}$) across zero, single-edge, $12$-edge kernel-witness, and random dense transports: $D_1 a' = D_1 a$ and $L_{\text{belt}} a' = L_{\text{belt}} a$ identically.
3. **Symmetry Control:** Verified across $250$ trials ($50$ parent automorphisms $\Phi \in \text{Aut}(K_{600})$ spanning proper rotations, reflections, and random elements $\times 5$ base transports): pushforward transport $\Phi_* a$ transforms triangle curvature $D_1(\Phi_* a) = \Phi_*(D_1 a)$ and loop readouts $L_{\text{belt}}(\Phi_* a) = \Phi_*(L_{\text{belt}} a)$ with exact equivariance.
4. **Superposition Control:** Verified across $50$ seeded random pairs $(a, b)$ plus two canonical geometric superpositions:
   - *Shared-triangle cancellation:* Flipping `(0,1)` and `(1,2)` on triangle `(0,1,2)` cancels curvature on their shared dual edge ($5 + 5 - 2 = 8$ marked dual edges forming a single $8$-cycle).
   - *Opposite-tetrahedron-edge superposition:* Flipping `(0,1)` and `(2,11)` on tetrahedron `(0,1,2,11)` yields $5 + 5 = 10$ marked dual edges meeting at degree-$4$ dual vertex $\tau_0^*$.

---

## 10. Section 12 Synthesis — Audit Taxonomy, Invariants, Correspondences, and Limitations

### 10.1 Independently Verified Mathematical Results
- Adjacency-only link-antipode tracing on $K_{600}$ yields $72$ chordless isometric $10$-cycles partitioning $E(K_{600})$, and $720$ distinct $X_{40}$ subcomplexes satisfying $V_X(v, D) = B_2(v) \setminus D$, $(|V|,|E|,|T|,|\text{Tet}|) = (40, 160, 200, 80)$, and $\dim_{\mathbb{F}_2} H^*(X_{40}; \mathbb{F}_2) = (1, 1, 0, 0)$.
- Parent simplex participation multiplicities are strictly uniform: $(240, 160, 120, 96)$.
- The $258{,}840$ unordered carrier pairs split into $43$ $\text{Aut}(K_{600})$ orbits, $35$ relational isomorphism classes, and $33$ cardinality tuples; maximum mutually disjoint carrier clique sizes are $(2, 2, 2, 3)$ across $(V, E, T, \text{Tet})$, proving $K_{600}$ cannot be partitioned into disjoint $X_{40}$ carriers.
- $|\text{Aut}(K_{600})| = 14{,}400$; $\mathcal{E}_{720}$ is a single orbit under both $\text{Aut}(K_{600})$ and $\text{Aut}^+(K_{600})$; $|\text{Aut}(X_{40})| = |\text{Stab}_G(X_{40})| = 20$ with $100\%$ unique extension; and **no $\text{Aut}(K_{600})$-equivariant bijection exists** between $\mathcal{E}_{720}$ and $E(K_{600})$ or $F(K_{120}^*)$.
- Native belt loops span $\text{rank}_{\mathbb{F}_2}(L_{\text{belt}}) = 508$ out of $601$ gauge-inequivalent dimensions, leaving an exact $93$-dimensional curved belt-invisible subspace $\ker(L_{\text{belt}}) / \text{im}(D_0)$.
- Single-edge flips form one uniform response class across all $720$ edges: $5$ curved triangles = $\partial e_k^*$ in $K_{120}^*$, $160$ carriers hit, and $10$ carriers experiencing asymmetric $1$-of-$2$ belt-loop flips.

### 10.2 Algebraically Guaranteed Properties
- Coboundary nilpotence $D_1 D_0 = 0$ and $D_2 D_1 = 0$ over $\mathbb{F}_2$.
- Even dual-vertex incidence parity $\partial_1^* f^* = D_2 D_1 a = 0 \pmod 2$ for **all** $a \in C^1(K_{600}; \mathbb{F}_2)$ (discrete Bianchi identity).
- Local frame-sign invariance $L D_0 = 0$ for **any** matrix $L$ whose rows are closed $1$-cycles ($\partial_1 \ell^T = 0 \pmod 2$).
- Binary linearity $D_1(a \oplus b) = D_1 a \oplus D_1 b$ and $L(a \oplus b) = L a \oplus L b$.

### 10.3 Observed Numerical or Combinatorial Regularities
- Cardinality match $|\mathcal{E}_{720}| = |E(K_{600})| = |F(K_{120}^*)| = |\text{distinct belt supports}| = 720$ (shown **not** to be an equivariant isomorphism between $\mathcal{E}_{720}$ and $E(K_{600})$, whereas $|\text{distinct belt supports}| = |E(K_{600})| = 720$ **is** an exact equivariant bijection $e \leftrightarrow \text{Lk}_{K_{600}}(e)$!).
- Powers of the symmetric $5$-regular opposite-edge matrix $L_{\text{unique}}$ over $\mathbb{F}_2$ stabilize in rank at step $3$: $\text{rank}(L_{\text{unique}}^k) = 508, 448, 400, 400, \dots$ for $k = 1, 2, 3, 4, \dots$.
- Every non-empty pairwise carrier intersection $X_i \cap X_j$ ($34/34$ isomorphism classes) is connected, and edge-disjointness coincides identically with triangle-disjointness ($O_1(i,j)=0 \iff O_2(i,j)=0$, $28{,}080$ pairs).

### 10.4 Candidate Invariants Requiring Further Investigation

| Candidate Invariant | Mathematical Definition | Claimed Invariance Class | Status / Open Question |
| :--- | :--- | :--- | :--- |
| **1. Curvature Vector $f = D_1 a$** | $f \in \ker(D_2) \subset \mathbb{F}_2^{1200}$ ($\dim = 601$) | Local frame-sign gauge $a \mapsto a \oplus D_0 s$; equivariant under $\text{Aut}(K_{600})$ | Complete invariant of $\mathbb{Z}_2$ gauge classes on $K_{600}$ because $H^1(K_{600}; \mathbb{F}_2) = 0$. |
| **2. Belt Readout Vector $h = L_{\text{belt}} a$** | $h \in \text{im}(L_{\text{belt}}) \subset \mathbb{F}_2^{1440}$ ($\dim = 508$) | Local frame-sign gauge $a \mapsto a \oplus D_0 s$ **plus** belt-invisible translations $a \mapsto a \oplus z$ ($z \in \ker L_{\text{belt}}$); equivariant under $\text{Aut}(K_{600})$ | Coarse diagnostic invariant; loses the $93$-dimensional subspace $\ker(L_{\text{belt}})/\text{im}(D_0)$. Decomposition of the $93$D module into irreducible $\mathbb{F}_2[W(H_4)]$-summands remains open. |
| **3. Belt-Cylinder Discrepancy $\delta_i(a) = h_{2i} \oplus h_{2i+1}$** | Parity sum of curvature on the $10$-triangle inner belt strip of $X_i$ | Local frame-sign gauge $a \mapsto a \oplus D_0 s$; invariant under intrinsic $\text{Aut}(X_i)$ | Vanishes ($\delta_i = 0$) whenever $X_i$ is locally flat; measures obstruction to assigning a single binary twist bit to $X_i$. |
| **4. Intersection Isomorphism Profile** | Distribution of active carrier pairs across the $35$ isomorphism classes of $X_i \cap X_j$ | Global parent automorphisms $\text{Aut}(K_{600})$ | Static structural classifier for multi-carrier overlap correlations in future phases. |

### 10.5 Information Audit of Proposed Correspondences

| Correspondence | Information Preserved | Information Lost | Information Introduced |
| :--- | :--- | :--- | :--- |
| **$(v, D) \leftrightarrow X_{40}(v, D)$** ($720 \leftrightarrow 720$) | Full $\text{Aut}(K_{600})$ action, center $\{v,-v\}$, axis $D$, belt loops | Axial orientation ($d_- \leftrightarrow d_+$) | Explicit $40$-vertex, $200$-triangle solid-torus subcomplex |
| **Primal $K_{600} \leftrightarrow$ Dual $K_{120}^*$** | Exact poset anti-isomorphism, all incidences, $\text{Aut}(K_{600})$ action, curvature $D_1 a \leftrightarrow f^*$ | None (exact bijection at all $4$ dimensions) | Dual cell interpretation (curvatures as closed dual $1$-chains) |
| **Gauge class $[a] \mapsto f = D_1 a$** | Complete gauge-inequivalent central-sign transport ($601$ bits) | $119$ bits of pure vertex frame-sign gauge $D_0 s$ | Explicit localization onto $1{,}200$ primal triangles / dual edges |
| **Curvature $f \mapsto h = W_{\text{belt}} f = L_{\text{belt}} a$** | $508$ bits of $C_5$-coaxial cone-averaged curvature | **$93$ bits** of belt-invisible curvature $\ker(L_{\text{belt}})/\text{im}(D_0)$ | $2\times$ ensemble redundancy ($1{,}440$ rows from $720$ edge-link supports) |

### 10.6 Unresolved Questions & Scope Limitations
1. **Algebraic Decomposition of the $93$D Kernel:** While we constructed an explicit $93$-element gauge-fixed basis and $12$-edge witness for $\ker(L_{\text{belt}})/\text{im}(D_0)$ (splitting into $52$ antipodal-even and $41$ antipodal-odd classes), its exact decomposition into irreducible modular representations of $W(H_4)$ over $\mathbb{F}_2$ has not yet been classified.
2. **Non-Abelian Transport:** Binary coboundary linearity ($D_1(a+b) = D_1 a + D_1 b$) and $H^1(K_{600}; \mathbb{F}_2) = 0$ apply strictly to central signs $\{\pm I\} \cong \mathbb{F}_2$; general non-abelian $SU(2)$ or $SO(4)$ connections on $K_{600}$ do not obey additive superposition and may exhibit non-abelian holonomy phenomena outside Phase A's scope.
3. **No Dynamical Inference:** Static overlap multiplicities, non-partitionability, and dual pentagon closure do **not** establish dynamical stability, LCO barrier behavior, or persistence; those questions belong strictly to subsequent audited phases.

---

## 11. Deliverables Manifest & Execution Instructions

All 10 deliverables reside in [`phase_a_600cell_ensemble/`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble):
1. **Verification Script:** [`ops_phase_a_600cell_ensemble.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/ops_phase_a_600cell_ensemble.py)
2. **Research Report:** [`OPS_Phase_A_Complete_600Cell_Ensemble_Report.md`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/OPS_Phase_A_Complete_600Cell_Ensemble_Report.md)
3. **Axial-Cycle & $X_{40}$ Records:** [`data/canonical_axial_cycles_and_x40_ensemble.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/canonical_axial_cycles_and_x40_ensemble.json)
4. **Parent Simplex Incidence:** [`data/parent_simplex_incidence.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/parent_simplex_incidence.npz), [`data/parent_simplex_summary.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/parent_simplex_summary.json)
5. **Ensemble Incidence & Overlaps:** [`data/ensemble_incidence_and_overlap.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/ensemble_incidence_and_overlap.npz), [`data/ensemble_overlap_catalog.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/ensemble_overlap_catalog.json)
6. **Primal-to-Dual Mapping:** [`data/primal_to_dual_incidence.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/primal_to_dual_incidence.npz), [`data/primal_to_dual_mapping.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/primal_to_dual_mapping.json)
7. **Coboundary & Loop Matrices:** [`data/coboundary_and_loop_matrices.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/coboundary_and_loop_matrices.npz), [`data/loop_diagnostic_summary.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/loop_diagnostic_summary.json)
8. **Single-Edge Calibration:** [`data/single_edge_calibration.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/single_edge_calibration.json), [`data/single_edge_response_matrices.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/single_edge_response_matrices.npz)
9. **Symmetry & Controls:** [`data/symmetry_and_controls_verification.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/symmetry_and_controls_verification.json), [`data/automorphism_group_summary.npz`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/data/automorphism_group_summary.npz)
10. **Reproducibility Manifest & Figures:** [`reproducibility_manifest.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/reproducibility_manifest.json), [`figures/fig1_x40_embedded_in_600cell.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/figures/fig1_x40_embedded_in_600cell.png), [`figures/fig2_ensemble_overlap_and_partition_obstruction.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/figures/fig2_ensemble_overlap_and_partition_obstruction.png), [`figures/fig3_single_edge_primal_dual_calibration.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/figures/fig3_single_edge_primal_dual_calibration.png)

### Reproduction Command
```powershell
C:\Users\blaur\anaconda3\envs\glyphnet\python.exe C:\Users\blaur\OneDrive\Desktop\theory\projects\OPS\ops-antigrav\research\phase_a_600cell_ensemble\ops_phase_a_600cell_ensemble.py
```
