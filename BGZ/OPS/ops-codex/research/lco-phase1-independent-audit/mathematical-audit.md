# Independent mathematical audit

`S/` denotes the source package defined in README. All statements below concern supplied reciprocal orthogonal transports and unit modes, not physical dynamics.

## Single-counted constraints and event scope

For edge (e=(u,v)), let \(\ell_e=1-m_v^TU_{vu}m_u\). Reciprocity gives the same scalar at either endpoint. For a supplied event, \(E_{aff}\) is the union of written transports and edges incident to written modes. Then

\[
B=\sum_{e\in E_{aff}}\max(0,-\Delta\ell_e),\quad
R=\sum_{e\in E_{aff}}\max(0,\Delta\ell_e),\quad
\Delta L=R-B.
\]

**Derived and independently verified.** This is an identity, not a conservation law or acceptance condition. \(B\) and \(R\) describe changes in identified constraints. All endpoints of affected edges must enter the affected vertex-score region; summing their unnormalized incident mismatch changes gives \(2\Delta L\). Calculating their variances may additionally require unchanged edges and their far endpoints, up to two hops from a single mode write. The initiating score can omit these collateral score changes.

Source: `S/lco_foundations/proposal_evaluator.py:287–437`. Across all eight reproduced result sets, independent direct matrix/vector arithmetic agrees on 16,658 evaluations, maximum absolute scalar difference \(8.53\times10^{-14}\); affected sets also agree. See `results/numeric_check_summary.json`. This does not prove correctness for arbitrary invalid proposals or every alternative mismatch primitive.

Path accounting obeys \(\sum_t(R_t-B_t)=L_{end}-L_{start}\). Separately accumulated \(B,R\) can exceed endpoint values. Carbon’s path helper reports relational quantities only; an explicit memory-only change can correctly have relational \(B=R=0\) while changing memory mismatch by 1. It cannot be cited as a total-with-memory path-cost calculation.

## Correct affected-region scaling

Set \(a=1-\cos\theta\). All initially aligned neighbors are held fixed; memory contributes a zero dummy slot. The focal vertex has degree \(k\). Its post-rotation B1 score is

\[
C_v=\frac{ka}{k+1}+\frac{ka^2}{(k+1)^2}.
\]

If each of its \(k\) affected neighbors also has degree \(k\), each gets one mismatch \(a\) and \(k\) zero slots. Its score increase is \(a/(k+1)+ka^2/(k+1)^2\). Therefore

\[
\boxed{\Delta C_{aff}=\frac{k}{k+1}(2a+a^2)\longrightarrow2a+a^2.}
\]

At 90°, \(a=1\), so the exact answer is \(3k/(k+1)\), tending to **3**, not 2. At \(k=48\), it is \(144/49=2.9387755102\). The quadratic contribution of all affected neighbors survives the large-degree limit even though the focal vertex’s own variance vanishes.

For a simple star with degree-one leaves instead,

\[
\Delta C_{aff}=\frac{ka}{k+1}+\frac{ka^2}{(k+1)^2}+k\left(\frac a2+\frac{a^2}4\right).
\]

Resolved \(\Delta L=ka\) remains extensive. Which affected score scales extensively depends on neighbor degrees; neither formula establishes a universal structural resistance law.

**Discrepancy traced:** `S/LCO_Phase1_Foundations_Research_Report.md:22,127` and `S/lco_foundations/fixtures_ab.py:152` give the wrong limit \(2a\); the report’s note at line 89 gives the correct 90° limit 3. The numeric fixture data are correct. `S/run_phase1_lco_research.py:100` plots those correct values with an incorrect “→2” legend. All seven degrees and 37 angles were replayed; independently derived laws are in `results/corrected_scaling.json`.

## Moment sufficiency and its limit

For fixed transported omitted unit vectors \(r_i\), define \(k,\ r=\sum_i r_i,\ Q=\sum_i r_i r_i^T\). Direct expansion gives

\[
L(m)=k-m\cdot r,\qquad
\sum_i\ell_i(m)^2=k-2m\cdot r+m^TQm.
\]

Thus \((k,r)\) preserves absolute total/mean mismatch; \((k,r,Q)\) also preserves population variance for a focal candidate against these fixed vectors. The memory term and original denominator can be appended algebraically without replacing all omitted terms by one slot.

**Counterexample:** four compass vectors and their common 45° rotation have the same \(k=4,r=0,Q=2I\). For focal east→north, both have unchanged total mismatch 4, squared sum 6 and variance 1/2, but

| Omitted vectors | B | R |
|---|---:|---:|
| Compass | 2 | 2 |
| Rotated compass | \(\sqrt2\) | \(\sqrt2\) |

Consequently even second moments cannot recover \(B,R\), per-edge maxima, tail distributions or individual constraint histories. Adding one identical retained north neighbor makes \(\Delta L=-1\) in both cases. Carbon’s bounded-collateral policy at \(R\le1.5\) rejects the compass case and accepts the rotated case. This is a concrete acceptance disagreement at the same first two omitted moments, not merely an error in a scalar approximation. See `results/same_moments_different_acceptance.json`.

The report’s claims that collateral resistance “requires” a second moment (`S/...Research_Report.md:31,143`) are too weak if read as a sufficiency claim: a second moment suffices for dispersion, but does not suffice for collateral resistance. Focal moment sufficiency also does not certify complete affected-neighborhood scores or future evolution of omitted nodes.

## Hidden cluster and collective reorientation

The D3 coarse chain has two pinned visible neighbors. Twelve hidden neighbors give frozen focal cost \(2+12=14\). A floating hidden clique can uniformly follow the focal mode with zero internal or focal-hidden mismatch, leaving cost 2. With one visible east tether per hidden node and focal north, every hidden node can take the bisector. All hidden internal edges remain perfect; each hidden node contributes \(2-\sqrt2\). The exact total is

\[
2+12(2-\sqrt2)=9.0294372515.
\]

This is also a global minimum for that pinned endpoint problem: each branch’s pair of external dot products is bounded by \(\sqrt2\), and nonnegative internal mismatch cannot improve the bound. It is not a certificate of a sequence of locally accepted initiating events. The source helper externally pins the focal mode and relaxes a supplied free set toward total-mismatch accommodation (`S/lco_foundations/fixtures_cd.py:20–55,447–500`).

Cross-links can resist deformation but do not anchor collective orientation. On identity or central-sign transports, a common orthogonal rotation preserves every edge mismatch, including on a frustrated cycle. A frustration floor in **absolute** mismatch does not by itself create positive **incremental** cost for a collective rotation. The report’s mandatory answer 3 (`S/...Research_Report.md:131–132`) needs that distinction. On a coherent, memory-free state, strict descent cannot initiate a positive-cost single-site deformation; a zero-cost collective endpoint also fails a strict-descent gate. Endpoint accommodation alone proves neither local initiation nor reachability.

## Frame covariance versus equivalence certification

For true frame changes, \(m'_v=Q_vm_v,\ H'_v=Q_vH_v,\ U'_{vu}=Q_vU_{vu}Q_u^T\) preserves all relevant dot products. Independent QR-generated local frames on W1–W5 preserve tested diagnostics within \(5.33\times10^{-15}\); arbitrary relabeling/reordering gives zero measured differences. These are covariance checks.

The separate `check_representational_equivalence` function is not an exact general certificate. Its Gram matrices and individual loop spectra do not enforce simultaneous conjugacy of multiple loop operators (`S/lco_foundations/state.py:505–666`). The two-vertex, three-parallel-constraint counterexample in `results/gauge_equivalence_false_positive.json` uses identity, \(R(\pi/2)\), and \(R(\pm\pi/3)\), all fixing the occupied mode. The checker returns equivalent. Yet the traces of the two loop operators’ product are \(1-\sqrt3\) and \(1+\sqrt3\), which cannot be related by simultaneous conjugation. Parallel constraints are expressly supported by the subject state model. This defect concerns the general equivalence flag; it does not invalidate genuine frame covariance or change the scored mismatch values.
