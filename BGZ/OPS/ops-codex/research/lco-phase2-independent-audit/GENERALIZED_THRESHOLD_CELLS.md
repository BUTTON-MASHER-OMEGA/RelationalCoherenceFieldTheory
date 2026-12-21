# Generalized threshold cells

## Right-angle count family

One focal mode begins east. It has one upstream relation, p initially east downstream relations, q initially west relations, and g north guide relations. The proposal copies a local guide, so g≥1. Gamma is zero but the B1 zero-memory slot remains. There are n=p+q+g+2 slots. Define

\[
F(S,T;n)=\frac{S+T}{n}-\frac{S^2}{n^2},
\]

where S is the mismatch sum and T the squared-mismatch sum. For an east→north focal write:

\[
\Delta C_{skip}=F(p+q+1,p+q+1;n)-F(2q+g,4q+g;n),
\]

\[
\Delta C_{commit}=F(p+q,p+q;n)-F(2q+g+1,4q+g+1;n).
\]

The enabled event has B=q+g+1, R=p and ΔL=p−q−g−1. Conditional threshold enablement requires `ΔC_skip >= −tol` and `ΔC_commit < −tol`. These are derived formulas, independently checked against direct state calculations for p=0..8, q=0..4 and g=1..4.

Among those 180 cells, 163 are not enabled, eight are enabled and net resolving, and nine are enabled and net generating. There is **no enabled balanced cell in this restricted right-angle integer family**. The result is an existence/count classification on the declared grid, not the frequency of naturally occurring receiving states.

For p=4,q=1,g=1, the formulas give +.078125 and **−.140625**, B=3,R=4,ΔL=1. They expose the report’s incorrect −.171875 without changing the qualitative threshold conclusion.

## General orientations and mismatch magnitudes

For a focal angle θ changing to β, each fixed neighbor at angle φ contributes

\[
\ell_{old}=1-\cos(\theta-\phi),\quad
\ell_{new}=1-\cos(\beta-\phi),\quad
\Delta\ell=\cos(\theta-\phi)-\cos(\beta-\phi).
\]

Sum these changes once per relation for B/R/ΔL, and their old/new sums and squares for F. This treats upstream, downstream, guide and formerly frustrated directions independently without adding an amplification coefficient or scoring term. The angular probes vary incoming angle, guide/candidate angle, downstream misalignment and the q-group’s initial mismatch. A label such as “frustrated group” is not a claim of antipodality once its angle is varied.

`C_threshold_angles.json` retains 34 one-factor probes. `C_balanced_boundary_search.json` solves the net-zero condition analytically for the upstream angle on a bounded count/angle grid, then checks both score margins. It stops after four qualifying examples and is not an exhaustive frequency survey. A cell test specifies an incoming state; by itself it does not show an upstream seed is admissible.

## Fully embedded balanced and signed witnesses

To close that gap, a complete fixed tree embeds a receiver with p=0,q=1,g=1, a 60° q-neighbor and a 150° guide. Its upstream vertex has six aligned relations including the receiver, two west pads and one north guide. All transports are identity; there are 12 vertices and 11 edges.

The upstream candidate turns 30° via a local north-neighbor interpolation. It is accepted under P1 and increases total mismatch by **.03589838**. The receiver then copies its 150° guide:

- Skip predecessor: ΔC=+.14899841, rejected.
- Commit predecessor: ΔC=−.125, accepted.
- B=R=1.86602540; ΔL=0 within floating-point precision.
- The previously unaffected receiver–q relation increases by .5. Its incoming relation also worsens, while the guide relation resolves.

Changing the upstream angle by −.001 radians gives an accepted secondary ΔL=+.00136534; changing it by +.001 gives ΔL=−.00136671. Both upstream seeds remain admissible and net generating, and both receiver skip branches remain rejected with the same margin. These three witnesses supply complete causal examples on the generating side, the balanced boundary and the resolving side, without changing graph topology, score or event class. Source-evaluator crosschecks confirm the new fixtures’ seed and receiver scores.

The covariant seed interpolation coefficient is `tan(theta)/(1+tan(theta))`; the receiver uses guide-copy alpha=1. No collective event or externally chosen best event is required. Results are in `C_embedded_zero_and_signed_witnesses.json`.

The balanced surface need not be open as a **zero-net-change** condition. Its acceptance/rejection margins are strict, so neighboring parameter values preserve enablement while changing the sign of net mismatch. This is a broader mathematical family than the original cardinal cell, not evidence that these preparations are probable under ordinary refinement.
