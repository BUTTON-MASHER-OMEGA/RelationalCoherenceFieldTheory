# Coarse-graining limitations and capacity definitions

## Fixed omitted constraints

With omitted transported neighbor modes fixed,

\[
\Delta L_{omit}=-(m'-m)\cdot r_{omit}.
\]

This follows directly from summing dot products; no regression is needed. If \(r\ne0\), \(H_{eff}=r/\|r\|\) and \(\gamma^{tot}_{eff}=\|r\|\) reproduce **changes** in omitted total mismatch. Absolute mismatch additionally needs the offset \(k-\|r\|\). For \(r=0\), the net omitted response is zero for every supplied focal candidate, even though individual constraints may change extensively.

\(\bar\gamma_{eff}=\|r\|/k\in[0,1]\) is normalized directional concentration (undefined without a declared convention at \(k=0\)); \(\gamma^{tot}_{eff}=\|r\|\in[0,k]\) includes multiplicity. They are different observables. A source-state memory weight greater than one, enabled explicitly for a coarse surrogate, does not satisfy the upstream single-memory-slot gamma contract. Multiplicity does not disappear by renaming the weight.

| Descriptor | Preserved under fixed omitted vectors | Not generally preserved |
|---|---|---|
| r alone | Net total-mismatch response for supplied focal modes | Absolute total without k; dispersion; B/R; maximum; individual constraints |
| k,r | Absolute total/mean and their candidate ordering | Dispersion, B/R, tails, affected neighbors’ scores |
| k,r,Q | Focal squared sums/variance and focal mean+variance candidate ordering, with the original count and memory term retained | B/R, maximum, individual histories, topology or omitted-node response |
| One resultant-anchor memory slot | Net omitted mismatch change, up to numerical error | Original term count, B1 denominator/dispersion, extensive baseline offset, collateral split |
| Full fixed per-edge vectors | All focal mismatch diagnostics for supplied candidates | A future update law or full omitted dynamics unless those are also supplied |

The compass/rotated-compass example changes a collateral-gated acceptance verdict even at the same k,r,Q. Conversely, same k,r,Q and the same explicit memory term do preserve a **focal** mean-plus-variance acceptance comparison against fixed omitted vectors. Neither statement certifies a complete affected-region comparison: omitted endpoints have their own degrees, neighborhoods, anchors and transports.

## Reproduced F results and responding omitted structures

Fixture F’s calibration and held-out splits replay unchanged. On the tilted fixed 12-neighbor set, the resultant-anchor maximum held-out net-response error is \(7.11\times10^{-15}\), while a naive initial-mode anchor has RMSE 6.09025. The zero-resultant bipolar set still has collateral scalar-surrogate RMSE 2.71604. The second-moment formula reproduces squared sums within \(7.11\times10^{-15}\); it does not repair the collateral split. These are numerical confirmations of the exact fixed-vector identities, not independent general acceptance guarantees.

If omitted modes respond, their resultant becomes candidate-, boundary-, policy- and possibly path-dependent. For each omitted two-edge branch with fixed endpoint east and supplied focal angle θ, the accommodated cost is \(2(1-\cos(\theta/2))\), rather than a fixed multiple of \(1-\cos\theta\). Six branches have small-angle effective coefficient 3 versus frozen coefficient 6. Carbon’s calibrated coefficient is 3.11171147; its 180° error is 5.77657705. On its anisotropic compliant fixture, two equal-angle probes differ by .07982716. The source’s “stiff/compliant axis” names do not establish a universal ordering; the actual reported e1 response .936803 is smaller than e2 response 1.016630.

For D3, twelve floating hidden nodes can co-rotate at zero hidden cost; tethers preserve the exact total \(2+12(2-\sqrt2)\). This isolates environmental anchoring and interface multiplicity from internal deformation resistance. It does not establish that a local event rule discovers or accepts the accommodation. The analytical relaxation helper is an external fixture measurement, not an authorized global chooser for runtime LCO.

Subsequent refinement opportunities require the surviving graph, per-edge transports/modes, history and proposal rule. Fixed first and second moments cannot determine which hidden endpoint can move, which local candidate is available, how a new transport edit changes compatibility, or which eliminated alternatives remain forbidden.

## Capacity: analysis only

Adding a supplied imperfect edge with mismatch x adds x to raw total mismatch; deleting it subtracts x. A strict raw-total gate rejects creation even at x=0 because it requires strict improvement, while preferring removal when x>0. This is an inadequacy of that gate as a complete creation/deletion model, not a reason to reject total mismatch as a useful refinement diagnostic.

For a combined mean with n existing slots and mean μ, appending a relation gives \(\mu'=(n\mu+x)/(n+1)\); the mean falls iff x<μ. Removing an entry lowers the mean iff x>μ. Therefore mean-based profiles also have composition-dependent recruitment/removal incentives, even without raw-total monotonicity. Variance changes can alter these decisions further. B-positive accounting on variable edge sets would itself require a definition for comparing missing and present constraints; the fixed-carrier B/R formulas do not supply one.

Before coherence-dependent capacity can be implemented, an owner-specified construction needs:

1. A bounded local encounter pool, without implicit distant adjacency.
2. Bilateral admissibility and atomic reservation/commit at both endpoints.
3. Finite capacity and explicit treatment of degree, multiplicity, saturation and exhausted alternatives.
4. Covariant transport initialization, with a declared mediating path or explicit relation record; path dependence must be addressed where applicable.
5. Distinct creation, elimination, relaxation and refinement event types, objectives, eligibility and resolution.
6. Retained elimination/constraint history, including whether and under what explicit relaxation an eliminated option can return.
7. A defined relationship, if any, between coherence diagnostics and capacity that does not silently identify upstream operator-independent density with mismatch or degree.
8. A composition-aware scoring/admissibility rule that avoids trivial edge deletion and does not use downstream global outcomes as a selector.

The RCD formalism’s retained eliminations are not replaced by an EMA direction. RCMT adjacency permissions do not fill these missing numerical definitions. The contracts do not dictate a particular capacity law, and these experiments do not propose one. No graph growth or deletion was implemented; fixed graphs cannot establish population growth or expansion.
