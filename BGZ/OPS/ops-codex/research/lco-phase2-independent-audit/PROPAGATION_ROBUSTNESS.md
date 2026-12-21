# Receiver preparation and competing local refinements

## Prepared-state perturbations

The 32-vertex four-stage graph, identity transports, seed write, P1 rule, four guide-copy instructions and their order remain fixed. Only initial receiver modes change. Categories are downstream aligned pads, the four initially antipodal pads, local guides, downstream spine vertices, and all categories together. The seed’s own pads and guide remain unchanged.

The paired families are:

- **Fixed concrete:** every downstream proposal retains its original north target.
- **Regenerated:** the same neighbor-copy instruction reads its perturbed local guide. Each branch receives that identical instruction; guides are not updated in this restricted stream, so C and S still get identical concrete targets within a trial. Targets can differ from the unperturbed reference.

Each category has signed systematic rotations at 0, 1e−12, 1e−9, 1e−6, .1, 1, 5, 15, 45, 90, 180 degrees. Random independent offsets use 32 trials at each of 1e−9, .001, .1, 1, 5, 15, 45, 180 degrees, seed `2026120101`. The same perturbed states are paired across families. Zero systematic signs duplicate the baseline; these are not independent probability samples. There are 2,780 trial/family evaluations in total.

`B_trials.json` preserves every trial, including all failures, signed margins, causal depth, newly affected relations, newly increased outside edges, cumulative B/R, total change and termination reason. `B_summary.json` reports both unconditional frequencies and frequencies conditional on seed acceptance, plus margin quantiles. Every seed in this particular domain is accepted, so the two denominators coincide; unsuccessful cascades remain in both tables. This does not establish universal seed acceptance under other perturbations or proposal rules.

Causal depth requires consecutive downstream events that (a) commit, (b) increase a previously untouched relation, and (c) are rejected when their immediate predecessor’s mode is restored to its pre-event value. The natural whole-stream seed-skip branch and identical-concrete-write comparisons are also recorded. Graph distance and causal depth are separate columns.

### Empirical sensitivity

All tested perturbations up through .1° retain the complete cascade in both families. In the combined random category, complete-cascade counts out of 32 are:

| Maximum angular offset | Fixed concrete | Regenerated |
|---|---:|---:|
| 1° | 32 | 32 |
| 5° | 32 | 30 |
| 15° | 8 | 6 |
| 45° | 0 | 0 |
| 180° | 0 | 0 |

Partial propagation still occurs in disordered trials. These are observed frequencies under the specified bounded-offset distribution, not probabilities of spontaneous preparation under ordinary refinement. Category-specific tables and failure/partial depth distributions are retained rather than pooled into a preferred success statistic.

The mechanism tolerates a real neighborhood of mode states. It is not restricted to exact orthogonality or exact antipodal vectors. It remains a deliberately prepared graph/opportunity configuration, and substantial disorder generally destroys a full predecessor-dependent sequence.

### A sufficient open-region bound

Let every perturbed receiver vector be within angle ε of its reference vector; let D=2 sin(ε/2) bound its chord distance. In either proposal family all modes encountered before a stage remain within D of the corresponding reference mode, since regenerated guide copies have the same bound. An edge mismatch changes by at most 2D.

For n mismatch slots, C=mean+variance has derivative `(1+2(ell_i−mean))/n` with magnitude at most 5/n on [0,2]. Hence a score **difference** changes by at most 20D. The smallest original rejection margin is .078125, the acceptance margin is .140625, and the seed margin is .421875. Therefore

\[
20D < .078125-10^{-10}
\]

is sufficient to preserve all required acceptance/rejection signs. This allows ε below approximately **.2238°**. New-edge increases remain positive, and each seven-edge event’s positive net mismatch change survives because its perturbation is bounded by 28D<1. This is a sufficient, deliberately conservative bound, not a fitted boundary. It proves an open region in the allowed fixed-graph receiver-mode space. It does not quantify how often that region is reached endogenously.

## Competing opportunities

The seed snapshot is identical across seven banks: restricted original copies; neighbor mixing at spine vertices; neighbor mixing at every vertex; local resultant mixing at spines; local resultant mixing everywhere; finer neighbor mixing; and supported local joint mode/transport candidates. Exact formulas, alpha lists, active vertices and stream IDs are in `experiments_dh.py`. Joint proposals write one mode and negate its incident transport; their initiating scope includes both endpoints. They are experimental uses of the generic audited event schema, not a claim of upstream minimality.

Every branch receives 512 exogenous opportunities. There are original-first and accommodation-first streams and six reproducible shuffled streams per bank. No score ranks events across locations. Within a given stream C and S receive the same instructions, and the concrete C write is separately evaluated on S.

| Bank | Complete original amplifying path, original-first | Accommodation-first | Shuffled streams |
|---|---:|---:|---:|
| Restricted | 1/1 | 1/1 | 6/6 |
| Neighbor/spines | 1/1 | 0/1 | 0/6 |
| Neighbor/all | 1/1 | 0/1 | 0/6 |
| Resultant/spines | 1/1 | 0/1 | 0/6 |
| Resultant/all | 1/1 | 0/1 | 0/6 |
| Fine neighbor/all | 1/1 | 0/1 | 0/6 |
| Joint/all | 1/1 | 0/1 | 1/6 |

“Complete” here requires original stage IDs, fresh outward generation, positive net ΔL, and rejection of the identical concrete write in the matched skip state. A spine moving under some other proposal is not counted as preserving the domino cascade. Conditional alternative paths and repeated mismatch turnover are reported separately.

Original-first deliberately offers all four original events before competition, so its success demonstrates **existence**, not robustness. Competitors can tilt receivers before threshold copies, resolve negative pads, or alter transports. For example, resultant/all accommodation-first has no newly enabled outward event and ends near L=.0936 after 512 opportunities, versus L=22 for the restricted cascade. Neighbor/all may first amplify and later resolve nearly all mismatch; cumulative R is not retained mismatch. These are budget endpoints, not convergence claims.

Frozen post-seed scans record individually enabled alternatives and distinct target vertices in `D_frozen_enabled_*.json`. Alternatives sharing a written vertex or affected relations are not asserted jointly realizable. The original chain has one next enabled spine stage at each step, not independent branching inferred from multiple candidate vectors.

## Bounded continuation domain

On a one-stage cell, all 4³=64 three-opportunity sequences are evaluated over guide-copy, negative-pad relaxation, receiver resultant and small guide-mix instructions, including rejection/no-op branches. Twenty-one contain a newly enabled outward event; 43 do not. Offering negative-pad accommodation before the original threshold event supplies a direct counterexample to inevitability within this finite domain. No finite tree result is extended to all mode directions or schedules.

The strongest supported conclusion is a locally enabled finite propagation mechanism with a nonzero preparation margin and strong dependence on available refinements and their ordering. Amplification is neither a universal consequence of locality nor inevitable on the prepared graph.
