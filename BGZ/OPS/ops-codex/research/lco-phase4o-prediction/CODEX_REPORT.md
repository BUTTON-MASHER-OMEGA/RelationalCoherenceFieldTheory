# Phase 4O | What can local relations predict?

## Scope and measurement

The module adjacency is the complete five-node graph in every release. Any permutation-invariant observer with only that graph must make a constant prediction. At release we also have a weighted relation between each vertex and each vertex of a neighboring module. These are the simulator's contact weights exp(8(dot - 1)). They are computed on the proposed release links, which may have been absent during preparation. This tests conditional prediction given those contacts. It does not show that a neighborhood discovers its own partners.

The observer sorts each vertex's 24 weights to one neighboring module. For each rank, measure variance across the 24 vertices of the sending module. Average these variances over ranks and directed contacts and take the square root. Call this spread. A local version uses just one module's four outgoing contacts. Lower spread predicts a regular 600-cell (R). If a symmetry acts transitively on the sending vertices while preserving the receiving set, the sorted rows agree exactly. Small spread measures how nearly vertices see the same pattern. It loses the identities of their matches.

This computation needs only weighted incidence and the supplied partition into modules. It has no coordinate input once the weights exist. The generator still embeds rigid 24-cells in four dimensions and uses six rotation generators per module. These weights encode geometry. No claim about intrinsic substrate dimension follows. A separate exploratory binary diagnostic counts how many targets are missed when every sending vertex chooses only its highest-weight neighbor in the other module. Ties can make this secondary diagnostic depend on ordering.

## Predicting regular versus other outcomes

AUC counts the fraction of regular versus other pairs ranked correctly, with half credit for ties. A constant gives 0.5 whenever both outcomes exist. Local AUC averages five single-module AUCs. These are rankings, with no fitted cutoff. The archive was known in advance. The new probes use the rule in PLAN.md. X denotes 2+2+1 and T denotes 3+2.

| Release inputs | R / total | Spread AUC | Local AUC | Mean contact AUC |
|---|---:|---:|---:|---:|
| Archive before exposure, deduplicated | 7/40 | .589 | .539 | .576 |
| Archive after exposure | 59/80 | .952 | .953 | .596 |
| After, excluding near-zero spread | 19/40 | .850 | .854 | .627 |
| Independent fresh orientations | 8/48 | .409 | .415 | .741 |
| Common right orientation perturbed by .16 | 29/48 | .514 | .487 | .515 |
| Common right orientation perturbed by .32 | 10/48 | .416 | .449 | .382 |

The archived post-exposure AUC was .80 to 1.00 within each of the eight seed families. Forty near-zero cases (spread below 1e-10) all gave R. The three fresh arms share left orientations. Pooled AUC of .650 obscures the weak within-arm performance. The measured regularity appears informative in specific prepared populations. It is a poor general recipe for identifying a basin of attraction. No X arose in these 144 fresh releases. Every other result was T.

## The oddball under perturbations

The same 12 random directions were reused at each magnitude, applied separately to each module. These are tangent norms, with no physical units. X returns require a full 120-point orthogonal match preserving whole modules. The role diagnostic then locates the singleton and the two closest pairs among the remaining four. For T the six strongest module links form a complete bipartite graph and distinguish the two sides.

| Kick | X | T | R | Original singleton on T's two side |
|---|---:|---:|---:|---:|
| .08 | 12 | 0 | 0 | n/a |
| .16 | 4 | 8 | 0 | 8/8 |
| .32 | 0 | 8 | 4 | 4/8 |
| .64 | 0 | 10 | 2 | 3/10 |

All 16 returns retained the original singleton and both pair identities. The .16 pattern was discovered after inspection. Larger kicks illustrate why it should not be treated as a conservation law.

## Fresh replication of role retention

At .16, another 32 directions around each of the 4B and 4G X representatives produced 19 and 17 X returns, respectively, retaining all roles. The other 13 and 15 became T. The original singleton joined the two side in **28/28** new T transitions. These are perturbations of two congruent configurations. The two samples test robustness to directions and starting representation. They do not constitute independent discoveries of different geometries. We did not test the entire transition path for exchanges of role.

## Fresh neighborhoods

After inspecting the archive we specified a separate test in EXTENSION.md. In each of 32 new independently oriented 25-module neighborhoods we took the same first five modules at three snapshots. The 96 feature records were saved before solving the releases. Within each row, seeds are distinct. Rows reuse seeds.

| Preparation steps | R | T | X | Spread AUC | Local AUC | Mean AUC | Binary AUC |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4 | 28 | 0 | .286 | .380 | .438 | .429 |
| 128 | 18 | 14 | 0 | .857 | .809 | .556 | .845 |
| 512 | 19 | 12 | 1 | .846 | .825 | .591 | .773 |

No 128-step spread was near zero. Excluding seven near-zero cases at 512 steps left AUC .756 across 25 cases. Thus the predictive association after preparation extends beyond exact common symmetry. This is a binary ranking of R versus the rest. It cannot distinguish X reliably from T and does not explain the causal mechanism.

Seed 41602 produced X at 512. Its earlier two separate releases produced T, both with zero-based modules 1 and 4 forming the two side. At 512 the singleton was 4 and the pairs were (0,2) and (1,3). A full replay with half steps through both preparation and release retained those assignments and matched the old 909 geometry within 1.56e-6 maximum chord distance, as did the original step. The releases are branches from three snapshots. We did not see an isolated T spontaneously turn into X.

## Reproduction

From this folder use the same Python environment and sibling packages as Phase 4N plus NetworkX. Run python -B on run.py, measure.py, roles.py, prospective.py, replicate.py and check.py in that order. The saved arrays include the actual initial and final states. The scripts check relative gradient residuals, compare feature records to those sealed before release, and test permutation and common-frame invariance on independent starts. All 352 new primary releases and perturbations passed the relative 1e-9 test. Common rotation is allowed. The 41602 refinement is extra. No classifier participated in the local gradient update.

A useful next test would preserve each vertex's sorted weights while changing which neighbors receive them. Such a manipulation can violate the rigid realization constraints. First seek distinct realizable configurations with comparable spread and different match patterns. Test whether the identities of those matches predict the singleton or the two side.
