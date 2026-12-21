# Phase 4T | Changing neighbors under the Gram update

The location of a new contact mattered. In eight nearly collapsed 24-point systems a single contact inside a cluster separated many other pairs. The effect used residual differences already present. No rule tested supplies a reliable preference for four effective dimensions.

## Main experiment

Use the 24 Phase 4S wire starts, eight full-rank matrices repeated on three graph families. All graphs start with degree eight and 96 links. The 24-cell graph supplies connectivity only. The 4R Gram exclusion update runs for 24000 solver units. Every 256 units starting at zero, examine all current links and sample 16 local walks. No readout participates in the dynamics.

| Policy | Random regular | 24-cell edges | Bipartite | Additions / deletions across 24 runs |
|---|---:|---:|---:|---:|
| Fixed | 7.57 | 3.91 | 2.81 | 0 / 0 |
| Direct 3B gates | 19.43 | 19.52 | 18.98 | 0 / 2304 |
| Alignment births only | 7.63 | 3.95 | 2.81 | 3 / 0 |
| Exclusion-weight gates | 7.92 | 7.86 | 6.52 | 562 / 0 |
| Local exchanges | 7.37 | 4.71 | 3.45 | 76 / 76 |

Entries are median participation ratios, (tr G)^2 / tr(G^2). These finite-budget snapshots can still change. The direct transfer left 24 isolated points in each run by time 512. Its high numbers describe frozen disconnected states. Other arms remained connected. The fixed trajectories reproduced 4S exactly. All exchanges happened at time zero. The alignment-only arm changed only three runs. The exclusion-weight arm nearly filled the supplied slots. No arm produced sustained turnover over the measured window.

### What was transferred

The Phase 3B protocol in projects/ops-antigravity/research/lco_phase3b_variable_adjacency uses identity-path mismatch 1-G in the identity-transport case. Birth needs mismatch below .25 on a two-hop encounter, room at both ends (here 10 slots), and no prior elimination. Two consecutive examinations above .75 delete a link. We use seeded walks with sorted neighbor indices and identity transports, so mediator choice is immaterial. Schedules depend on indexing. No independent transport updates, EMA or 3B mode bank are present. This hybrid tests the compatibility of those topology gates with 4S. It does not invalidate 3B in its original setting.

The 4S force pushes linked points apart. Consequently the direct gates often treat successful separation as cause for deletion. Alignment births only disable deletion. The weight variant substitutes exp(8(G-1)) in both tests, making almost any initially weak contact eligible. The exchange variant draws a three-link path and replaces its two outside edges with the two missing diagonals only if all four endpoints lower their own local score. This is a separate proposal preserving degree. See PLAN.md and model.py.

## Follow-up from near collapse

Start from the eight 4S long_32 native states at solver time 408000. The three clusters of eight give 84 unordered pairs with dot product above .99. They retain small differences. After a further 24000 units:

| Intervention | Added links across eight | Median near pairs left | Median participation |
|---|---:|---:|---:|
| Fixed | 0 | 84 | 2.0001 |
| Bilaterally improving exchanges | 0 | 84 | 2.0001 |
| Exclusion-weight gates | 181 across groups | 84 | 2.0001 |
| Alignment births only | 160 within groups | 0 | 7.5583 |

All eight alignment-birth cases lost all near pairs. This arm explicitly connects similar endpoints, then exposes them to the repulsive kernel. Its median original-contact score increased to about 0.000044 versus 0.000005 fixed. It supplies a disturbance and does not follow from requiring every endpoint to improve. The median numerical rank was 11. No rank gain in exact arithmetic is implied.

### One new link

Choose one missing two-hop link per start, either inside or across clusters, then hold the graph fixed. A within-cluster link left exactly 31 of 84 near pairs in every trial. Of the 53 that separated, 40 touched neither endpoint. The new link ended near dot product -0.228. One across-cluster link left all 84. Median participation ratios were 2.239 versus 2.000. Half steps retained both counts. This isolates contact location at matched edge count on these highly symmetric starts.

At the ideal rank-two limit, each vertex sees four neighbors in each other cluster. Their vector sum is parallel to its own direction. An additional exactly coincident neighbor contributes only another parallel term, so tangent projection still gives zero. Maximum computed Gram speed after the single internal link was below 2e-15. The observed separation amplifies residual differences. Exact congruence evolution cannot restore missing rank.

## Verification and reproduction

Use Python with the prior 4S environment and pandas. Run python -B model.py fixed literal birth weight exchange, then use python -B on refine.py, late.py, factor.py, single.py, summarize.py and checks.py. The first three original graphs checked at half step (one seed per family per policy) retained identical final link sets. Maximum entrywise Gram discrepancy was below 1.7e-6. Late alignment births replayed with explicit factors after clipping negative roundoff eigenvalues. At step 1 all link sets matched and maximum Gram error was below 1e-8. At half step one of eight graphs changed, causing a large labeled discrepancy (0.94). All still lost every near pair. Seeds, checkpoints and edit counts are in the scripts and NPZ files. outcomes.csv records final scores for both active and original edges. No physical time or projection interpretation is assumed.
