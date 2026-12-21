# Phase 4V | Edge signs and recurring relational motion

A fixed mixed network produced a reproducible near-periodic Gram trajectory. The effect depended on supplying directional disagreement on a subset of links. It has not been derived from the RCF contracts. Conventional reciprocal sign transport alone gave no qualifying examples.

![Time trace of a live reciprocal link and lag error over all links](recurrence.png)

## Model and primary tests

Use eight independent 24-point degree-eight graphs with 96 links each, seeds 47040 to 47047. Each positive definite unit-diagonal Gram matrix is represented by a full square factor for numerical stability. No rank-four constraint. For active directed entries let w_ij = exp(8(s_ij G_ij - 1)), with s_ij in {-1,+1}. At vertex i take the mean and population variance over the eight weights plus a zero slot. Descend the local sum with respect to that vertex alone using a tangent projection and normalized midpoint step. See PLAN.md.

A reciprocal scalar orthogonal transport must have s_ji = s_ij. A negative edge prefers coincidence here because the kernel repels positive transported dots. Satisfying the ideal edge preferences requires consistent products of -s on every loop. That differs from flat transport, which concerns products of s. All-positive transport can already be frustrated on odd cycles. All-negative transport has compatible preferences everywhere. Counts in runs.csv use one cycle basis and depend on that basis. Global sign switching at individual points with corresponding incident sign changes leaves the scores invariant.

Every 32 solver units the editable arm offers every sign a flip in seeded order if both endpoint scores strictly decrease by more than 1e-14. All 322 accepted flips over eight runs occurred at time 32. No other primary case changes any links or signs. The opposite-by-direction comparison uses s_ij = -s_ji. It is a directed interaction law outside inverse-compatible transport.

| Primary comparison | Median live Gram RMS rate at 48000 | At 384000 | Candidates out of 8 |
|---|---:|---:|---:|
| Identity | 4.86e-7 | 1.06e-8 | 0 |
| All negative | 2.24e-6 | 1.85e-7 | 0 |
| Random reciprocal | 6.95e-7 | 1.48e-8 | 0 |
| Editable reciprocal | 6.20e-7 | 1.37e-8 | 0 |
| All opposite by direction | 4.78e-7 | 6.05e-10 | 0 |

Measure the continuous derivative of the Gram matrix on original links. Require a final-quarter median above 1e-7 and at least 80% of the preceding quarter median. No primary trajectory passed at either horizon. In the fully directed case point RMS speed remained about 8.43e-4 while the Gram matrix approached identity. At identity the generator is skew, giving collective rotation with zero instantaneous Gram change. The small residual fell about fourfold with step halving. In a longer control the four reciprocal arms held their final signs fixed through time 1920000 and all four median rates fell below 1.2e-8.

## Exploratory mixed links

After the primary comparison, reverse one direction on nested random subsets of 24, 48 and 72 links of each reciprocal signed graph. The same graph and initial Gram are reused. Signs remain fixed. This imposes nonreciprocity internally with no subsequent kicks, edits or noise.

| Opposite by direction | Passed screen at 384000 | Still passed at 1920000 on both schedules |
|---|---:|---:|
| 24 of 96 | 4/8 | 3/4 |
| 48 of 96 | 2/8 | 1/2 |
| 72 of 96 | 3/8 | 3/3 |

Only nine selected trajectories received the long replay. Seven retained activity by the rate test. Six also agreed closely in individual Gram entries across resolutions (max difference below .0013). Index 16 diverged by .765 despite passing both rate tests. No inference of periodicity for the entire set. These are related exploratory trials, not a population estimate.

From the same nine time-384000 states, restore reciprocity on every opposing link using either the original reciprocal signs or their alternative on those links. Both branches brought all endpoint live RMS rates below 7.4e-9 after another 768000 units. This intervention changes the coupling law, so it diagnoses dependence on the supplied asymmetry in these examples.

## Strongest repeat, mixed index 23

The 72-link case on seed 47047 was selected after screening all candidates. From its time-1920000 checkpoint, continue for 160000 units. Choose the lag by the first positive autocorrelation peak and local error minimum on the first 80000 units sampled every 16. Lock the lag and check the second 80000. This is a temporal holdout from one trajectory. The observed lag 13104 is a numerical estimate in uncalibrated units. No minimal-period or attracting-limit-cycle proof follows.

For the full off-diagonal state, RMS difference at this lag divided by RMS temporal variation was 0.000148 at midpoint step 2 and 0.000162 at step 4. An independent direct Gram RK4 continuation with step 4 gave 0.000143 across all pairs and 0.000151 across the 96 actual links. Its maximum absolute difference from factor midpoint step 2 was 6.41e-6. The strongest varying linked pair on the first half, zero-based 5 and 20, is itself reciprocal (+,+). Its dot product spans -0.440 to -0.335. Thus a collective rotation cannot explain the observation. The graph does not rewire, and periodic mismatch need not imply any net growth.

## Reproduction and checks

Use Python with NumPy, SciPy, NetworkX, pandas and Matplotlib. Run from this directory with -B. Run sim.py main and sim.py directed, then the refinement command below. Run validate.py, extend.py, mixed.py and results.py. Then run replay.py 0 and replay.py 1, restore.py, audit.py, witness.py, rk.py and plot.py. File runs.csv gives original arms, continuation.csv gives the selected cases. Checkpoints in NPZ include the simulated states and signs.

    python -B -c "from sim import run; run([0,1,2,3],[0,1],'refine',1,4); run([4],[0,1],'refdir',1,1)"

The primary schedule was 2 through 48000 then 8 for reciprocal arms and 2 for directed. Mixed trajectories used 2 then 4 then 8 after 384000, halved throughout on refined replays. Extension of reciprocal controls used step 32. The analytic derivative agreed with finite differences within 1.7e-13. Direct Gram and full-factor updates agreed within 1.7e-15 over 64 steps. Joint sign-switch covariance and the first bilateral edit sweep passed. Original primary refinement used the first two seeds per arm and retained every final sign.

