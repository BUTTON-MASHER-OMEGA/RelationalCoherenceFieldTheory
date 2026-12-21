# Phase 4P | Who pairs with the singleton?

The strongest result concerns retention of the original singleton in a new role. In 114 of 114 new transitions from 2+2+1 (X) to 3+2 (T) it became one of the two. The partner ranking carries useful early information conditional on that transition. Predicting whether a transition happens remains open.

## Perturbation test

We started with the independently formed X from Phase 4O seed 41602, snapshot 512 after release and relaxation. Shuffle the five modules separately each trial. Give every module an independent isotropic six-vector kick of fixed tangent norm, then run the unchanged 4N midpoint rule with step 2. These trials sample directions around one geometry. The singleton is known from before the kick. Earlier .32 and .64 results already give counterexamples to universal role retention.

| Kick | Trials | X | T | Regular | Singleton retained among T |
|---|---:|---:|---:|---:|---:|
| .16 | 128 | 69 | 59 | 0 | 59/59 |
| .24 | 64 | 6 | 55 | 3 | 55/55 |

Using just the four weighted contacts from that singleton, rank its four possible partners. Only the frozen readout sees the original singleton identity. Among T outcomes, the random benchmark is one in four. Because all T retained the singleton, exact pair accuracy over all T equals conditional partner accuracy here.

| Observer or observation step | .16 correct / 59 | .24 correct / 55 |
|---|---:|---:|
| Weakest peak at release | 26 | 24 |
| Local observer at release | 40 | 26 |
| Wider observer at release | 33 | 25 |
| Local at step 8 | 58 | 45 |
| Local at step 32 | 59 | 41 |
| Local at step 128 | 25 | 17 |

The primary .16 release result is 67.8% with a 95% exact binomial interval of 54.4 to 79.4% under independent direction sampling. The .24 result is 47.3% (33.7 to 61.2%). The same readout trained on initial contacts loses accuracy late in relaxation. No T endpoint had met the full T classifier by step 128. A failed shape classification does not quantify distance to the endpoint.

### Can it tell whether to predict a pair?

Exploratory check after inspecting partner performance. Use the gap between the top two partner scores to predict T versus anything else. A threshold selected on historical .16 trials for balanced accuracy gave 27 true positives, 32 misses, 32 true negatives and 37 false positives on fresh .16 releases. AUC was .451 and balanced accuracy .461. The .24 release AUC was .657 with only nine non-T trials. The readout has no demonstrated reliable transition gate. See gate.csv. No outcome label entered dynamics.

## Independent formations

From 256 independent random quintets we got 213 T, 43 regular shells and zero X. We cannot validate a prospective singleton predictor with this batch. In a separate retrospective replay of two known X formations (4B batch2081 index 1 and 41602), the highest sum of peak contact weights missed both singletons initially and found both at steps 8, 32 and 128, before the geometry matched X. These two examples are hypothesis generation only.

Among the 213 random T outcomes the two modules with the largest sums of peak weights identified the correct unordered pair in 17, 43, 188 and 211 cases at steps 0, 8, 32 and 128. Chance is 10%. This describes role development conditional on T. The peak rule uses partial information from the same contacts defining the endpoint roles, so late success can reflect approach to the final geometry.

## Methods and verification

See PLAN.md for the prior plan. Simulation generation and predictor implementation overlapped. The predictor reads historical outcomes only for fitting and fresh early states for scoring. Training used all 36 previous .16 T transitions from 4O. For each candidate the observer uses maximum, mean and RMS contact weight, spread of sorted contact rows, standard deviation of row maxima and mean row maximum. Each quantity is standardized over the four candidates. The wider version adds averages of the candidate's other three links. Minimize conditional softmax loss plus half the squared coefficient norm. The observer uses weighted incidence, with the simulator still supplying rigid four-dimensional modules and their partitions. This gives no evidence for intrinsic substrate dimension.

Use the Phase 4N environment in this directory. Run python -B simulate.py free0 free1 small large, then python -B predict.py, score.py, verify.py and gate.py individually. The 448 endpoints all passed the relative field tolerance 1e-9 within 4096 steps. At release, changing the common orthogonal frame, permuting vertex orders and permuting modules preserved every prediction after mapping indices back. results.csv records individual decisions. known.csv contains the retrospective X observations. The RCF rules and previous packages are unchanged.

Next test the same initial state with controlled perturbations of one relation at a time where realizable, and compare transition versus partner prediction separately. One operational question is whether a better predictor can identify when an apparent partner preference will disappear as X recovers.
