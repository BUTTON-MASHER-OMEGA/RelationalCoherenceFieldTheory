# Phase 4Y | Does timing alone keep reciprocal links moving?

Large delays in reading scalar mismatch produced large late motion, even with symmetric pair coefficients. No clean repeating orbit was established. Settling before enabling delay strongly changed the outcome. All times are solver units. The imposed buffer is an experimental intervention.

![Startup comparison](timing.png)

## Evidence

202 trajectories include controls, step refinements and repeated prefixes. They are dependent observations. The original graph is 4V mixed index 23, seed 47047, with 24 relations and 96 fixed links. The two restorations resolve the 72 opposed signs in opposite ways. audit.py verified both against the saved signs, the initial factor and mixed signs against 4V and the zero-delay tangent field against its reference. The four fresh degree-eight graphs use seeds 47100 through 47103, restoration 0 only. Initial factors are square and full rank. Their columns are computational coordinates for Gram updates.

* All 40 uniform delays 1 through 20 on the original two restorations failed the prespecified activity screen. Both also slowed at 768. At 896 both had high late speed but failed the plateau criterion. This brackets a startup change on the sampled grid, without locating a bifurcation.
* For both 1024 and 4096, all four fresh graphs had high late speeds (at least 0.0038). The fair local scheduler and the historical sender variant at 4096 slowed on all four. At maximum 4096 the symmetric burden-dependent delay gave large activity on three of four fresh graphs. Its formula was supplied.
* All 24 scheduler trials failed the screen. Fixed, reverse, shuffled and local priority sweeps slowed. The global maximum stalled and heavily favored a few relations. In restoration 0 one received 2,303,067 of 2,400,000 updates at h=1. Global selection is diagnostic only.
* Reading old sender directions against current receivers slowed in all ten original trials. This variant needs a shared factor history. The scalar variant uses historical dots to set the strength of corrections along current directions, preserving the current span bound. Neither experiment establishes a physical propagation time.
* At h=1 and 0.5 the explicitly symmetric coefficient control with delay 4096 passed in all four trials. At 1024 only the two half-step trials passed. Original local coefficients depend slightly on each receiver's mean. Mode 6 averages the two endpoint coefficients before tangent projection. This control equalizes the pair coefficient, leaving row-specific tangent projections intact.
* At delay 1024 even h=0.25 retained large late speeds but both quarter ratios fell below 0.8. Magnitudes and individual trajectories are step sensitive. Quantitative convergence and indefinite persistence remain open.

## Long runs

Final-quarter median RMS speed on the live edges sampled every 64 units over 400,000 units at h=1. The history columns switch on the delay after 49,984 ordinary units and use the actual preceding trajectory. Starting immediately uses a constant history. Substituting constant prehistory at the relaxed state also gave the same high versus low split.

| Delay | Restoration | Immediate | Actual history | Immediate quarter ratio | Best training lag, immediate | Held-out error |
|---:|---:|---:|---:|---:|---:|---:|
|1024|0|0.00376|2.12e-8|1.07|2048|0.678|
|1024|1|0.00477|1.30e-8|0.61|2048|0.733|
|4096|0|0.00384|0.00505|0.91|8192|0.514|
|4096|1|0.00531|0.0101|0.82|8256|0.703|

Three of four immediate runs passed the planned screen. The actual-history 4096 ratios were 0.56 and 0.95. High late activity and steady speed are distinct findings. Preparation changes both state and history. This comparison alone cannot identify hysteresis.

The dominant pooled live-edge FFT bins in the four immediate runs were 77 and 19 cycles per approximately 160,000 units for the shorter and longer delays respectively. The period tracks the imposed lag. Full-state errors remain large. The positive control resumed the 4V mixed checkpoint and recovered 13,104 with error 0.000144 using the new solver and 16-unit sampling. The best measured error among reciprocal runs with full-pair temporal RMS above 0.1 was 0.442. Sampling can miss short periods.

Median late Gram participation ratio, (tr G)^2 / tr(G^2), was 1.33 to 1.40 in the immediate long runs versus 5.24 and 5.74 in the shorter ordinary baselines and 13.30 in the checkpoint control. Most weight concentrates along a dominant direction. This is compatible with near-collinear switching and does not establish exact rank loss, intrinsic spatial dimensions or a surviving carrier. A useful next test would measure sign changes, leading eigenvalue fraction and recovery when lag is withdrawn from the same saved history.

## Reproduction and measurements

Run python -B reproduce.py here with NumPy, pandas, NetworkX, Numba, Matplotlib and the sibling lco-phase4v-transport sources and checkpoints. Raw arrays and scheduler counts are local regenerable products. Budget about 1 GB. The 100000-unit jobs record through 99968. See PLAN.md for the initial design. Bracketing, symmetric coefficients and settling checks were follow-ups.

results.csv uses seed as an offset from 47040. Arm 2 is mixed. A modes 0 through 6 are ordinary, uniform delayed dots, historical sender, edge-shared heterogeneous lag, endpoint-averaged burden lag, receiver burden lag and symmetric coefficient control. B modes 0 through 4 are forward, reverse, reshuffle, global maximum and fair neighbor priority. A uses normalized Heun steps. B uses sequential normalized midpoint steps. A sweep budgets 24 updates. Delay buffers store factors for convenience and interpolate scalar dots for fractional delays. The supplied burden lag is maximum lag times S/(S+exp(-8)), with S equal to mean plus variance over eight weights and one zero.

The screen requires final-quarter median speed above 1e-7 and at least 80% of the preceding quarter. For recurrence discard 20%, split the rest in half, select the lowest interior local minimum of training mean squared displacement up to one third of the training length, then divide held-out RMS displacement by held-out temporal RMS over all 276 pairs. Missing errors indicate no resolved minimum or negligible amplitude. FFT uses demeaned Hann-windowed held-out live pairs. All traces passed finite and pair-bound checks and final factors passed the unit-row check.
