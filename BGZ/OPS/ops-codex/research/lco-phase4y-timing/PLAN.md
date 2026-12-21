# 4Y | Prospective timing test

Start all arms on the 4V mixed index 23 initial Gram (seed 47047). Reconstruct both reciprocal restorations as in restore.py. Keep all 96 links fixed. No resets, ongoing noise, target geometry or forced directional couplings. Use full square factors in double precision. Times are solver units.

A. Test uniform lag 1 through 20 with h=1, plus zero, then bracket slower scales 64,256,1024,4096 (h=2 initially). The proposed delayed Gram coefficient reads historical dots to weight current tangent directions. Separately test current receiver against historical sender vectors, with access to the complete constant prehistory. Heterogeneous delays use an edge-shared random fraction between 1/2 and 1 times the maximum. Test this and historical senders at selected scales. Avoid treating a sample index as a physical delay.

B. Matched sequential midpoint updates, one update per vertex per sweep, fixed, reversed and seeded shuffled orders. Compare global maximum mismatch (diagnostic only), and local priority selection (independent neighborhood maxima with a fair opportunity per vertex). Log update imbalance. Random order alone cannot exclude forcing.

C. Exploratory local burden latency. Node score S is current mean plus variance of the eight weights with one zero slot. Convert to bounded delay D S/(S+exp(-8)), using the neutral dot weight as reference. Compare symmetric endpoint average to receiver-only latency. Interpolate delayed scalar dot products. This law is supplied.

Screen 100000 units. Use live Gram RMS speed over actual time, full Gram displacement, late window ratios, FFT and return errors with amplitude check. Flag final-quarter median >1e-7 and >=80% previous quarter. For candidate changes or persistent activity require smaller steps at fixed latency, a longer horizon, and distinguish delayed constant prehistory startup, order cycles, immutable contradictions and genuine motion. Compare the mixed positive case. Check generalization on independent degree-eight graphs. No bifurcation claim from a trace.
