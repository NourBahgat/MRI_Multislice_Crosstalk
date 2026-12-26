# Hamming window: steady state, window on the 180 only, decomposition

NS = 13, gap 20 %. Mean signal as % of the matching single slice / CV %. 'Hamming' = window on both pulses at the plain sinc's echo width (same_width).

## Steady state (TR 6; each run has its own single slice at the same TR)

| n | order | plain, TR 1 | Hamming, TR 1 | plain, TR 6 | Hamming, TR 6 | Hamming change TR 5 to 6 (pp) |
|---|---|---|---|---|---|---|
| 2 | interleaved | 88.44 / 14.26 | 88.24 / 14.76 | 85.46 / 3.17 | 87.30 / 2.93 | +0.382 |
| 2 | sequential | 84.40 / 5.55 | 85.11 / 5.26 | 83.24 / 5.37 | 85.71 / 4.85 | +0.376 |
| 3 | interleaved | 96.70 / 3.74 | 95.60 / 5.05 | 95.89 / 0.86 | 94.90 / 1.07 | +0.086 |
| 3 | sequential | 95.83 / 1.31 | 94.42 / 1.78 | 95.44 / 1.30 | 94.31 / 1.68 | +0.087 |
| 4 | interleaved | 95.19 / 5.58 | 97.27 / 3.05 | 93.14 / 1.49 | 96.58 / 0.71 | +0.027 |
| 4 | sequential | 93.94 / 1.94 | 96.54 / 1.08 | 92.53 / 2.06 | 96.21 / 1.07 | +0.026 |

## Window on the 180 only (first pass)

| n | order | plain | Hamming both | Hamming 180 only, same width | Hamming 180 only, g of both |
|---|---|---|---|---|---|
| 2 | interleaved | 88.44 / 14.26 | 88.24 / 14.76 | 81.09 / 25.74 | 88.76 / 14.02 |
| 2 | sequential | 84.40 / 5.55 | 85.11 / 5.26 | 76.09 / 9.44 | 85.82 / 4.96 |
| 3 | interleaved | 96.70 / 3.74 | 95.60 / 5.05 | 93.36 / 7.85 | 95.66 / 4.98 |
| 3 | sequential | 95.83 / 1.31 | 94.42 / 1.78 | 91.54 / 2.78 | 94.50 / 1.75 |
| 4 | interleaved | 95.19 / 5.58 | 97.27 / 3.05 | 97.46 / 2.82 | 97.24 / 3.08 |
| 4 | sequential | 93.94 / 1.94 | 96.54 / 1.08 | 96.79 / 1.00 | 96.51 / 1.09 |

| n | g, both | g, 180 only | echo FWHM target (mm) | 180 only, same width | 180 only, g of both |
|---|---|---|---|---|---|
| 2 | 0.500 | 0.445 | 4.784 | 4.781 | 4.702 |
| 3 | 0.560 | 0.525 | 4.747 | 4.746 | 4.701 |
| 4 | 0.610 | 0.620 | 4.717 | 4.718 | 4.730 |

## Decomposition with Hamming on both pulses (first pass)

Loss of the target slice, % of S0. 180 share = loss_180 / (loss_90 + loss_180).

| n | order (target) | full | 90 only | 180 only | 180 share | interaction |
|---|---|---|---|---|---|---|
| 2 | interleaved (6) | 25.307 | 0.111 | 24.919 | 99.56 % | +0.277 |
| 2 | sequential (7) | 16.155 | 0.073 | 15.909 | 99.55 % | +0.172 |
| 3 | interleaved (6) | 9.445 | 0.082 | 9.462 | 99.14 % | -0.099 |
| 3 | sequential (7) | 6.062 | 0.054 | 6.069 | 99.11 % | -0.061 |
| 4 | interleaved (6) | 5.840 | 0.087 | 5.862 | 98.53 % | -0.110 |
| 4 | sequential (7) | 3.762 | 0.058 | 3.773 | 98.49 % | -0.069 |
