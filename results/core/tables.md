# Core sweep vs paper

First pass, spoiler on, K = 4, g = g_opt. Signal as % of each pulse's own single-slice S0; SD as % of S0; CV = SD/mean. Δ = ours − paper. † = paper cell excluded (n = 4 sequential NS = 5 duplicates the interleaved cell).

## Signal (Tables 1 and 3)

| n | order | NS | gap | mean % ours | paper | Δ | SD % ours | paper | CV % ours | paper | Δ CV |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | interleaved | 3 | 20% | 89.85 | 93.79 | -3.93 | 17.30 | 10.54 | 19.25 | 11.24 | +8.01 |
| 2 | interleaved | 5 | 20% | 88.25 | 92.65 | -4.40 | 15.78 | 9.81 | 17.88 | 10.58 | +7.30 |
| 2 | interleaved | 7 | 20% | 87.90 | 92.45 | -4.56 | 14.78 | 9.12 | 16.81 | 9.86 | +6.95 |
| 2 | interleaved | 13 | 20% | 88.50 | 92.73 | -4.23 | 12.63 | 7.79 | 14.28 | 8.40 | +5.88 |
| 2 | sequential | 3 | 20% | 88.90 | 93.11 | -4.21 | 9.61 | 6.01 | 10.81 | 6.46 | +4.36 |
| 2 | sequential | 5 | 20% | 86.59 | 91.65 | -5.06 | 7.51 | 4.57 | 8.67 | 4.99 | +3.68 |
| 2 | sequential | 7 | 20% | 85.60 | 91.03 | -5.43 | 6.37 | 4.00 | 7.45 | 4.40 | +3.05 |
| 2 | sequential | 13 | 20% | 84.46 | 90.26 | -5.80 | 4.72 | 2.79 | 5.59 | 3.09 | +2.50 |
| 3 | interleaved | 3 | 20% | 97.11 | 97.24 | -0.13 | 4.94 | 4.78 | 5.08 | 4.92 | +0.17 |
| 3 | interleaved | 5 | 20% | 96.65 | 96.74 | -0.09 | 4.51 | 4.46 | 4.66 | 4.61 | +0.06 |
| 3 | interleaved | 7 | 20% | 96.54 | 96.77 | -0.23 | 4.22 | 3.99 | 4.37 | 4.12 | +0.25 |
| 3 | interleaved | 13 | 20% | 96.69 | 96.91 | -0.22 | 3.60 | 3.42 | 3.72 | 3.53 | +0.19 |
| 3 | sequential | 3 | 20% | 97.04 | 97.23 | -0.19 | 2.56 | 2.46 | 2.64 | 2.53 | +0.12 |
| 3 | sequential | 5 | 20% | 96.42 | 96.67 | -0.25 | 2.00 | 1.88 | 2.07 | 1.94 | +0.13 |
| 3 | sequential | 7 | 20% | 96.14 | 96.40 | -0.26 | 1.69 | 1.60 | 1.76 | 1.66 | +0.10 |
| 3 | sequential | 13 | 20% | 95.82 | 96.10 | -0.28 | 1.24 | 1.19 | 1.29 | 1.24 | +0.05 |
| 4 | interleaved | 3 | 20% | 95.76 | 97.00 | -1.24 | 7.29 | 4.88 | 7.61 | 5.03 | +2.58 |
| 4 | interleaved | 5 | 20% | 95.10 | 96.61 | -1.50 | 6.64 | 4.29 | 6.99 | 4.44 | +2.55 |
| 4 | interleaved | 7 | 20% | 94.97 | 95.65 | -0.68 | 6.22 | 5.12 | 6.55 | 5.35 | +1.20 |
| 4 | interleaved | 13 | 20% | 95.27 | 95.93 | -0.67 | 5.31 | 4.28 | 5.58 | 4.47 | +1.11 |
| 4 | sequential | 3 | 20% | 95.68 | 96.42 | -0.74 | 3.75 | 2.87 | 3.92 | 2.98 | +0.94 |
| 4 | sequential | 5 | 20% | 94.79 | 96.61 † | -1.82 | 2.92 | 4.29 | 3.08 | 4.44 | -1.35 |
| 4 | sequential | 7 | 20% | 94.42 | 95.31 | -0.89 | 2.48 | 1.91 | 2.63 | 2.00 | +0.63 |
| 4 | sequential | 13 | 20% | 94.02 | 94.94 | -0.92 | 1.85 | 1.39 | 1.97 | 1.47 | +0.50 |
| 2 | interleaved | 13 | 100% | 97.80 | 99.51 | -1.70 | 2.61 | 0.43 | 2.67 | 0.43 | +2.24 |
| 2 | sequential | 13 | 100% | 97.20 | 99.43 | -2.24 | 1.00 | 0.24 | 1.03 | 0.24 | +0.78 |
| 3 | interleaved | 13 | 100% | 99.81 | 99.91 | -0.10 | 0.12 | 0.11 | 0.12 | 0.11 | +0.01 |
| 3 | sequential | 13 | 100% | 99.78 | 99.89 | -0.11 | 0.05 | 0.04 | 0.05 | 0.04 | +0.01 |
| 4 | interleaved | 13 | 100% | 100.06 | 99.70 | +0.35 | 0.23 | 0.21 | 0.23 | 0.21 | +0.01 |
| 4 | sequential | 13 | 100% | 100.03 | 99.68 | +0.36 | 0.20 | 0.20 | 0.20 | 0.20 | +0.00 |

## Phase dispersion (Tables 2 and 4)

D = mean over slices of the per-slice dispersion (degrees), SD across slices, D/D0 relative to each pulse's own single-slice D0.

| n | order | NS | gap | D ours | SD | D paper | SD | D/D0 ours | paper | Δ |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | interleaved | 3 | 20% | 15.79 | 1.03 | 4.80 | 0.40 | 0.964 | 1.890 | -0.926 |
| 2 | interleaved | 5 | 20% | 15.70 | 0.93 | 5.34 | 1.94 | 0.958 | 2.102 | -1.144 |
| 2 | interleaved | 7 | 20% | 15.68 | 0.85 | 5.15 | 0.54 | 0.957 | 2.028 | -1.071 |
| 2 | interleaved | 13 | 20% | 15.73 | 0.67 | 4.93 | 0.80 | 0.960 | 1.941 | -0.981 |
| 2 | sequential | 3 | 20% | 15.76 | 0.54 | 4.43 | 1.22 | 0.962 | 1.744 | -0.782 |
| 2 | sequential | 5 | 20% | 15.63 | 0.41 | 4.80 | 1.04 | 0.954 | 1.890 | -0.936 |
| 2 | sequential | 7 | 20% | 15.57 | 0.34 | 4.90 | 0.84 | 0.950 | 1.929 | -0.979 |
| 2 | sequential | 13 | 20% | 15.47 | 0.24 | 4.93 | 0.62 | 0.944 | 1.941 | -0.997 |
| 3 | interleaved | 3 | 20% | 10.92 | 0.02 | 2.90 | 0.26 | 1.001 | 1.648 | -0.647 |
| 3 | interleaved | 5 | 20% | 10.92 | 0.02 | 3.18 | 0.97 | 1.001 | 1.807 | -0.806 |
| 3 | interleaved | 7 | 20% | 10.91 | 0.02 | 3.12 | 0.40 | 1.000 | 1.773 | -0.772 |
| 3 | interleaved | 13 | 20% | 10.89 | 0.04 | 3.10 | 0.55 | 0.998 | 1.761 | -0.763 |
| 3 | sequential | 3 | 20% | 10.92 | 0.01 | 2.65 | 0.72 | 1.001 | 1.506 | -0.505 |
| 3 | sequential | 5 | 20% | 10.92 | 0.01 | 2.85 | 0.59 | 1.001 | 1.619 | -0.618 |
| 3 | sequential | 7 | 20% | 10.91 | 0.02 | 2.93 | 0.49 | 1.001 | 1.665 | -0.664 |
| 3 | sequential | 13 | 20% | 10.89 | 0.04 | 3.02 | 0.37 | 0.998 | 1.716 | -0.717 |
| 4 | interleaved | 3 | 20% | 13.87 | 0.01 | 4.42 | 1.58 | 0.999 | 2.009 | -1.010 |
| 4 | interleaved | 5 | 20% | 13.86 | 0.01 | 5.58 | 3.70 | 0.999 | 2.536 | -1.537 |
| 4 | interleaved | 7 | 20% | 13.86 | 0.01 | 4.12 | 1.26 | 0.999 | 1.873 | -0.874 |
| 4 | interleaved | 13 | 20% | 13.83 | 0.04 | 3.76 | 0.72 | 0.996 | 1.709 | -0.713 |
| 4 | sequential | 3 | 20% | 13.87 | 0.00 | 3.96 | 0.55 | 0.999 | 1.800 | -0.801 |
| 4 | sequential | 5 | 20% | 13.86 | 0.00 | 5.58 † | 3.70 | 0.999 | 2.536 | -1.537 |
| 4 | sequential | 7 | 20% | 13.86 | 0.01 | 4.11 | 1.10 | 0.998 | 1.868 | -0.870 |
| 4 | sequential | 13 | 20% | 13.82 | 0.04 | 4.20 | 0.88 | 0.996 | 1.909 | -0.913 |
| 2 | interleaved | 13 | 100% | 16.23 | 0.14 | 4.63 | 0.63 | 0.990 | 1.823 | -0.833 |
| 2 | sequential | 13 | 100% | 16.22 | 0.14 | 4.65 | 0.65 | 0.990 | 1.831 | -0.841 |
| 3 | interleaved | 13 | 100% | 10.81 | 0.09 | 2.90 | 0.38 | 0.991 | 1.648 | -0.657 |
| 3 | sequential | 13 | 100% | 10.81 | 0.09 | 2.91 | 0.38 | 0.991 | 1.653 | -0.662 |
| 4 | interleaved | 13 | 100% | 13.75 | 0.12 | 3.41 | 0.42 | 0.991 | 1.550 | -0.559 |
| 4 | sequential | 13 | 100% | 13.75 | 0.12 | 3.42 | 0.42 | 0.991 | 1.555 | -0.564 |

## Summary, NS = 13, gap 20 %

| n | order | S0/S0(n=3) ours | paper | mean % ours | paper | CV % ours | paper | D0 ours | paper | D/D0 ours | paper |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | interleaved | 1.0023 | 0.9887 | 88.50 | 92.73 | 14.28 | 8.40 | 16.39 | 2.54 | 0.960 | 1.941 |
| 2 | sequential | 1.0023 | 0.9887 | 84.46 | 90.26 | 5.59 | 3.09 | 16.39 | 2.54 | 0.944 | 1.941 |
| 3 | interleaved | 1.0000 | 1.0000 | 96.69 | 96.91 | 3.72 | 3.53 | 10.91 | 1.76 | 0.998 | 1.761 |
| 3 | sequential | 1.0000 | 1.0000 | 95.82 | 96.10 | 1.29 | 1.24 | 10.91 | 1.76 | 0.998 | 1.716 |
| 4 | interleaved | 0.9592 | 0.9589 | 95.27 | 95.93 | 5.58 | 4.47 | 13.88 | 2.20 | 0.996 | 1.709 |
| 4 | sequential | 0.9592 | 0.9589 | 94.02 | 94.94 | 1.97 | 1.47 | 13.88 | 2.20 | 0.996 | 1.909 |

## Improvement of ±3π over ±2π and ±4π (sequential, NS = 13, gap 20 %)

Signal: 100 × (mean/S0 of ±3π − mean/S0 of the other). Dispersion (lower is better): 100 × (D/D0 of the other − D/D0 of ±3π). Both in percentage points.

| quantity | vs | ours | paper reported | formula on paper's numbers |
|---|---|---|---|---|
| signal | ±2π | 11.36 | 5.83 | 5.83 |
| dispersion | ±2π | -5.44 | 22.86 | 22.50 |
| signal | ±4π | 1.80 | 1.04 | 1.16 |
| dispersion | ±4π | -0.24 | 20.00 | 19.32 |

## Checks: do the paper's qualitative claims hold in our data?

- **PASS**: interleaved mean > sequential mean for every n and NS. int − seq: min +0.07, max +4.04 pp
- **PASS**: interleaved SD > sequential SD for every n and NS. SD ratio int/seq: 1.80..2.90
- **PASS**: ±3π (n = 3) keeps the highest mean % of S0 (all NS, both orders). interleaved NS13: n2 88.50, n3 96.69, n4 95.27; sequential NS13: n2 84.46, n3 95.82, n4 94.02
- **FAIL**: gap 100 %: every slice within 1 % of S0. min S/S0: n2 int 94.93, n2 seq 96.74, n3 int 99.64, n3 seq 99.66, n4 int 99.75, n4 seq 99.83
- **FAIL**: first pass: interleaved odd slices = S0 and sequential slices 2..NS equal (both within 0.5 % of S0, all NS). n2: odd max dev 0.41 %, seq 2..13 spread 0.53 %; n3: odd max dev 0.16 %, seq 2..13 spread 0.16 %; n4: odd max dev 0.18 %, seq 2..13 spread 0.28 %
- **PASS**: sequential damage on the +z side only for ±3π and ±4π (slice 7, loss vs single-slice profile, +z > 5×|−z|). n2: +z 6.590, −z 6.357; n3: +z 3.140, −z 0.175; n4: +z 4.672, −z 0.170
- **FAIL**: dispersion rises with NS (D at NS 13 > D at NS 3). n2 int: 15.79→15.70→15.68→15.73; n2 seq: 15.76→15.63→15.57→15.47; n3 int: 10.92→10.92→10.91→10.89; n3 seq: 10.92→10.92→10.91→10.89; n4 int: 13.87→13.86→13.86→13.83; n4 seq: 13.87→13.86→13.86→13.82

4/7 checks pass.
