# Track C Round 4: final edge-trim, density and Model A sweep checks (untested hypotheses)

Download: 522,340,005 bytes (522.3 MB) for the 28 homozygous-carrier loci with +/-50 kb flanks. This is over the 250 MB ceiling; no further downloads were made. Temporary slices deleted afterwards.

## Real-data edge trim (28 stretches, carrier labels fixed to the full-stretch homozygous carriers)
| | Full 100% | Inner 60% | Inner 40% | Inner 60% re-called | Inner 40% re-called |
|---|---|---|---|---|---|
| pi_within | 0.02497 | 0.01783 | 0.01609 | 0.01758 (n=27) | 0.01650 (n=23) |
| d_xy | 0.12213 | 0.11486 | 0.11909 | 0.12132 | 0.13095 |
| pi/d_xy per-locus median | 0.16612 | 0.13231 | 0.13367 | 0.14420 | 0.13473 |
| pi/d_xy ratio of medians | 0.20443 | 0.15524 | 0.13509 | 0.14492 | 0.12601 |
| pi_within_bp | 5.879e-4 | 4.796e-4 | 3.874e-4 | 4.301e-4 | 3.968e-4 |
| d_xy_bp | 3.099e-3 | 3.122e-3 | 3.025e-3 | 3.178e-3 | 3.257e-3 |
| HG vs Yoruba | 0.03305 (n=8) | 0.02828 (n=8) | 0.02607 (n=8) | 0.02828 (n=6) | 0.02655 (n=6) |
| SNP density, all biallelic records /bp | 0.02527 | 0.02442 | 0.02454 | | |
| SNP density, segregating in 104 Africans /bp | 0.01210 | 0.01225 | 0.01172 | | |
| pi_within / d_xy per segregating site | 0.04803 / 0.26580 | 0.03912 / 0.25062 | 0.03474 / 0.24851 | | |

Paired Wilcoxon full vs inner 60%: pi_within p=0.011, d_xy p=0.386, pi/d_xy p=0.025, d_xy_bp p=0.465.
Retention: with fixed labels all 28 keep >=2 homozygous carriers. Re-calling inside the inner 60% leaves 27 of 28 with >=2 homozygous carriers (23 with the identical homozygous set). Re-calling inside the inner 40% leaves 23 of 28.

## Density and artifact checks
- All biallelic records: stretch 0.02527/bp vs +/-50 kb flank 0.02410/bp, median ratio 1.035, Wilcoxon p=0.026.
- PASS: 0.02494 vs 0.02381.
- Segregating within the 104 Africans: 0.01210 vs 0.01156, ratio 1.06, p=0.0004.
- Median 51.8% of biallelic records inside the stretches are monomorphic in the 104 Africans (ALT only in non-African HGDP samples).
- Non-PASS fraction: stretch 1.5%, flank 1.7%. ExcHet flag: ~0%.
- HWE observed/expected heterozygosity: all 104 in stretch 0.968, non-carriers 0.961, flank 0.970. Het carriers 1.61, which is expected for heterozygotes carrying one deep copy.

## Model A sweep (Mode H, phased homozygous carriers, all SNPs; 600 reps x 400 kb)
| | Real full | Real inner60 | A_base full | A_base inner60 | A_empMu full | A_empMu inner60 | A_bigGhost full | A_bigGhost inner60 | A_widePulse full | A_widePulse inner60 |
|---|---|---|---|---|---|---|---|---|---|---|
| pi_within | 0.02497 | 0.01783 | 0.02987 | 0.02074 | 0.03254 | 0.02249 | 0.02701 | 0.01845 | 0.03291 | 0.02164 |
| d_xy (per all records real / per seg site sim) | 0.12213 | 0.11486 | 0.3009 | 0.3078 | 0.2674 | 0.2817 | 0.2621 | 0.2683 | 0.2696 | 0.2847 |
| d_xy real per segregating site | 0.26580 | 0.25062 | | | | | | | | |
| pi/d_xy | 0.1661 | 0.1323 | 0.1101 | 0.0649 | 0.1187 | 0.0808 | 0.1046 | 0.0665 | 0.1215 | 0.0764 |
| pi_within_bp | 5.88e-4 | 4.80e-4 | 2.42e-4 | 1.63e-4 | 3.55e-4 | 2.42e-4 | 2.87e-4 | 1.94e-4 | 3.40e-4 | 2.32e-4 |
| d_xy_bp | 3.10e-3 | 3.12e-3 | 2.26e-3 | 2.37e-3 | 2.90e-3 | 2.99e-3 | 2.81e-3 | 2.93e-3 | 2.83e-3 | 2.97e-3 |
| HG vs YRI (sim San vs Yor) | 0.03305 | 0.02828 | 0.05155 | 0.03641 | 0.04030 | 0.03281 | 0.04967 | 0.03444 | 0.03712 | 0.02740 |
| cM median (RD35 0.02068 / U54 0.02153) | | | 0.02571 | | 0.02422 | | 0.02634 | | 0.02380 | |
| KS / MW vs RD35 | | | 0.078 / 0.144 | | 0.159 / 0.122 | | 0.070 / 0.057 | | 0.132 / 0.270 | |
| KS / MW vs U54 | | | 0.144 / 0.326 | | 0.162 / 0.294 | | 0.047 / 0.133 | | 0.146 / 0.569 | |
