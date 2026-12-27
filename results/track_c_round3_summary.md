# Track C Round 3 showdown (untested hypotheses; local data + msprime only; 0 bytes downloaded)

## Test 1: edge-slop control (real HGDP)
- Full window (28 homozygous-carrier stretches): pi_within 0.02497, d_xy 0.12213, pi/d_xy 0.1661 (median of per-locus ratios) / 0.2044 (ratio of medians); HG-vs-Yoruba 0.03305 (n=8).
- Full-window per bp: pi_within_bp 5.88e-4, d_xy_bp 3.10e-3, SNP density 0.0253/bp.
- Inner 60% / inner 40% on real data: NOT COMPUTED. The per-site HGDP genotype slices were deleted as scratch after the apples-to-apples round, no copy is left on the box, and Round 3 allows 0 GB of downloads. Inner-core columns in track_c_edge_trim_control.tsv are marked NA. Re-fetching the 28 loci would take about 168 MB and needs approval.
- Simulation-side trim (Mode 1, phased all carriers): trimming lowers pi_within and leaves d_xy the same or slightly higher, so pi/d_xy falls. Example, Model A: d_xy 0.274 -> 0.277 -> 0.278; ratio 0.070 -> 0.034 -> 0.029.
- Per bp, real d_xy_bp (3.10e-3) is HIGHER than every model's homozygous-carrier d_xy_bp (2.23e-3 to 2.49e-3). Real per-site d_xy (~0.12) is lower than simulated (~0.29) because real SNP density is about 3x higher (0.0253 vs ~0.008 per bp). This points to a per-segregating-site denominator effect, not a younger split.

## Test 2/3: showdown (medians; Mode H = phased, homozygous carriers only, all SNPs; benchmark = real homozygous carriers)
| | Real hom | A 1.3/1.2 Ma, 120 ka pulse | B 1.2 Ma m=2e-5 | B2 1.2 Ma m=1e-4 | D 550 ka | D 600 ka | D 700 ka | E Cousins 1.5 Ma/300 ka 20% |
|---|---|---|---|---|---|---|---|---|
| pi_within | 0.02497 | 0.02977 | 0.03905 | 0.03460 | 0.04454 | 0.03568 | 0.03235 | 0.03539 |
| d_xy | 0.12213 | 0.29488 | 0.30510 | 0.30190 | 0.31215 | 0.29790 | 0.29431 | 0.28961 |
| pi/d_xy (per-locus median) | 0.16612 | 0.10807 | 0.12301 | 0.11215 | 0.13277 | 0.11969 | 0.10262 | 0.12019 |
| pi/d_xy (ratio of medians) | 0.20443 | 0.10097 | 0.12800 | 0.11461 | 0.14269 | 0.11976 | 0.10993 | 0.12221 |
| HG vs YRI (sim: San vs Yor hom carriers) | 0.03305 | 0.05006 (n=16) | 0.08146 | 0.04474 | 0.05110 | 0.04660 | 0.06020 | 0.04548 |
| d_xy per bp (Mode H) | 0.003099 | 0.002232 | 0.002327 | 0.002349 | 0.002490 | 0.002372 | 0.002352 | 0.002460 |
| pi_within per bp (Mode H) | 0.000588 | 0.000245 | 0.000295 | 0.000264 | 0.000323 | 0.000288 | 0.000254 | 0.000290 |
| cM median | 0.02068 (RD35) / 0.02153 (U54) | 0.02549 | 0.01631 | 0.01383 | 0.01297 | 0.01452 | 0.01367 | 0.01750 |
| KS / MW vs REAL_DEEP 35 | | 0.081 / 0.143 | 0.060 / 0.333 | 0.0080 / 0.035 | 0.00034 / 0.016 | 0.0037 / 0.049 | 0.026 / 0.060 | 0.058 / 0.419 |
| KS / MW vs Uncensored 54 | | 0.135 / 0.325 | 0.0030 / 0.059 | 9.7e-5 / 0.0015 | 2.6e-6 / 5.8e-4 | 4.1e-5 / 0.0026 | 0.0011 / 0.0045 | 0.0020 / 0.088 |

Notes: same pipeline as track_c_apples_to_apples. Recombination rates are drawn per replicate from the empirical span rates, not fixed at r=1e-8. mu=1.25e-8, 400 kb, 800 reps (400 for D 550/700), 8 workers. Simulations label only San and Yoruba, so San-vs-Yoruba stands in for HG-vs-Yoruba. Model D uses ghost Ne 10,000 and a 5% pulse at 120 ka. Model E uses a 20% merger at 300 ka, with the San/Yoruba split at 220 ka.
