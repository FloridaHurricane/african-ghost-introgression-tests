# Testing African Ghost-Population Introgression Against Weakly Structured Stems and Deep Mergers

**Author:** R. Taylor (Independent Researcher)  
**Date:** December 2026  
**Version:** v1.0  
**Repository:** https://github.com/FloridaHurricane/african-ghost-introgression-tests

Third paper in a series on deeply diverged haplotype stretches in sub-Saharan African genomes. The manuscript, figures, analysis scripts, and verified result tables are released here as open science files. A Zenodo archival DOI: [10.5281/zenodo.25440377](https://doi.org/10.5281/zenodo.25440377) (concept DOI: [10.5281/zenodo.25440376](https://doi.org/10.5281/zenodo.25440376)).

## Abstract summary
Deeply diverged haplotype stretches in sub-Saharan African genomes are compatible with several demographic histories, including introgression from an unsampled "ghost" population, long-term weakly structured African stems, and a deep ancestral split followed by a later merger. This paper tests these alternatives with neutrality and recombination controls, phasing-free homozygous-carrier diversity, and genetic lengths on the HapMap II recombination map, compared against coalescent simulations (`msprime 1.4.5`).

## Highlights
- Across 50 intact stretches in seven HGDP African populations (104 individuals), stretch-marker Hudson *F*<sub>ST</sub> (median 0.03065) did not differ from 18,994 flanking background SNPs, and 26 of 50 stretches were intergenic, with none overlapping HLA or other classic balancing-selection candidate genes.
- Local recombination rates were indistinguishable from length-matched background for the `REAL_DEEP` set (*n* = 35; *p* = 0.55), the uncensored set (*n* = 54; *p* = 0.59), and the HGDP intact set (*n* = 50; *p* = 0.89).
- In a five-model showdown scored on 28 homozygous-carrier stretches, a ghost-population pulse model with a ~1.3 Ma split and a ~120 ka pan-African pulse (Model A) was the only model not rejected on genetic lengths, whereas weakly structured stems (Models B and B2), younger 550–700 ka ghost splits (Model D), and the Cousins et al. (2025) 1.5 Ma split with a 20% merger at 300 ka (Model E) were rejected on the uncensored 54 (KS *p* ≤ 0.0030).
- Restricting to African-polymorphic sites resolved an apparent two-fold deficit in carrier-to-non-carrier divergence (*d*<sub>xy</sub> = 0.2658; 0.2506 in the inner 60%), matching Model A (0.262–0.285).
- A calibrated Model A variant with a 100–160 ka pulse window still underpredicted inner-60% within-carrier diversity by about two-fold; this residual is reported as an open constraint.
- All demographic interpretations are untested hypotheses pending recovery of ancient African DNA.

## Contents
- `paper/paper3.pdf` — compiled manuscript, 12 pages, US Letter, with four embedded figures and tables.
- `paper/paper3.md` — manuscript source in Markdown.
- `paper/paper3.tex` — LaTeX version converted from `paper3.md` by `paper/md_to_tex.py`.
- `paper/build_pdf.py` — builds `paper3.pdf` from `paper3.md` (Markdown to HTML to headless Chrome).
- `paper/md_to_tex.py` — converts `paper3.md` to `paper3.tex`.
- `paper/make_figures.py` — regenerates all four figures directly from the result files.
- `figures/` — four figures, each as a 300-DPI PNG and a vector PDF:
  - `fig1_neutrality_recombination` — Track A *F*<sub>ST</sub> neutrality controls and Track B recombination-map controls.
  - `fig2_five_model_showdown` — Round 3 genetic lengths and homozygous-carrier diversity across the five model classes.
  - `fig3_quality_and_edge_trim` — African-polymorphic *d*<sub>xy</sub> resolution, stretch-versus-flank quality audits, and inner-core edge trimming.
  - `fig4_model_a_calibration_sweep` — Model A calibration sweep versus real full-stretch and inner-core statistics.
- `scripts/` — Phase 3 analysis scripts:
  - `fetch_hgdp_slices.py`, `hgdp_common.py`, `tbi_http.py` — HGDP high-coverage slice retrieval and shared helpers (`tbi_http.py` is the byte-range Tabix/VCF fetcher also used for Paper 2).
  - `track_a_hgdp_fst_selection.py`, `track_a_empirical_fst_null.py` — Track A neutrality and selection controls.
  - `track_b_cm_and_blind.py` — Track B recombination-map genetic lengths and the chr19–22 blind scan.
  - `track_c_model_tiebreaker.py`, `track_c_empirical_tiebreaker.py`, `track_c_homozygous_check.py`, `track_c_apples_to_apples.py`, `track_c_apples_compare.py`, `track_c_round3_sim.py`, `track_c_round3_compare.py`, `track_c_round4_sweep.py` — Track C model comparisons, homozygous-carrier checks, the five-model showdown, and the calibration and edge-trim sweep.
- `results/` — verified Phase 3 JSON, TSV, and Markdown result tables for Tracks A–C, including the Round 3 and Round 4 summaries.

## Reproducing
The scripts were run from the original working layout and use absolute paths under `/workspace/ghost-dna/` (Phase 2 inputs in `/workspace/ghost-dna/phase2/`, Phase 3 outputs in `/workspace/ghost-dna/phase3/`). To rerun them, place the `results/` files in `/workspace/ghost-dna/phase3/` and the scripts in the same directory, or edit the path constants at the top of each script. `paper/make_figures.py` reads the result files from `/workspace/ghost-dna/phase3/` and writes figures to `/workspace/ghost-dna/phase3/paper3/figures/`. Simulations require `msprime 1.4.5`; figures and the PDF build use `numpy`, `matplotlib`, and `markdown`.

Some scripts read upstream inputs from the Paper 2 working tree (stretch catalogs, the HapMap II GRCh37 recombination maps, and HGDP sanity-check tables). Primary genotype data are public: 1000 Genomes Project (Phase 3 GRCh37 and NYGC 30× GRCh38), the HGDP high-coverage call set, and HapMap II recombination maps. Intermediate genotype slices (`.npz`) and simulation caches (`.pkl`) are regenerated by the scripts and are not included here.

## Related work
- Paper 1: Taylor, R. (2026). *Deeply Diverged African Haplotypes Challenge Models of Ancestral Structure and Ghost Admixture* (v4.3). Zenodo. https://doi.org/10.5281/zenodo.25414502. GitHub: https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna
- Paper 2: Taylor, R. (2026). *Archaic Demography and Pan-African Structure Shape Deeply Diverged African Haplotypes*. Zenodo. https://doi.org/10.5281/zenodo.25437678. GitHub: https://github.com/FloridaHurricane/pan-african-deep-haplotypes

## License
Code is released under the MIT License. The manuscript, figures, and result tables are licensed under Creative Commons Attribution 4.0 International (CC BY 4.0). See `LICENSE`.
