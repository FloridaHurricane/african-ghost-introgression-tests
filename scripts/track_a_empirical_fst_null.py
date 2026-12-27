#!/usr/bin/env python3
"""Phase 3 Track A (empirical): Fst of the 50 intact HGDP stretches vs frequency-matched flanking background SNPs.

Background: biallelic SNPs in the +/-25 kb flanks around each stretch (stretch span excluded), PASS only,
no missing genotypes in the 7 African populations.
Two observed statistics per stretch:
  (1) stretch-haplotype marker: presence/absence of the intact stretch (stored Paper 2 hom/het/n counts);
  (2) mean per-SNP Fst over the stretch's defining SNPs (polarised to the deep allele).
Frequency matching: background SNPs restricted to pooled 7-pop deep/minor AF in the range spanned by the
stretches (and a 10-16% subset), plus a frequency-stratified comparison (background median Fst in the
empirical AF bin of each stretch, 2% bins) with a stratified permutation test."""
import sys, json, csv
import numpy as np
from scipy import stats
sys.path.insert(0, "/workspace/ghost-dna/phase3")
from hgdp_common import *

OUT = "/workspace/ghost-dna/phase3"
rng = np.random.default_rng(20261219)
stored = json.load(open("/workspace/ghost-dna/phase2/paper2_checks/final_3checks/check_a_hgdp_full_sanity.json"))["loci"]

def hudson_from_counts(counts):
    num = den = 0.0
    k = len(counts)
    for i in range(k):
        for j in range(i + 1, k):
            x1, n1 = counts[i]; x2, n2 = counts[j]
            if n1 < 2 or n2 < 2: continue
            p1, p2 = x1 / n1, x2 / n2
            pw = (2 * p1 * (1 - p1) * n1 / (n1 - 1) + 2 * p2 * (1 - p2) * n2 / (n2 - 1)) / 2
            pb = p1 * (1 - p2) + p2 * (1 - p1)
            num += pb - pw; den += pb
    return num / den if den > 0 else np.nan

def wc_from_geno(geno):
    r = len(geno)
    n = np.array([g[0] for g in geno], float)
    p = np.array([(g[1] + 2 * g[2]) / (2 * g[0]) for g in geno])
    h = np.array([g[1] / g[0] for g in geno])
    nbar = n.mean(); nc = (r * nbar - (n ** 2).sum() / (r * nbar)) / (r - 1)
    pbar = (n * p).sum() / (r * nbar)
    s2 = (n * (p - pbar) ** 2).sum() / ((r - 1) * nbar)
    hbar = (n * h).sum() / (r * nbar)
    a = (nbar / nc) * (s2 - (1 / (nbar - 1)) * (pbar * (1 - pbar) - ((r - 1) / r) * s2 - 0.25 * hbar))
    b = (nbar / (nbar - 1)) * (pbar * (1 - pbar) - ((r - 1) / r) * s2 - ((2 * nbar - 1) / (4 * nbar)) * hbar)
    c = 0.5 * hbar
    dd = a + b + c
    return a / dd if dd > 0 else np.nan

def snp_stats(Gm, pops):
    """Gm: dosage rows (sites x indiv), already oriented to the allele of interest."""
    out = []
    for g in Gm:
        counts, geno = [], []
        for p in POPS:
            x = g[pops == p]
            counts.append((int(x.sum()), 2 * len(x)))
            geno.append((len(x), int((x == 1).sum()), int((x == 2).sum())))
        out.append((hudson_from_counts(counts), wc_from_geno(geno)))
    return np.array(out)

bg_rows, stretch_rows, def_rows_all = [], [], []
for k in range(50):
    d = load(k); der = derive(d)
    pos, G, pops = d["pos"], d["G"], d["pops"]
    # stretch-haplotype marker from stored counts
    counts, geno = [], []
    for p in POPS:
        q = stored[k]["pops"][p]
        counts.append((2 * q["hom"] + q["het"], 2 * q["n"]))
        geno.append((q["n"], q["het"], q["hom"]))
    pooled = sum(x for x, n in cnt_n) if (cnt_n := counts) else 0
    pooled_af = sum(x for x, n in counts) / sum(n for x, n in counts)
    row = {"id": d["id"], "pooled_af": pooled_af, "marker_hudson": hudson_from_counts(counts), "marker_wc": wc_from_geno(geno)}
    # defining SNP Fst (deep allele)
    st, fc, fh, deep = carrier_status(d, der)
    Dd = deep.copy(); Dd[Dd < 0] = 0
    s = snp_stats(Dd, pops)
    row["defsnp_hudson_mean"] = float(np.nanmean(s[:, 0])); row["defsnp_wc_mean"] = float(np.nanmean(s[:, 1]))
    row["n_def"] = int(len(der["def_rows"]))
    row["defsnp_pooled_af_mean"] = float(np.mean(Dd.sum(axis=1) / (2 * Dd.shape[1])))
    stretch_rows.append(row)
    # background flanks
    flank = ((pos >= d["s38"] - 25000) & (pos < d["s38"])) | ((pos > d["e38"]) & (pos <= d["e38"] + 25000))
    for i in np.where(flank)[0]:
        if d["filt"][i] != "PASS": continue
        g = G[i]
        if (g < 0).any(): continue
        af_alt = g.mean() / 2
        maf = min(af_alt, 1 - af_alt)
        if maf <= 0: continue
        gm = g if af_alt <= 0.5 else 2 - g
        h_, w_ = snp_stats(gm[None, :], pops)[0]
        bg_rows.append({"locus": d["id"], "pos": int(pos[i]), "maf": float(maf), "hudson": h_, "wc": w_})

bg = bg_rows
bg_maf = np.array([b["maf"] for b in bg]); bg_h = np.array([b["hudson"] for b in bg]); bg_w = np.array([b["wc"] for b in bg])
st_af = np.array([r["pooled_af"] for r in stretch_rows])

def compare(obs, bgv, label):
    obs = np.asarray(obs, float); obs = obs[~np.isnan(obs)]
    bgv = np.asarray(bgv, float); bgv = bgv[~np.isnan(bgv)]
    mw_two = stats.mannwhitneyu(obs, bgv, alternative="two-sided").pvalue
    # permutation on difference of means
    allv = np.concatenate([obs, bgv]); n = len(obs); obs_diff = obs.mean() - bgv.mean()
    cnt_lo = cnt_hi = 0; reps = 10000
    for _ in range(reps):
        rng.shuffle(allv)
        dd = allv[:n].mean() - allv[n:].mean()
        cnt_lo += dd <= obs_diff; cnt_hi += dd >= obs_diff
    return {"label": label, "n_obs": int(len(obs)), "n_bg": int(len(bgv)),
            "obs_median": round(float(np.median(obs)), 5), "obs_mean": round(float(obs.mean()), 5),
            "bg_median": round(float(np.median(bgv)), 5), "bg_mean": round(float(bgv.mean()), 5),
            "mannwhitney_p_two_sided": float(mw_two),
            "perm_p_obs_lower": (cnt_lo + 1) / (reps + 1), "perm_p_obs_higher": (cnt_hi + 1) / (reps + 1)}

lo, hi = st_af.min(), st_af.max()
in_range = (bg_maf >= lo) & (bg_maf <= hi)
in_1016 = (bg_maf >= 0.10) & (bg_maf <= 0.16)
res = {
    "background_total_flank_snps": len(bg),
    "stretch_pooled_af_range": [round(float(lo), 4), round(float(hi), 4)],
    "background_in_stretch_af_range": int(in_range.sum()),
    "background_af_10_16pct": int(in_1016.sum()),
    "marker_vs_bg_matched_range": {"hudson": compare([r["marker_hudson"] for r in stretch_rows], bg_h[in_range], "stretch marker Hudson"),
                                    "wc": compare([r["marker_wc"] for r in stretch_rows], bg_w[in_range], "stretch marker WC")},
    "marker_vs_bg_10_16": {"hudson": compare([r["marker_hudson"] for r in stretch_rows], bg_h[in_1016], "stretch marker Hudson vs AF10-16 bg"),
                           "wc": compare([r["marker_wc"] for r in stretch_rows], bg_w[in_1016], "stretch marker WC vs AF10-16 bg")},
    "defsnp_vs_bg_matched_range": {"hudson": compare([r["defsnp_hudson_mean"] for r in stretch_rows], bg_h[in_range], "defining-SNP mean Hudson"),
                                   "wc": compare([r["defsnp_wc_mean"] for r in stretch_rows], bg_w[in_range], "defining-SNP mean WC")},
}

# frequency-stratified: for each stretch, background SNPs within +/-0.01 of its pooled AF
def strat(key, bgv):
    diffs, pct = [], []
    bg_by = []
    for r in stretch_rows:
        m = np.abs(bg_maf - r["pooled_af"]) <= 0.01
        b = bgv[m]; b = b[~np.isnan(b)]
        bg_by.append(b)
        diffs.append(r[key] - np.median(b)); pct.append(float((b < r[key]).mean() * 100))
    diffs = np.array(diffs)
    obs = diffs.mean()
    # sign-flip permutation
    reps = 20000
    cnt = 0
    for _ in range(reps):
        s = rng.choice([-1, 1], len(diffs))
        cnt += abs((s * diffs).mean()) >= abs(obs)
    w = stats.wilcoxon(diffs)
    return {"mean_diff_obs_minus_bg_bin_median": round(float(obs), 5), "median_diff": round(float(np.median(diffs)), 5),
            "n_stretches_below_bg_bin_median": int((diffs < 0).sum()), "median_bg_percentile": round(float(np.median(pct)), 1),
            "signflip_p_two_sided": (cnt + 1) / (reps + 1), "wilcoxon_p": float(w.pvalue),
            "median_bg_bin_size": int(np.median([len(b) for b in bg_by]))}
res["stratified_marker_hudson"] = strat("marker_hudson", bg_h)
res["stratified_marker_wc"] = strat("marker_wc", bg_w)
res["stratified_defsnp_hudson"] = strat("defsnp_hudson_mean", bg_h)

# background Fst overall
res["background_hudson_summary"] = {"all_median": round(float(np.nanmedian(bg_h)), 5), "matched_range_median": round(float(np.nanmedian(bg_h[in_range])), 5),
                                    "matched_range_mean": round(float(np.nanmean(bg_h[in_range])), 5)}

out = {"track": "A_empirical_null", "results": res, "stretches": stretch_rows}
json.dump(out, open(f"{OUT}/track_a_empirical_fst_null.json", "w"), indent=2, default=float)
with open(f"{OUT}/track_a_empirical_fst_null.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["id", "pooled_af", "marker_hudson", "marker_wc", "n_def", "defsnp_hudson_mean", "defsnp_wc_mean", "defsnp_pooled_af_mean"])
    for r in stretch_rows:
        w.writerow([r["id"], round(r["pooled_af"], 5), round(r["marker_hudson"], 5), round(r["marker_wc"], 5), r["n_def"],
                    round(r["defsnp_hudson_mean"], 5), round(r["defsnp_wc_mean"], 5), round(r["defsnp_pooled_af_mean"], 5)])
with open(f"{OUT}/track_a_empirical_background_snps.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["locus", "pos", "maf", "hudson", "wc"])
    for b in bg: w.writerow([b["locus"], b["pos"], round(b["maf"], 5), round(b["hudson"], 5), round(b["wc"], 5)])
print(json.dumps(res, indent=1, default=float))
