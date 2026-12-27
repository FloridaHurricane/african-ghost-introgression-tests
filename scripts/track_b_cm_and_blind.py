#!/usr/bin/env python3
"""Phase 3 Track B: genetic-map (cM) calibration of deep stretches + blind no-OOA-filter scan.
All inputs read from disk. No downloads. Untested-hypothesis work; open data only."""
import csv, json, math, os
import numpy as np
from scipy import stats

P2 = "/workspace/ghost-dna/phase2"
MAPDIR = f"{P2}/paper2_checks/recomb_map"
OUT = "/workspace/ghost-dna/phase3"
rng = np.random.default_rng(20261219)

maps = {}
def load_map(ch):
    ch = str(ch).replace("chr", "")
    if ch not in maps:
        pos, cm = [], []
        with open(f"{MAPDIR}/genetic_map_GRCh37_chr{ch}.txt") as f:
            next(f)
            for ln in f:
                p = ln.split()
                pos.append(int(p[1])); cm.append(float(p[3]))
        maps[ch] = (np.array(pos), np.array(cm))
    return maps[ch]

def cm_at(ch, x):
    pos, cm = load_map(ch)
    return float(np.interp(x, pos, cm))

def seg(ch, s, e):
    L_bp = e - s
    L_cm = cm_at(ch, e) - cm_at(ch, s)
    return L_bp, L_cm, (L_cm / (L_bp / 1e6) if L_bp > 0 else float("nan"))

# ---------- stretch sets ----------
sets = {}
# REAL_DEEP 35 (GRCh37 uncensored spans)
rd = []
unc = list(csv.DictReader(open(f"{P2}/paper2_checks/part2_uncensored_54.tsv"), delimiter="\t"))
for r in unc:
    kb = float(r["new_kb_strict"]); nd = int(r["n_def_strict"])
    if nd >= 30 and nd / kb >= 0.80:
        rd.append({"id": r["stretch"], "ch": r["stretch"].split(":")[0][3:], "s": int(r["new_start"]), "e": int(r["new_end"]),
                   "stored_cm": float(r["new_cm_strict"])})
sets["REAL_DEEP_35"] = rd
sets["uncensored_54"] = [{"id": r["stretch"], "ch": r["stretch"].split(":")[0][3:], "s": int(r["new_start"]), "e": int(r["new_end"]),
                        "stored_cm": float(r["new_cm_strict"])} for r in unc]
# 50 HGDP intact (Paper 1 catalog GRCh37 windows)
cat = {r["id"]: r for r in csv.DictReader(open(f"{P2}/phase1_ref/catalog_full.tsv"), delimiter="\t")}
hg = json.load(open(f"{P2}/paper2_checks/final_3checks/check_a_hgdp_full_sanity.json"))["loci"]
sets["HGDP_intact_50"] = [{"id": x["id"], "ch": cat[x["id"]]["ch"], "s": int(cat[x["id"]]["pos0"]), "e": int(cat[x["id"]]["pos1"]),
                          "hgdp_def_span_kb": x["span_kb"]} for x in hg]
# Top 10 NYGC 30x (GRCh37 Phase3 spans + GRCh38 30x spans)
t10 = list(csv.DictReader(open(f"{P2}/paper2_draft/tables/Table_S4_NYGC30x_Top10.tsv"), delimiter="\t"))
sets["NYGC30x_top10_GRCh37spans"] = [{"id": r["locus_id"], "ch": r["chrom"], "s": int(r["grch37_start"]), "e": int(r["grch37_end"]),
                                    "nygc30x_kb": float(r["nygc30x_kb"]), "status": r["status"]} for r in t10]

# ---------- background ----------
# genome-wide background rate distribution: non-overlapping 34-kb windows across chr1-22 (map span)
bg_rates_34 = []
chrom_len = {}
for ch in range(1, 23):
    pos, cm = load_map(ch)
    chrom_len[str(ch)] = int(pos[-1])
    for s in range(int(pos[0]), int(pos[-1]) - 34000, 34000):
        bg_rates_34.append(seg(ch, s, s + 34000)[2])
bg_rates_34 = np.array(bg_rates_34)

def matched_bg(stretches, n_per=200):
    """length-matched random windows on the same chromosome"""
    out = []
    for st in stretches:
        L = st["e"] - st["s"]
        hi = chrom_len[str(st["ch"])] - L
        for s in rng.integers(1, hi, n_per):
            out.append(seg(st["ch"], int(s), int(s) + L)[2])
    return np.array(out)

rows = []
summary = {}
for name, sts in sets.items():
    rates, cms, kbs = [], [], []
    for st in sts:
        bp, cm, rate = seg(st["ch"], st["s"], st["e"])
        st.update({"kb": round(bp / 1000, 2), "cM": round(cm, 5), "cM_per_Mb": round(rate, 4)})
        pct = float((bg_rates_34 < rate).mean() * 100)
        st["bg_percentile_34kb_windows"] = round(pct, 1)
        rows.append({"set": name, **{k: st.get(k) for k in ("id", "ch", "s", "e", "kb", "cM", "cM_per_Mb", "bg_percentile_34kb_windows", "stored_cm", "nygc30x_kb", "status")}})
        rates.append(rate); cms.append(cm); kbs.append(bp / 1000)
    rates = np.array(rates)
    bg = matched_bg(sts)
    mw = stats.mannwhitneyu(rates, bg, alternative="two-sided")
    ks = stats.ks_2samp(rates, bg)
    # length-matched percentile of each stretch within its own matched background
    summ = {
        "n": len(sts),
        "median_kb": round(float(np.median(kbs)), 2), "median_cM": round(float(np.median(cms)), 5),
        "median_cM_per_Mb": round(float(np.median(rates)), 4), "mean_cM_per_Mb": round(float(np.mean(rates)), 4),
        "n_rate_zero": int((rates == 0).sum()),
        "length_matched_bg_n": int(len(bg)),
        "length_matched_bg_median_cM_per_Mb": round(float(np.median(bg)), 4),
        "length_matched_bg_mean_cM_per_Mb": round(float(np.mean(bg)), 4),
        "ratio_median_rate_stretch_over_bg": round(float(np.median(rates) / np.median(bg)), 3) if np.median(bg) > 0 else None,
        "mannwhitney_p_two_sided": float(mw.pvalue), "ks_p": float(ks.pvalue),
        "frac_below_bg_median": round(float((rates < np.median(bg)).mean()), 3),
        "frac_below_10th_pct_bg": round(float((rates < np.percentile(bg, 10)).mean()), 3),
        "median_bg_percentile_34kb": round(float(np.median([st["bg_percentile_34kb_windows"] for st in sts])), 1),
    }
    if "stored_cm" in sts[0]:
        d = [abs(st["cM"] - st["stored_cm"]) for st in sts]
        summ["max_abs_diff_vs_stored_new_cm_strict"] = round(float(max(d)), 5)
    summary[name] = summ

# top-10 subset: long (>=100 kb in 30x) vs coldspot
top_long = [st for st in sets["NYGC30x_top10_GRCh37spans"] if st["nygc30x_kb"] >= 100]
summary["NYGC30x_top10_validated_ge100kb"] = {
    "n": len(top_long),
    "rates_cM_per_Mb": {st["id"]: st["cM_per_Mb"] for st in top_long},
    "median_cM_per_Mb": round(float(np.median([st["cM_per_Mb"] for st in top_long])), 4),
    "median_cM": round(float(np.median([st["cM"] for st in top_long])), 5),
}
bg_summary = {"genomewide_34kb_windows_n": int(len(bg_rates_34)),
              "median_cM_per_Mb": round(float(np.median(bg_rates_34)), 4),
              "mean_cM_per_Mb": round(float(np.mean(bg_rates_34)), 4),
              "p10": round(float(np.percentile(bg_rates_34, 10)), 4),
              "p90": round(float(np.percentile(bg_rates_34, 90)), 4),
              "map": "HapMap II GRCh37 (lifted), paper2_checks/recomb_map"}

# ---------- blind scan: only chr19-22 exist on disk ----------
def cp_ratio_ci(k, n, alpha=0.05):
    lo = 0.0 if k == 0 else stats.beta.ppf(alpha / 2, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(1 - alpha / 2, k + 1, n - k)
    f = lambda p: p / (1 - p) if p < 1 else float("inf")
    return round(f(lo), 3), round(f(hi), 3)

blocks = []
for ch in ("19", "20", "21", "22"):
    for r in csv.DictReader(open(f"{P2}/paper2_checks/part3b_no_ooa/part3b_chr{ch}.tsv"), delimiter="\t"):
        blocks.append(r)

def blind_stats(bl):
    den = sum(1 for b in bl if b["cat_2way"] == "Den_only")
    vin = sum(1 for b in bl if b["cat_2way"] == "Vin_only")
    n = den + vin
    lo, hi = cp_ratio_ci(den, n) if n else (None, None)
    return {"n_blocks": len(bl), "Den_only": den, "Vin_only": vin,
            "ratio": round(den / vin, 3) if vin else None,
            "binom_p_two_sided": float(stats.binomtest(den, n, 0.5).pvalue) if n else None,
            "clopper_pearson_95CI_ratio": [lo, hi]}

blind = {
    "scope": "chr19-22 ONLY (the only chromosomes with Part 3B blind-scan output on disk)",
    "chr1_18_status": "NOT RUN: 1000G chr1-18 VCFs and archaic VCFs for chr1-18 are not on disk; Paper 2 streamed them (1.78 GB archaic download for chr19-22 alone), which exceeds the 50 MB download cap",
    "ALL_no_OOA_filter": blind_stats(blocks),
    "AFR_private_med_ooa_le_1.5pct": blind_stats([b for b in blocks if float(b["med_ooa"]) <= 0.015]),
    "OOA_present_med_ooa_gt_1.5pct": blind_stats([b for b in blocks if float(b["med_ooa"]) > 0.015]),
    "per_chrom": {ch: blind_stats([b for b in blocks if b["ch"] == ch]) for ch in ("19", "20", "21", "22")},
    "paper2_reference": json.load(open(f"{P2}/paper2_checks/part3b_no_ooa/part3b_summary.json")),
    "pre_split_archaic_Ne_null": {"range": "1.13:1 (homozygous-block) to 1.59:1 (diploid-block)",
        "source": "paper2_draft/tables/Table_S2_Part4_Simulations.tsv model B_realistic_Ne"},
}
ref = blind["paper2_reference"]
blind["reproduces_paper2"] = (blind["ALL_no_OOA_filter"]["Den_only"] == ref["ALL_no_OOA_filter"]["Den_only"] and
                             blind["ALL_no_OOA_filter"]["Vin_only"] == ref["ALL_no_OOA_filter"]["Vin_only"])
r_ = blind["ALL_no_OOA_filter"]["ratio"]
blind["ratio_inside_null_1.13_1.59"] = bool(1.13 <= r_ <= 1.59)

# Paper 1 genome-wide (chr1-22) catalog ratio, from disk, for context only (OOA-filtered catalog, different definition)
from collections import Counter
p1v = Counter(r["verdict"] for r in csv.DictReader(open(f"{P2}/phase1_ref/catalog_full.tsv"), delimiter="\t"))
d1, v1 = p1v["Verified-Denisovan-derived"], p1v["Verified-Neanderthal-derived"]
lo, hi = cp_ratio_ci(d1, d1 + v1)
paper1_ctx = {"note": "Paper 1 verified catalog, chr1-22, OOA-filtered discovery (NOT the blind no-OOA scan); context only",
              "verdict_counts": dict(p1v), "Den_only": d1, "Nea_only": v1, "ratio": round(d1 / v1, 3),
              "binom_p_two_sided": float(stats.binomtest(d1, d1 + v1, 0.5).pvalue), "clopper_pearson_95CI_ratio": [lo, hi]}

out = {"track": "B", "downloads_bytes": 0, "background": bg_summary, "recomb_calibration": summary,
       "blind_scan": blind, "paper1_genomewide_catalog_context": paper1_ctx}
json.dump(out, open(f"{OUT}/track_b_cm_and_chr1_22_blind.json", "w"), indent=2)
cols = ["set", "id", "ch", "s", "e", "kb", "cM", "cM_per_Mb", "bg_percentile_34kb_windows", "stored_cm", "nygc30x_kb", "status"]
with open(f"{OUT}/track_b_cm_and_chr1_22_blind.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader()
    for r in rows: w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})
with open(f"{OUT}/track_b_blind_scan_chr19_22_blocks.tsv", "w") as f:
    cols2 = list(blocks[0].keys()); w = csv.DictWriter(f, fieldnames=cols2, delimiter="\t"); w.writeheader(); w.writerows(blocks)
print(json.dumps({"background": bg_summary, "recomb": summary}, indent=1))
print(json.dumps({k: v for k, v in blind.items() if k != "paper2_reference"}, indent=1))
print(json.dumps(paper1_ctx, indent=1))
