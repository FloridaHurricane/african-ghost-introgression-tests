#!/usr/bin/env python3
"""Phase 3 Track C (empirical): carrier diversity inside the 50 intact HGDP stretches vs msprime Model A/B.

HGDP Sanger 2019 calls are UNPHASED, so deep-stretch haplotypes are reconstructed per carrier individual:
  * homozygous carrier (both gene copies deep): dosage d in {0,1,2} deep copies -> allele frequency d/2;
    expected difference between one copy of i and one copy of j = p_i(1-p_j)+p_j(1-p_i).
  * heterozygous carrier (one deep + one non-deep copy): sites where the individual is homozygous are
    unambiguous (both copies carry that allele); at sites where the individual is heterozygous, the deep
    copy carries the deep allele IF the other (non-deep) copy carries the non-deep allele, i.e. the site
    separates carriers from non-carriers. We treat a site as diagnostic when non-carrier frequency of the
    deep allele <= 0.10 and carrier frequency >= 0.70; het sites that are not diagnostic are set missing.
    With this rule het carriers contribute one reconstructed deep haplotype (missing at ambiguous sites).
  * non-carriers: dosage-based, as for homozygous carriers.
Statistics are computed on two site sets: (a) the Paper 2 defining SNPs (matches the simulation, which
used defining SNPs only) and (b) all biallelic SNPs across the stretch span (sensitivity)."""
import sys, json, csv
import numpy as np
from scipy import stats
sys.path.insert(0, "/workspace/ghost-dna/phase3")
from hgdp_common import *

OUT = "/workspace/ghost-dna/phase3"
rng = np.random.default_rng(20261219)

def build_copies(d, der, site_rows, use_pass_only=False):
    """Return list of deep copies [(ind, p_deep_array)], list of non-carrier individuals' dosage arrays."""
    st, fc, fh, deep_def = carrier_status(d, der)
    G = d["G"][site_rows].astype(float)  # alt dosage
    # deep allele orientation per site: for defining sites known; for other sites infer from carrier vs non-carrier freq
    car_ind = np.isin(st, ["hom_carrier", "het_carrier"])
    non_ind = st == "non_carrier"
    alt_freq_car = np.nanmean(np.where(G[:, car_ind] < 0, np.nan, G[:, car_ind]), axis=1) / 2
    deep_is_alt = alt_freq_car >= 0.5
    # override defining sites with stored orientation
    def_map = {r: a for r, a in zip(der["def_rows"], der["deep_is_alt"])}
    for k, r in enumerate(site_rows):
        if r in def_map: deep_is_alt[k] = def_map[r]
    DG = np.where(G < 0, np.nan, np.where(deep_is_alt[:, None], G, 2 - G))  # deep-allele dosage
    # diagnostic site: non-carrier deep freq <= 0.10 and carrier deep freq >= 0.70
    # carrier-presence fractions (fraction of individuals carrying >=1 deep copy), matching Paper 2's defining-SNP rule
    pres = lambda M: np.nanmean(np.where(np.isnan(M), np.nan, (M >= 1).astype(float)), axis=1)
    f_non = pres(DG[:, non_ind])
    f_car = pres(DG[:, car_ind])
    diagnostic = (f_non <= 0.10) & (f_car >= 0.70)
    copies = []  # (individual, pop, vector in [0,1] or nan)
    for i in np.where(st == "hom_carrier")[0]:
        v = DG[:, i] / 2
        copies.append((i, d["pops"][i], v, "hom"))
        copies.append((i, d["pops"][i], v, "hom"))
    for i in np.where(st == "het_carrier")[0]:
        x = DG[:, i]
        v = np.full(len(x), np.nan)
        v[x == 0] = 0.0; v[x == 2] = 1.0
        het = x == 1
        v[het & diagnostic] = 1.0
        copies.append((i, d["pops"][i], v, "het"))
    non = [(i, d["pops"][i], DG[:, i] / 2) for i in np.where(non_ind)[0]]
    return copies, non, st, diagnostic

def pdiff(a, b):
    """expected allele difference between copy a and copy b (values = P(deep allele))."""
    m = ~(np.isnan(a) | np.isnan(b))
    if m.sum() == 0: return np.nan, 0
    return float((a[m] * (1 - b[m]) + b[m] * (1 - a[m])).mean()), int(m.sum())

def mean_pairs(A, B, exclude_same_ind=False):
    vals = []
    for x in A:
        for y in B:
            if exclude_same_ind and x[0] == y[0]: continue
            if x is y: continue
            v, n = pdiff(x[2], y[2])
            if n > 0: vals.append(v)
    return float(np.mean(vals)) if vals else np.nan, len(vals)

def locus_stats(k, site_mode):
    d = load(k); der = derive(d)
    pos = d["pos"]
    if site_mode == "defining":
        site_rows = der["def_rows"]
    else:
        site_rows = np.where((pos >= d["s38"]) & (pos <= d["e38"]))[0]
    copies, non, st, diag = build_copies(d, der, site_rows)
    out = {"id": d["id"], "site_mode": site_mode, "n_sites": int(len(site_rows)), "n_copies": len(copies),
           "n_hom_carriers": int((st == "hom_carrier").sum()), "n_het_carriers": int((st == "het_carrier").sum()),
           "n_non": len(non)}
    # pi_within: distinct deep copies (exclude the two copies of the same homozygous individual)
    pw = []
    for a in range(len(copies)):
        for b in range(a + 1, len(copies)):
            if copies[a][0] == copies[b][0]: continue
            v, n = pdiff(copies[a][2], copies[b][2])
            if n: pw.append(v)
    out["pi_within"] = float(np.mean(pw)) if pw else np.nan
    dx = []
    for c in copies:
        for nn in non:
            v, n = pdiff(c[2], nn[2])
            if n: dx.append(v)
    out["dxy"] = float(np.mean(dx)) if dx else np.nan
    out["pi_over_dxy"] = out["pi_within"] / out["dxy"] if out["dxy"] and out["dxy"] > 0 else np.nan
    def sub(pop):
        return [c for c in copies if c[1] == pop]
    yor = sub("Yoruba")
    for p, key in (("San", "san"), ("Mbuti", "mbuti"), ("Biaka", "biaka")):
        A = sub(p)
        v, n = mean_pairs(A, yor, exclude_same_ind=True) if A and yor else (np.nan, 0)
        out[f"{key}_vs_yor_car"] = v
        out[f"n_{key}_copies"] = len(A)
    v, n = mean_pairs(yor, yor, exclude_same_ind=True) if len(yor) >= 2 else (np.nan, 0)
    # mean_pairs double counts; fine for mean
    out["yor_vs_yor_car"] = v
    out["n_yor_copies"] = len(yor)
    for key in ("san", "mbuti", "biaka"):
        a, b = out[f"{key}_vs_yor_car"], out["yor_vs_yor_car"]
        out[f"{key}_vs_yor_over_yor_vs_yor"] = a / b if (b and b > 0 and not np.isnan(a)) else np.nan
    # missingness of reconstructed het-carrier haplotypes
    hetc = [c for c in copies if c[3] == "het"]
    out["het_carrier_missing_frac"] = float(np.mean([np.isnan(c[2]).mean() for c in hetc])) if hetc else np.nan
    return out

def summ(v):
    v = np.array([x for x in v if x is not None and not np.isnan(x)], float)
    if len(v) == 0: return {"n": 0}
    boots = [np.median(rng.choice(v, len(v))) for _ in range(5000)] if len(v) > 1 else [v[0]]
    return {"n": int(len(v)), "median": round(float(np.median(v)), 5), "mean": round(float(np.mean(v)), 5),
            "median_boot95": [round(float(np.percentile(boots, 2.5)), 5), round(float(np.percentile(boots, 97.5)), 5)]}

def cliffs(a, b):
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return round(float(2 * u / (len(a) * len(b)) - 1), 4)

def compare(emp, sim):
    emp = np.array([x for x in emp if not np.isnan(x)]); sim = np.array([x for x in sim if not np.isnan(x)])
    if len(emp) < 2 or len(sim) < 2: return {"n_emp": len(emp), "n_sim": len(sim)}
    return {"n_emp": int(len(emp)), "n_sim": int(len(sim)), "median_emp": round(float(np.median(emp)), 5),
            "median_sim": round(float(np.median(sim)), 5),
            "ks_p": float(stats.ks_2samp(emp, sim).pvalue),
            "mannwhitney_p": float(stats.mannwhitneyu(emp, sim, alternative="two-sided").pvalue),
            "cliffs_delta_emp_vs_sim": cliffs(emp, sim),
            "emp_percentile_in_sim": round(float((sim < np.median(emp)).mean() * 100), 1)}

sim = {"ModelA_ghost_pulse_120ka": [], "ModelB_weak_stems_1.2Ma": []}
with open(f"{OUT}/track_c_model_tiebreaker.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sim[r["model"]].append(r)
def simvals(m, key):
    return [float(r[key]) for r in sim[m] if r[key] not in ("", "nan")]
def simratio(m):
    out = []
    for r in sim[m]:
        try:
            a, b = float(r["san_vs_yor_car"]), float(r["yor_vs_yor_car"])
            if int(r["n_san_car"]) >= 1 and int(r["n_yor_car"]) >= 2 and b > 0: out.append(a / b)
        except ValueError: pass
    return out

results = {}
for mode in ("defining", "all_span"):
    rows = [locus_stats(k, mode) for k in range(50)]
    keys = ["pi_within", "dxy", "pi_over_dxy", "san_vs_yor_car", "mbuti_vs_yor_car", "biaka_vs_yor_car", "yor_vs_yor_car",
            "san_vs_yor_over_yor_vs_yor", "mbuti_vs_yor_over_yor_vs_yor", "biaka_vs_yor_over_yor_vs_yor"]
    S = {k: summ([r[k] for r in rows]) for k in keys}
    # pooled HG (San+Mbuti+Biaka) vs Yoruba ratio: median over loci of available HG comparisons
    hg_ratio = []
    for r in rows:
        vals = [r[f"{p}_vs_yor_car"] for p in ("san", "mbuti", "biaka") if not np.isnan(r[f"{p}_vs_yor_car"])]
        b = r["yor_vs_yor_car"]
        if vals and b and b > 0 and not np.isnan(b): hg_ratio.append(float(np.mean(vals)) / b)
    S["HG_vs_yor_over_yor_vs_yor"] = summ(hg_ratio)
    cmp = {}
    for key, simkey in (("pi_over_dxy", "pi_over_dxy"), ("pi_within", "pi_within"), ("dxy", "dxy"),
                        ("san_vs_yor_car", "san_vs_yor_car"), ("yor_vs_yor_car", "yor_vs_yor_car")):
        cmp[key] = {m: compare([r[key] for r in rows], simvals(m, simkey)) for m in sim}
    for key in ("san_vs_yor_over_yor_vs_yor", "HG_vs_yor_over_yor_vs_yor"):
        e = [r[key] for r in rows] if key.startswith("san") else hg_ratio
        cmp[key] = {m: compare(e, simratio(m)) for m in sim}
    results[mode] = {"summary": S, "comparison_to_sim": cmp, "rows": rows,
                     "median_het_carrier_missing_frac": float(np.nanmedian([r["het_carrier_missing_frac"] for r in rows]))}

simsum = {m: {k: summ(simvals(m, k)) for k in ("pi_within", "dxy", "pi_over_dxy", "san_vs_yor_car", "yor_vs_yor_car")} |
          {"san_vs_yor_over_yor_vs_yor": summ(simratio(m))} for m in sim}
out = {"track": "C_empirical", "hgdp_phasing": "unphased genotypes; het-carrier deep haplotypes reconstructed with diagnostic-site rule",
       "n_loci": 50, "simulation_summary": simsum, "results": results}
json.dump(out, open(f"{OUT}/track_c_empirical_tiebreaker.json", "w"), indent=2, default=float)
cols = ["site_mode", "id", "n_sites", "n_copies", "n_hom_carriers", "n_het_carriers", "n_non", "pi_within", "dxy", "pi_over_dxy",
        "n_san_copies", "n_mbuti_copies", "n_biaka_copies", "n_yor_copies", "san_vs_yor_car", "mbuti_vs_yor_car", "biaka_vs_yor_car",
        "yor_vs_yor_car", "san_vs_yor_over_yor_vs_yor", "mbuti_vs_yor_over_yor_vs_yor", "biaka_vs_yor_over_yor_vs_yor", "het_carrier_missing_frac"]
with open(f"{OUT}/track_c_empirical_tiebreaker.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(cols)
    for mode in results:
        for r in results[mode]["rows"]:
            w.writerow([round(r[c], 5) if isinstance(r[c], float) else r[c] for c in cols])
for mode in results:
    print("=====", mode, "het-carrier missing frac median", round(results[mode]["median_het_carrier_missing_frac"], 4))
    print(json.dumps(results[mode]["summary"], indent=0))
    print(json.dumps(results[mode]["comparison_to_sim"], indent=0))
print(json.dumps(simsum, indent=0))
