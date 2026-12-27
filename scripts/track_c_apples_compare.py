#!/usr/bin/env python3
"""Compare empirical HGDP Track C stats with apples-to-apples simulated modes; write JSON + TSV."""
import json, csv, pickle
import numpy as np
from scipy import stats
rng = np.random.default_rng(20261219)
OUT = "/workspace/ghost-dna/phase3"
sim = pickle.load(open(f"{OUT}/scratch/apples_sim.pkl", "rb"))
emp = json.load(open(f"{OUT}/track_c_empirical_tiebreaker.json"))["results"]
hom = json.load(open(f"{OUT}/scratch/homozygous_check_rows.json"))

def vals(v):
    return np.array([x for x in v if x is not None and not (isinstance(x, float) and np.isnan(x))], float)
def summ(v):
    v = vals(v)
    if len(v) == 0: return {"n": 0}
    b = [np.median(rng.choice(v, len(v))) for _ in range(4000)] if len(v) > 1 else [v[0]]
    return {"n": int(len(v)), "median": round(float(np.median(v)), 5), "mean": round(float(v.mean()), 5),
            "median_boot95": [round(float(np.percentile(b, 2.5)), 5), round(float(np.percentile(b, 97.5)), 5)]}
def cmp(e, s):
    e, s = vals(e), vals(s)
    if len(e) < 2 or len(s) < 2: return {"n_emp": int(len(e)), "n_sim": int(len(s))}
    u = stats.mannwhitneyu(e, s, alternative="two-sided").statistic
    return {"n_emp": int(len(e)), "n_sim": int(len(s)), "median_emp": round(float(np.median(e)), 5), "median_sim": round(float(np.median(s)), 5),
            "ks_p": float(stats.ks_2samp(e, s).pvalue), "mannwhitney_p": float(stats.mannwhitneyu(e, s).pvalue),
            "cliffs_delta_emp_vs_sim": round(float(2 * u / (len(e) * len(s)) - 1), 4)}

KEYS = ["pi_within", "dxy", "pi_over_dxy", "san_vs_yor_car", "yor_vs_yor_car", "san_vs_yor_over_yor_vs_yor"]
def sim_mode(m, mode, key):
    return [b[mode][key] for b in sim[m] if mode in b]

models = list(sim)
res = {"simulation": {}}
for m in models:
    res["simulation"][m] = {"n_blocks": len(sim[m]),
        "cM": summ([b["cM"] for b in sim[m]]), "kb": summ([b["kb"] for b in sim[m]])}
    for mode in ("mode1_phased_all", "mode1d_phased_def", "mode2_unph_def", "mode3_unph_all", "modeH_hom_all", "modeH_hom_def"):
        res["simulation"][m][mode] = {k: summ(sim_mode(m, mode, k)) for k in KEYS}
        # HG analogue in simulation = San-like; also record n of ratio

# empirical
ed = emp["defining"]["rows"]; ea = emp["all_span"]["rows"]
def emp_hg_ratio(rows):
    out = []
    for r in rows:
        v = [r[f"{p}_vs_yor_car"] for p in ("san", "mbuti", "biaka") if r[f"{p}_vs_yor_car"] is not None and not np.isnan(r[f"{p}_vs_yor_car"])]
        b = r["yor_vs_yor_car"]
        if v and b and b > 0 and not np.isnan(b): out.append(float(np.mean(v)) / b)
    return out
E = {
    "emp_unphased_defining": {k: [r[k] for r in ed] for k in KEYS} | {"hg_vs_yor_over_yor_vs_yor": emp_hg_ratio(ed)},
    "emp_unphased_all_span": {k: [r[k] for r in ea] for k in KEYS} | {"hg_vs_yor_over_yor_vs_yor": emp_hg_ratio(ea)},
    "emp_homozygous_all_span": {"pi_within": [r.get("pi_within_all") for r in hom], "dxy": [r.get("dxy_all") for r in hom],
                                "pi_over_dxy": [r.get("pi_over_dxy_all") for r in hom], "san_vs_yor_car": [r.get("san_vs_yor_all") for r in hom],
                                "hg_vs_yor_car": [r.get("hg_vs_yor_all") for r in hom], "yor_vs_yor_car": [r.get("yor_vs_yor_all") for r in hom],
                                "hg_vs_yor_over_yor_vs_yor": [r.get("hg_vs_yor_over_yor_vs_yor_all") for r in hom]},
    "emp_homozygous_defining": {"pi_within": [r.get("pi_within_def") for r in hom], "dxy": [r.get("dxy_def") for r in hom],
                                "pi_over_dxy": [r.get("pi_over_dxy_def") for r in hom], "hg_vs_yor_car": [r.get("hg_vs_yor_def") for r in hom]},
}
res["empirical"] = {k: {kk: summ(vv) for kk, vv in v.items()} for k, v in E.items()}
HG = {"San", "Mbuti", "Biaka"}
res["homozygous_counts"] = {"n_loci_with_ge2_hom_carriers": len(hom),
    "n_loci_with_hg_hom_and_yoruba_hom": sum(1 for r in hom if any(p in HG for p in r.get("hom_pops", [])) and "Yoruba" in r.get("hom_pops", [])),
    "n_loci_with_ge2_yoruba_hom": sum(1 for r in hom if r.get("hom_pops", []).count("Yoruba") >= 2)}
HG = {"San", "Mbuti", "Biaka"}
res["homozygous_counts"]["n_loci_with_hg_hom_and_yoruba_hom"] = sum(1 for r in hom if any(p in HG for p in r.get("hom_pops", [])) and "Yoruba" in r.get("hom_pops", []))

# comparisons: apples-to-apples pairings
pairings = [
    ("Mode 2 (unphased-mirror defining SNPs)", "emp_unphased_defining", "mode2_unph_def"),
    ("Mode 3 (unphased-mirror all SNPs)", "emp_unphased_all_span", "mode3_unph_all"),
    ("Mode 1 (true phased all SNPs) vs homozygous-carrier empirical all SNPs", "emp_homozygous_all_span", "mode1_phased_all"),
    ("Mode H (phased, homozygous carriers only, all SNPs) vs homozygous-carrier empirical all SNPs", "emp_homozygous_all_span", "modeH_hom_all"),
    ("Mode H-def (phased, homozygous carriers only, defining SNPs) vs homozygous empirical defining", "emp_homozygous_defining", "modeH_hom_def"),
    ("Original Track C benchmark (phased defining SNPs) vs empirical unphased defining", "emp_unphased_defining", "mode1d_phased_def"),
    ("Original Track C benchmark (phased defining SNPs) vs empirical unphased all SNPs [the apples-to-oranges check]", "emp_unphased_all_span", "mode1d_phased_def"),
]
res["comparisons"] = {}
tsv = []
for label, ek, mode in pairings:
    res["comparisons"][label] = {}
    for key in list(E[ek].keys()):
        res["comparisons"][label][key] = {}
        for m in models:
            sk = key
            if key == "hg_vs_yor_car": sk = "san_vs_yor_car"
            if key == "hg_vs_yor_over_yor_vs_yor": sk = "san_vs_yor_over_yor_vs_yor"
            c = cmp(E[ek][key], sim_mode(m, mode, sk))
            res["comparisons"][label][key][m] = c
            tsv.append({"comparison": label, "statistic": key, "model": m, **c})

# cM comparison: empirical REAL_DEEP_35 / uncensored_54
P2 = "/workspace/ghost-dna/phase2"
rd, un = [], []
for r in csv.DictReader(open(f"{P2}/paper2_checks/part2_uncensored_54.tsv"), delimiter="\t"):
    kb = float(r["new_kb_strict"]); nd = int(r["n_def_strict"]); cm = float(r["new_cm_strict"])
    un.append(cm)
    if nd >= 30 and nd / kb >= 0.80: rd.append(cm)
res["cM_length"] = {"empirical_REAL_DEEP_35": summ(rd), "empirical_uncensored_54": summ(un)}
for m in models:
    res["cM_length"][m] = {"sim": summ([b["cM"] for b in sim[m]]),
                           "ks_vs_REAL_DEEP_35": float(stats.ks_2samp(rd, [b["cM"] for b in sim[m]]).pvalue),
                           "ks_vs_uncensored_54": float(stats.ks_2samp(un, [b["cM"] for b in sim[m]]).pvalue)}

json.dump(res, open(f"{OUT}/track_c_apples_to_apples.json", "w"), indent=2, default=float)
cols = ["comparison", "statistic", "model", "n_emp", "n_sim", "median_emp", "median_sim", "ks_p", "mannwhitney_p", "cliffs_delta_emp_vs_sim"]
with open(f"{OUT}/track_c_apples_to_apples.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader()
    for r in tsv: w.writerow(r)
with open(f"{OUT}/track_c_apples_to_apples_sim_blocks.tsv", "w") as f:
    modes = ("mode1_phased_all", "mode1d_phased_def", "mode2_unph_def", "mode3_unph_all", "modeH_hom_all")
    cols2 = ["model", "kb", "cM", "n_def", "n_all_sites"] + [f"{mo}.{k}" for mo in modes for k in KEYS]
    w = csv.writer(f, delimiter="\t"); w.writerow(cols2)
    for m in models:
        for b in sim[m]:
            row = [m, round(b["kb"], 3), round(b["cM"], 6), b["n_def"], b["n_all_sites"]]
            for mo in modes:
                for k in KEYS:
                    v = b.get(mo, {}).get(k, "")
                    row.append(round(v, 6) if isinstance(v, float) else v)
            w.writerow(row)
with open(f"{OUT}/track_c_homozygous_empirical.tsv", "w") as f:
    ks = list(hom[0].keys())
    w = csv.writer(f, delimiter="\t"); w.writerow(ks)
    for r in hom: w.writerow([",".join(r[k]) if isinstance(r.get(k), list) else r.get(k, "") for k in ks])

# print compact
for k, v in res["empirical"].items():
    print("EMP", k, {kk: (vv.get("n"), vv.get("median"), vv.get("median_boot95")) for kk, vv in v.items()})
print("HOM", res["homozygous_counts"])
for m in models:
    for mode in ("mode1_phased_all", "mode1d_phased_def", "mode2_unph_def", "mode3_unph_all", "modeH_hom_all", "modeH_hom_def"):
        print("SIM", m[:8], mode, {k: (v.get("n"), v.get("median")) for k, v in res["simulation"][m][mode].items()})
for label, d in res["comparisons"].items():
    print("==", label)
    for key, dd in d.items():
        print("   ", key, {m[:8]: (c.get("n_emp"), c.get("n_sim"), c.get("median_emp"), c.get("median_sim"), None if c.get("ks_p") is None else float(f"{c['ks_p']:.3g}"), None if c.get("mannwhitney_p") is None else float(f"{c['mannwhitney_p']:.3g}")) for m, c in dd.items()})
print(json.dumps(res["cM_length"]))
