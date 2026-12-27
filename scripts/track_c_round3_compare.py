#!/usr/bin/env python3
"""Round 3 showdown comparison: real homozygous-carrier stretches vs Models A, B, B2, D (550/600/700 ka), E."""
import csv, json, pickle
import numpy as np
from scipy import stats

P3 = "/workspace/ghost-dna/phase3"
P2 = "/workspace/ghost-dna/phase2"
HG = {"San", "Mbuti", "Biaka"}
sim = pickle.load(open(f"{P3}/scratch/round3_sim.pkl", "rb"))

def med(x):
    x = np.array([v for v in x if v is not None and np.isfinite(v)], float)
    return (int(len(x)), float(np.median(x)) if len(x) else None)

def get(b, path):
    cur = b
    for p in path.split("."):
        if not isinstance(cur, dict) or p not in cur: return None
        cur = cur[p]
    return cur

def summ_blocks(bl, mode):
    pi = [get(b, f"{mode}.pi_within") for b in bl]
    dx = [get(b, f"{mode}.dxy") for b in bl]
    rt = [get(b, f"{mode}.pi_over_dxy") for b in bl]
    pi = [v for v in pi if v is not None]; dx = [v for v in dx if v is not None]
    npi, mpi = med(pi); ndx, mdx = med(dx); nrt, mrt = med(rt)
    sy = [get(b, f"{mode}.san_vs_yor_car") for b in bl]
    return {"n_blocks": len(bl), "pi_within": {"n": npi, "median": mpi}, "dxy": {"n": ndx, "median": mdx},
            "pi_over_dxy_median_of_per_locus": {"n": nrt, "median": mrt},
            "pi_over_dxy_ratio_of_medians": (mpi / mdx) if (mpi is not None and mdx) else None,
            "san_vs_yor_hom_proxy_for_HG_vs_YRI": {"n": med(sy)[0], "median": med(sy)[1]},
            "_vals": {"pi_within": pi, "dxy": dx, "pi_over_dxy": [v for v in rt if v is not None], "sy": [v for v in sy if v is not None and np.isfinite(v)]}}

def perbp(bl):
    out = {}
    for key in ("mode1_pi_within_bp", "mode1_dxy_bp", "snp_density_per_bp"):
        n, m = med([b.get(key) for b in bl]); out[key] = {"n": n, "median": m}
    # Mode H per bp (homozygous carriers only)
    for key in ("pi_within", "dxy"):
        vals = []
        for b in bl:
            v = get(b, f"modeH_hom_all.{key}")
            if v is None or not np.isfinite(v) or not b["kb"]: continue
            vals.append(v * b["n_all_sites"] / (b["kb"] * 1000.0))
        n, m = med(vals); out[f"modeH_hom_{key}_bp"] = {"n": n, "median": m}
    return out

# empirical
cat = {r["id"]: r for r in csv.DictReader(open(f"{P2}/phase1_ref/catalog_full.tsv"), delimiter="\t")}
emp_rows = list(csv.DictReader(open(f"{P3}/track_c_homozygous_empirical.tsv"), delimiter="\t"))
E = []
for r in emp_rows:
    c = cat[r["id"]]; span = int(c["e38"]) - int(c["b38"])
    pops = r["hom_pops"].split(",")
    f = lambda k: float(r[k])
    E.append({"id": r["id"], "n_hom": int(r["n_hom_carriers"]), "hom_pops": r["hom_pops"], "span_bp": span,
              "n_sites_all": int(r["n_sites_all"]), "pi": f("pi_within_all"), "dxy": f("dxy_all"),
              "ratio": f("pi_over_dxy_all"), "hg_yor": f("hg_vs_yor_all"),
              "both_hg_yor": any(p in HG for p in pops) and "Yoruba" in pops,
              "density": int(r["n_sites_all"]) / span,
              "pi_bp": f("pi_within_all") * int(r["n_sites_all"]) / span,
              "dxy_bp": f("dxy_all") * int(r["n_sites_all"]) / span,
              "hg_yor_bp": f("hg_vs_yor_all") * int(r["n_sites_all"]) / span})
assert len(E) == 28
emp = {"n": 28, "n_both_hg_yor": sum(e["both_hg_yor"] for e in E),
       "pi_within": med([e["pi"] for e in E]), "dxy": med([e["dxy"] for e in E]),
       "pi_over_dxy_median_of_per_locus": med([e["ratio"] for e in E]),
       "hg_vs_yor": med([e["hg_yor"] for e in E]),
       "snp_density_per_bp": med([e["density"] for e in E]),
       "pi_within_bp": med([e["pi_bp"] for e in E]), "dxy_bp": med([e["dxy_bp"] for e in E]),
       "hg_vs_yor_bp": med([e["hg_yor_bp"] for e in E])}
emp["pi_over_dxy_ratio_of_medians"] = emp["pi_within"][1] / emp["dxy"][1]

# cM empirical
u = list(csv.DictReader(open(f"{P2}/paper2_checks/part2_uncensored_54.tsv"), delimiter="\t"))
cm54 = np.array([float(r["new_cm_strict"]) for r in u])
cm35 = np.array([float(r["new_cm_strict"]) for r in u if float(r["n_def_strict"]) >= 30 and float(r["n_def_strict"]) / float(r["new_kb_strict"]) >= 0.8])
assert len(cm35) == 35

def ks_mw(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2: return None
    return {"n_emp": len(a), "n_sim": len(b), "median_emp": float(np.median(a)), "median_sim": float(np.median(b)),
            "ks_p": float(stats.ks_2samp(a, b).pvalue), "mannwhitney_p": float(stats.mannwhitneyu(a, b).pvalue)}

models = {}
for m, bl in sim.items():
    rec = {"n_blocks": len(bl),
           "n_blocks_with_ge2_hom_carriers": sum(1 for b in bl if "modeH_hom_all" in b),
           "modeH_hom_all": summ_blocks([b for b in bl if "modeH_hom_all" in b], "modeH_hom_all"),
           "mode1_phased_all": summ_blocks(bl, "mode1_phased_all"),
           "mode3_unph_all": summ_blocks(bl, "mode3_unph_all"),
           "mode1_phased_all_inner60": summ_blocks(bl, "mode1_phased_all_inner60"),
           "mode1_phased_all_inner40": summ_blocks(bl, "mode1_phased_all_inner40"),
           "per_bp": perbp(bl)}
    cms = [b["cM"] for b in bl]
    rec["cM"] = {"n": len(cms), "median": float(np.median(cms)),
                 "vs_REAL_DEEP_35": ks_mw(cm35, cms), "vs_uncensored_54": ks_mw(cm54, cms)}
    rec["tests_vs_empirical_homozygous"] = {}
    hv = rec["modeH_hom_all"]["_vals"]
    for stat, ev in (("pi_within", [e["pi"] for e in E]), ("dxy", [e["dxy"] for e in E]),
                     ("pi_over_dxy", [e["ratio"] for e in E]), ("sy", [e["hg_yor"] for e in E])):
        rec["tests_vs_empirical_homozygous"][stat] = ks_mw(ev, hv[stat])
    pb = rec["per_bp"]
    rec["per_bp_tests_modeH_vs_empirical"] = {
        "pi_within_bp": ks_mw([e["pi_bp"] for e in E], [get(b, "modeH_hom_all.pi_within") * b["n_all_sites"] / (b["kb"] * 1000.0) for b in bl if "modeH_hom_all" in b and b["kb"]]),
        "dxy_bp": ks_mw([e["dxy_bp"] for e in E], [get(b, "modeH_hom_all.dxy") * b["n_all_sites"] / (b["kb"] * 1000.0) for b in bl if "modeH_hom_all" in b and b["kb"]])}
    models[m] = rec

# strip private vals for json, keep for printing
def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items() if k != "_vals"}
    if isinstance(o, list): return [clean(v) for v in o]
    return o

out = {"note": "Round 3. Empirical inner-core edge trim NOT computed: site-level HGDP genotypes were deleted as scratch after the apples-to-apples round and the 0 GB download rule forbids re-fetching.",
       "recombination_note": "Same pipeline as track_c_apples_to_apples: recombination rate drawn per replicate from empirical span rates (part2_uncensored_54 span_cM_per_Mb), not fixed r=1e-8; mu=1.25e-8; 400 kb; 800 reps (400 for D_550 and D_700); 8 workers.",
       "empirical_homozygous": emp, "models": clean(models),
       "empirical_cM": {"REAL_DEEP_35": {"n": 35, "median": float(np.median(cm35))}, "uncensored_54": {"n": 54, "median": float(np.median(cm54))}}}
json.dump(out, open(f"{P3}/scratch/round3_partial.json", "w"), indent=1, default=float)

def f(x, n=5):
    return "NA" if x is None else (f"{x:.{n}g}")
print("EMP", json.dumps(emp))
for m, r in models.items():
    h = r["modeH_hom_all"]
    print(f"\n{m}: blocks={r['n_blocks']} homblocks={r['n_blocks_with_ge2_hom_carriers']}")
    print("  H hom:", f(h['pi_within']['median']), f(h['dxy']['median']), "ratio med/locus", f(h['pi_over_dxy_median_of_per_locus']['median']), "ratio of meds", f(h['pi_over_dxy_ratio_of_medians']), "sy", f(h['san_vs_yor_hom_proxy_for_HG_vs_YRI']['median']), "n_sy", h['san_vs_yor_hom_proxy_for_HG_vs_YRI']['n'])
    for mode in ("mode1_phased_all", "mode3_unph_all", "mode1_phased_all_inner60", "mode1_phased_all_inner40"):
        x = r[mode]
        print(f"  {mode}:", f(x['pi_within']['median']), f(x['dxy']['median']), f(x['pi_over_dxy_median_of_per_locus']['median']), f(x['pi_over_dxy_ratio_of_medians']), "sy", f(x['san_vs_yor_hom_proxy_for_HG_vs_YRI']['median']))
    print("  perbp:", {k: f(v['median'], 4) for k, v in r['per_bp'].items()})
    print("  cM", f(r['cM']['median']), "RD35 ks/mw", f(r['cM']['vs_REAL_DEEP_35']['ks_p'], 3), f(r['cM']['vs_REAL_DEEP_35']['mannwhitney_p'], 3),
          "U54 ks/mw", f(r['cM']['vs_uncensored_54']['ks_p'], 3), f(r['cM']['vs_uncensored_54']['mannwhitney_p'], 3))
    print("  H tests:", {k: (f(v['ks_p'], 3), f(v['mannwhitney_p'], 3)) for k, v in r['tests_vs_empirical_homozygous'].items() if v})
    print("  perbp tests:", {k: (f(v['ks_p'], 3), f(v['mannwhitney_p'], 3)) for k, v in r['per_bp_tests_modeH_vs_empirical'].items() if v})

