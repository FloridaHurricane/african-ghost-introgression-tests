#!/usr/bin/env python3
"""Phase 3 Track A: among-population differentiation of the 50 intact HGDP stretches + gene overlap.

DATA LIMITATION: the HGDP VCF slices are NOT on disk (Paper 2 streamed them by HTTP range from
Sanger; one 34-kb locus slice = ~6.2 MB, 50 loci would be ~300 MB > 50 MB cap). Only per-population
stretch carrier counts (hom/het/n) are on disk, so:
  * locus Fst is computed for the STRETCH as a single biallelic marker (present/absent haplotype),
    from the stored hom/het counts (Hudson and Weir-Cockerham estimators);
  * the empirical background-SNP null CANNOT be built from disk. Two surrogates are reported and
    labelled: (1) a multinomial sampling null (panmixia, same pooled frequency and sample sizes),
    (2) a count-level null matching the same 7-pop counts to genome-wide 1000G AFR differentiation
    is NOT possible either; instead a binomial-sampling null is the reference.
Gene overlap uses UCSC refGene (hg19) on disk. No downloads."""
import csv, gzip, json, math
import numpy as np
from scipy import stats

P2 = "/workspace/ghost-dna/phase2"
OUT = "/workspace/ghost-dna/phase3"
POPS = ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "BantuKenya", "BantuSouthAfrica"]
rng = np.random.default_rng(20261219)

loci = json.load(open(f"{P2}/paper2_checks/final_3checks/check_a_hgdp_full_sanity.json"))["loci"]
assert len(loci) == 50

def hudson(counts):
    """counts: list of (x_alt_copies, n_chromosomes). Hudson Fst averaged over population pairs (ratio of averages)."""
    num = den = 0.0
    ps = []
    for x, n in counts:
        ps.append((x / n, n) if n > 0 else (np.nan, 0))
    k = len(counts)
    for i in range(k):
        for j in range(i + 1, k):
            (p1, n1), (p2, n2) = ps[i], ps[j]
            if n1 < 2 or n2 < 2: continue
            pw1 = 2 * p1 * (1 - p1) * n1 / (n1 - 1)
            pw2 = 2 * p2 * (1 - p2) * n2 / (n2 - 1)
            pb = p1 * (1 - p2) + p2 * (1 - p1)
            num += pb - (pw1 + pw2) / 2
            den += pb
    return num / den if den > 0 else np.nan

def wc(geno):
    """Weir & Cockerham (1984) theta for one locus, multiple pops.
    geno: list of (n_i individuals, n_het, n_hom_alt)."""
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
    d = a + b + c
    return a / d if d > 0 else np.nan

rows = []
for L in loci:
    geno, cnt = [], []
    for p in POPS:
        q = L["pops"][p]
        geno.append((q["n"], q["het"], q["hom"]))
        cnt.append((2 * q["hom"] + q["het"], 2 * q["n"]))
    afs = np.array([x / n for x, n in cnt])
    pooled = sum(x for x, n in cnt) / sum(n for x, n in cnt)
    rows.append({"id": L["id"], "grp": L["grp"], "span_kb": L["span_kb"], "pooled_af": pooled,
                 "af_var": float(np.var(afs, ddof=1)), "af_min": float(afs.min()), "af_max": float(afs.max()),
                 "hudson_fst": hudson(cnt), "wc_fst": wc(geno),
                 "counts": cnt, "geno": geno, "afs": {p: round(float(a), 4) for p, a in zip(POPS, afs)}})

def sampling_null(row, reps=2000):
    """Panmixia null: each pop's alt count ~ Binomial(2n_i, pooled_af); recompute Hudson/WC with het from HWE-free
    genotype draw (multinomial HWE) ."""
    hs, ws, vs = [], [], []
    for _ in range(reps):
        geno, cnt = [], []
        for (n_i, _, _), (_, nchr) in zip(row["geno"], row["counts"]):
            g = rng.binomial(2, row["pooled_af"], n_i)
            geno.append((n_i, int((g == 1).sum()), int((g == 2).sum())))
            cnt.append((int(g.sum()), nchr))
        hs.append(hudson(cnt)); ws.append(wc(geno))
        vs.append(np.var([x / n for x, n in cnt], ddof=1))
    return np.array(hs), np.array(ws), np.array(vs)

null_pool_h, null_pool_w = [], []
for row in rows:
    hs, ws, vs = sampling_null(row)
    row["null_hudson_median"] = float(np.nanmedian(hs))
    row["null_hudson_p_upper"] = float((np.nansum(hs >= row["hudson_fst"]) + 1) / (np.sum(~np.isnan(hs)) + 1))
    row["hudson_excess_over_null_median"] = row["hudson_fst"] - row["null_hudson_median"]
    null_pool_h.append(hs[~np.isnan(hs)]); null_pool_w.append(ws[~np.isnan(ws)])

h = np.array([r["hudson_fst"] for r in rows]); w = np.array([r["wc_fst"] for r in rows])
nh = np.concatenate(null_pool_h); nw = np.concatenate(null_pool_w)
# compare observed per-locus Fst distribution with the pooled sampling-null distribution
mw_h = stats.mannwhitneyu(h[~np.isnan(h)], nh, alternative="two-sided")
# global test: mean observed Hudson vs distribution of mean over 50 null draws (paired by locus)
means = []
for _ in range(5000):
    means.append(np.mean([rng.choice(nl) for nl in null_pool_h]))
means = np.array(means)
obs_mean = float(np.nanmean(h))
p_mean_upper = float((np.sum(means >= obs_mean) + 1) / (len(means) + 1))
p_mean_lower = float((np.sum(means <= obs_mean) + 1) / (len(means) + 1))

matched = [r for r in rows if 0.10 <= r["pooled_af"] <= 0.16]

summary = {
    "n_loci": len(rows),
    "statistic": "stretch presence/absence as one biallelic marker per locus (counts from stored HGDP hom/het/n)",
    "hudson_fst": {"median": round(float(np.nanmedian(h)), 4), "mean": round(float(np.nanmean(h)), 4),
                   "min": round(float(np.nanmin(h)), 4), "max": round(float(np.nanmax(h)), 4),
                   "n_negative": int((h < 0).sum())},
    "wc_fst": {"median": round(float(np.nanmedian(w)), 4), "mean": round(float(np.nanmean(w)), 4)},
    "af_variance_across_7_pops": {"median": round(float(np.median([r["af_var"] for r in rows])), 5),
                                  "mean": round(float(np.mean([r["af_var"] for r in rows])), 5)},
    "pooled_af": {"median": round(float(np.median([r["pooled_af"] for r in rows])), 4),
                  "mean": round(float(np.mean([r["pooled_af"] for r in rows])), 4),
                  "n_in_10_16pct": len(matched)},
    "sampling_null_panmixia": {
        "description": "SURROGATE, not the requested empirical background-SNP null: per-locus multinomial resampling under panmixia with the same pooled frequency and sample sizes (2000 reps/locus)",
        "hudson_null_median": round(float(np.median(nh)), 4), "hudson_null_mean": round(float(np.mean(nh)), 4),
        "wc_null_median": round(float(np.median(nw)), 4),
        "mannwhitney_obs_vs_null_p": float(mw_h.pvalue),
        "observed_mean_hudson": round(obs_mean, 4), "null_mean_of_means": round(float(means.mean()), 4),
        "p_mean_upper_tail": p_mean_upper, "p_mean_lower_tail": p_mean_lower,
        "n_loci_p_upper_lt_0.05": int(sum(r["null_hudson_p_upper"] < 0.05 for r in rows)),
    },
    "empirical_background_snp_null": "NOT COMPUTED: HGDP VCF slices are not on disk and fetching them (~6 MB per 34-kb locus; ~300 MB for 50 loci plus background windows) exceeds the 50 MB download cap",
    "mean_af_by_pop": {p: round(float(np.mean([L["pops"][p]["af"] for L in loci])), 4) for p in POPS},
}

# ---------------- gene overlap ----------------
genes = []
with gzip.open(f"{P2}/paper2_checks/annotations/refGene.txt.gz", "rt") as f:
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        genes.append((p[2], int(p[4]), int(p[5]), p[12]))
from collections import defaultdict
by_chr = defaultdict(list)
for g in genes: by_chr[g[0]].append(g)

def overlap(ch, s, e):
    hits = sorted(set(n for c, a, b, n in by_chr["chr" + str(ch)] if a < e and b > s))
    near = sorted(set(n for c, a, b, n in by_chr["chr" + str(ch)] if a < e + 50000 and b > s - 50000)) 
    return hits, [x for x in near if x not in hits]

IMMUNE = ("HLA-", "IL", "IFN", "TLR", "KIR", "CCL", "CCR", "CXCL", "CXCR", "DEFB", "DEFA", "OAS", "MX1", "MX2", "APOBEC",
          "TRIM", "STAT", "IRF", "FCGR", "C4A", "C4B", "CFH", "CFHR", "MBL", "NLRP", "NOD", "SIGLEC", "LILR", "MIC", "TAP", "CD",
          "TNFSF", "TNFRSF", "IFI", "GBP", "CLEC", "C1Q", "C3", "C5", "SERPIN", "RNASEL", "BST2", "RSAD2", "SAMHD1", "BTLA", "LILRB")
METAB = ("CYP", "SLC", "ABC", "UGT", "ADH", "ALDH", "FADS", "LCT", "AMY", "NAT", "GST", "SULT", "ACAD", "CPT")
BALANCING = {"HLA-A", "HLA-B", "HLA-C", "HLA-DQA1", "HLA-DQB1", "HLA-DRB1", "HLA-DPB1", "ABO", "ERAP2", "LCT", "G6PD",
             "FUT2", "TRIM5", "KIR3DL1", "HBB", "ACKR1", "DARC", "ZP3", "IGFBP7", "PKDREJ", "CPEB2", "ADAMTS13", "PTPRC", "UGT2B4", "MEMO1", "LAD1"}
RNA_NOISE = ("RNU", "RNA5S", "SNOR", "MIR", "RNVU")

def flag(names):
    prot = [n for n in names if not n.startswith(RNA_NOISE)]
    fl = []
    for n in prot:
        if n in BALANCING: fl.append(f"{n}:known_balancing_candidate")
        elif n.startswith(IMMUNE) and not n.startswith(("ILF", "ILVBL")): fl.append(f"{n}:immune/defense")
        elif n.startswith(METAB): fl.append(f"{n}:metabolic")
    return prot, fl

cat = {r["id"]: r for r in csv.DictReader(open(f"{P2}/phase1_ref/catalog_full.tsv"), delimiter="\t")}
gene_rows = []
for row in rows:
    c = cat[row["id"]]
    hits, near = overlap(c["ch"], int(c["pos0"]), int(c["pos1"]))
    prot, fl = flag(hits)
    row.update({"ch": c["ch"], "hg19_start": int(c["pos0"]), "hg19_end": int(c["pos1"]), "genes_overlap": hits,
                "protein_coding_overlap": prot, "genes_within_50kb": near, "flags": fl, "catalog_genes": c["genes"]})
    gene_rows.append(row)
t10 = list(csv.DictReader(open(f"{P2}/paper2_draft/tables/Table_S4_NYGC30x_Top10.tsv"), delimiter="\t"))
top10 = []
for r in t10:
    s, e = int(r["grch37_start"]), int(r["grch37_end"])
    hits, near = overlap(r["chrom"], s, e)
    prot, fl = flag(hits)
    # 30x core is inside; use phase3 span (conservative, larger)
    top10.append({"id": r["locus_id"], "ch": r["chrom"], "hg19_start": s, "hg19_end": e, "nygc30x_kb": float(r["nygc30x_kb"]),
                  "status": r["status"], "genes_overlap": hits, "protein_coding_overlap": prot, "genes_within_50kb": near, "flags": fl})

gene_summary = {
    "annotation": "UCSC refGene hg19 (paper2_checks/annotations/refGene.txt.gz), gene body overlap",
    "HGDP50": {"n_with_any_gene": sum(1 for r in gene_rows if r["genes_overlap"]),
               "n_with_protein_coding": sum(1 for r in gene_rows if r["protein_coding_overlap"]),
               "n_intergenic": sum(1 for r in gene_rows if not r["genes_overlap"]),
               "flagged": {r["id"]: r["flags"] for r in gene_rows if r["flags"]},
               "protein_coding_genes": sorted(set(g for r in gene_rows for g in r["protein_coding_overlap"]))},
    "NYGC30x_top10": {"n_with_protein_coding": sum(1 for r in top10 if r["protein_coding_overlap"]),
                      "flagged": {r["id"]: r["flags"] for r in top10 if r["flags"]},
                      "per_locus": {r["id"]: r["protein_coding_overlap"] for r in top10}},
    "caveat": "Flagging is by gene-symbol prefix heuristic, not a curated GO/immune list; overlap does not imply selection.",
}

out = {"track": "A", "downloads_bytes": 0, "fst_summary": summary, "gene_overlap": gene_summary,
       "top10_genes": top10,
       "loci": [{k: v for k, v in r.items() if k not in ("counts", "geno")} for r in rows]}
json.dump(out, open(f"{OUT}/track_a_hgdp_fst_selection.json", "w"), indent=2)
cols = ["id", "grp", "ch", "hg19_start", "hg19_end", "span_kb", "pooled_af", "af_var", "af_min", "af_max", "hudson_fst", "wc_fst",
        "null_hudson_median", "null_hudson_p_upper"] + [f"af_{p}" for p in POPS] + ["genes_overlap", "protein_coding_overlap", "genes_within_50kb", "flags"]
with open(f"{OUT}/track_a_hgdp_fst_selection.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(cols)
    for r in rows:
        vals = [r.get(c) for c in cols[:14]] + [r["afs"][p] for p in POPS] + [",".join(r[c]) for c in cols[-4:]]
        w.writerow([round(v, 5) if isinstance(v, float) else v for v in vals])
with open(f"{OUT}/track_a_nygc30x_top10_genes.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["id", "ch", "hg19_start", "hg19_end", "nygc30x_kb", "status", "genes_overlap", "protein_coding_overlap", "genes_within_50kb", "flags"])
    for r in top10:
        w.writerow([r["id"], r["ch"], r["hg19_start"], r["hg19_end"], r["nygc30x_kb"], r["status"]] + [",".join(r[c]) for c in ("genes_overlap", "protein_coding_overlap", "genes_within_50kb", "flags")])
print(json.dumps(summary, indent=1))
print(json.dumps(gene_summary, indent=1))
for r in top10: print(r["id"], r["protein_coding_overlap"], r["flags"])
