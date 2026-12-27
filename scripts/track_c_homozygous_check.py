#!/usr/bin/env python3
"""Phasing-free homozygous-carrier check on HGDP stretches with >=2 homozygous carriers.
A homozygous carrier has BOTH gene copies carrying the deep stretch, so its unphased genotype dosage
gives the allele frequency of its two deep copies exactly (no reconstruction). Pairwise differences use
the expected difference p_i(1-p_j)+p_j(1-p_i). Pairs of copies from the same individual are excluded.
Non-carriers use dosage the same way. All biallelic SNPs across the catalog GRCh38 span."""
import sys, json, glob
import numpy as np
sys.path.insert(0, "/workspace/ghost-dna/phase3")
from hgdp_common import derive, carrier_status, POPS
SCR = "/workspace/ghost-dna/phase3/scratch"
HG = {"San", "Mbuti", "Biaka"}

def load_hom(path):
    z = np.load(path, allow_pickle=True); m = list(z["meta"])
    return {"id": m[0], "s38": int(m[2]), "e38": int(m[3]), "pos": z["pos"], "G": z["G"].astype(np.int16), "pops": z["pops"], "filt": z["filt"]}

def expdiff_matrix(P):
    # P: copies x sites probabilities
    return P

def pair_mean(A, B, exclude_same=True):
    vals = []
    for a in A:
        for b in B:
            if exclude_same and a[0] == b[0]: continue
            if a is b: continue
            x, y = a[2], b[2]; m = ~(np.isnan(x) | np.isnan(y))
            if m.sum(): vals.append(float(np.mean(x[m] * (1 - y[m]) + y[m] * (1 - x[m]))))
    return float(np.mean(vals)) if vals else np.nan

rows = []
for path in sorted(glob.glob(f"{SCR}/homlocus_*.npz")):
    d = load_hom(path)
    der = derive(d)
    if der is None:
        rows.append({"id": d["id"], "error": "derive failed"}); continue
    st, fc, fh, deep = carrier_status(d, der)
    hom = np.where(st == "hom_carrier")[0]
    non = np.where(st == "non_carrier")[0]
    pos = d["pos"]
    span = np.where((pos >= d["s38"]) & (pos <= d["e38"]))[0]
    out = {"id": d["id"], "n_hom_carriers": int(len(hom)), "hom_pops": [str(d["pops"][i]) for i in hom],
           "n_non": int(len(non)), "n_sites_all": int(len(span)), "n_def": int(len(der["def_rows"]))}
    for mode, sites in (("all", span), ("def", der["def_rows"])):
        G = d["G"][sites].astype(float)
        G[G < 0] = np.nan
        copies = []
        for i in hom:
            v = G[:, i] / 2
            copies += [(i, str(d["pops"][i]), v), (i, str(d["pops"][i]), v)]
        nonc = [(i, str(d["pops"][i]), G[:, i] / 2) for i in non]
        pi_w = pair_mean(copies, copies)
        dx = []
        for c in copies:
            for n in nonc:
                x, y = c[2], n[2]; m = ~(np.isnan(x) | np.isnan(y))
                if m.sum(): dx.append(float(np.mean(x[m] * (1 - y[m]) + y[m] * (1 - x[m]))))
        dxy = float(np.mean(dx)) if dx else np.nan
        hg = [c for c in copies if c[1] in HG]
        yor = [c for c in copies if c[1] == "Yoruba"]
        san = [c for c in copies if c[1] == "San"]
        hy = pair_mean(hg, yor) if hg and yor else np.nan
        sy = pair_mean(san, yor) if san and yor else np.nan
        yy = pair_mean(yor, yor) if len(set(c[0] for c in yor)) >= 2 else np.nan
        out[f"pi_within_{mode}"] = pi_w
        out[f"dxy_{mode}"] = dxy
        out[f"pi_over_dxy_{mode}"] = pi_w / dxy if dxy and dxy > 0 else np.nan
        out[f"hg_vs_yor_{mode}"] = hy
        out[f"san_vs_yor_{mode}"] = sy
        out[f"yor_vs_yor_{mode}"] = yy
        out[f"hg_vs_yor_over_yor_vs_yor_{mode}"] = hy / yy if (yy and yy > 0 and not np.isnan(hy)) else np.nan
    rows.append(out)
json.dump(rows, open(f"{SCR}/homozygous_check_rows.json", "w"), indent=1, default=float)
for r in rows:
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
