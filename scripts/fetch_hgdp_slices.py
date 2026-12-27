#!/usr/bin/env python3
"""Fetch targeted HGDP (Sanger, GRCh38, unphased) slices for the 50 intact stretches:
stretch (catalog GRCh38 span) +/- 25 kb flanks. Keeps only the 7 African populations' genotypes
(+site info incl. chimp ancestral allele) as compact .npz in scratch/. Tracks downloaded bytes."""
import sys, os, json, csv, time
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "/workspace/ghost-dna/phase2/paper2_checks")
import tbi_http

P2 = "/workspace/ghost-dna/phase2"
SCR = "/workspace/ghost-dna/phase3/scratch"
os.makedirs(SCR, exist_ok=True)
FLANK = 25000
POPS = ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "BantuKenya", "BantuSouthAfrica"]
U = "https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/hgdp_wgs.20190516.full.chr%s.vcf.gz"

pop = {}
with open(f"{P2}/paper2_checks/final_3checks/hgdp_meta.txt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    i_s, i_p = hdr.index("sample"), hdr.index("population")
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        if len(p) > max(i_s, i_p): pop[p[i_s]] = p[i_p]

loci = json.load(open(f"{P2}/paper2_checks/final_3checks/check_a_hgdp_full_sanity.json"))["loci"]
cat = {r["id"]: r for r in csv.DictReader(open(f"{P2}/phase1_ref/catalog_full.tsv"), delimiter="\t")}

chroms = sorted(set(cat[x["id"]]["ch"] for x in loci), key=int)
tbis, cols, names, pops_of, dl_bytes = {}, {}, {}, {}, {}
def prep(ch):
    t, d1 = tbi_http.load_tbi((U % ch) + ".tbi")
    h, d2 = tbi_http.fetch_vcf_header(U % ch)
    s = h[9:]
    idx = [i for i, x in enumerate(s) if pop.get(x) in POPS]
    return ch, t, idx, [s[i] for i in idx], [pop[s[i]] for i in idx], d1 + d2
with ThreadPoolExecutor(8) as ex:
    for ch, t, idx, nm, pp, d in ex.map(prep, chroms):
        tbis[ch], cols[ch], names[ch], pops_of[ch] = t, idx, nm, pp
        dl_bytes[ch] = d

def fetch(k_x):
    k, x = k_x
    c = cat[x["id"]]; ch = c["ch"]
    s38, e38 = int(c["b38"]), int(c["e38"])
    lines, dl = tbi_http.fetch_vcf_region(U % ch, tbis[ch], "chr" + ch, s38 - FLANK, e38 + FLANK)
    pos, ref, alt, anc, filt, G = [], [], [], [], [], []
    idx = cols[ch]
    for ln in lines:
        p = ln.split("\t")
        if len(p[3]) != 1 or "," in p[4] or len(p[4]) != 1: continue
        aa = "."
        for kv in p[7].split(";"):
            if kv.startswith("AA_chimp="): aa = kv[9:]
        g = np.empty(len(idx), np.int8)
        for j, i in enumerate(idx):
            gt = p[9 + i]
            a, b = gt[0], gt[2] if len(gt) > 2 else "."
            if a == "." or b == ".": g[j] = -1
            else: g[j] = (a != "0") + (b != "0")
        pos.append(int(p[1])); ref.append(p[3]); alt.append(p[4]); anc.append(aa); filt.append(p[6]); G.append(g)
    np.savez_compressed(f"{SCR}/locus_{k:02d}.npz", pos=np.array(pos), ref=np.array(ref), alt=np.array(alt),
                        anc=np.array(anc), filt=np.array(filt), G=np.vstack(G) if G else np.zeros((0, len(idx)), np.int8),
                        samples=np.array(names[ch]), pops=np.array(pops_of[ch]),
                        meta=np.array([x["id"], ch, s38, e38, s38 - FLANK, e38 + FLANK, x["grp"], x["span_kb"], x["n_def"]], dtype=object))
    return x["id"], ch, len(pos), dl

t0 = time.time()
with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(fetch, list(enumerate(loci))))
tot = sum(dl_bytes.values()) + sum(r[3] for r in res)
for r in res: print(r)
print(f"index+header bytes {sum(dl_bytes.values()):,} | total downloaded {tot:,} bytes = {tot/1e6:.1f} MB | {time.time()-t0:.0f}s")
json.dump({"total_bytes": tot, "total_MB": tot / 1e6, "per_locus": res, "flank": FLANK}, open(f"{SCR}/fetch_log.json", "w"), indent=1)
