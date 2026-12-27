#!/usr/bin/env python3
"""Phase 3 Track C: Model A (~120 ka pan-African ghost pulse) vs Model B (~1.2 Ma weakly structured stems).

Simulations reuse the Paper 2 Step 3 (deep) demographies and block detector, adding explicit
San-like and Yoruba-like sampling branches.

DATA LIMITATION: empirical within-carrier pi and San-vs-Yoruba carrier divergence need individual
carrier haplotypes. No HGDP/1000G genotype slices are on disk (Paper 2 streamed them remotely), so
the EMPIRICAL side cannot be computed. Only the genetic length L (cM) and physical length are
available empirically (from the genetic map). We therefore (i) report simulated joint statistics
for both models, (ii) quantify how well the two models separate in simulation, and (iii) report the
empirical L distributions and compare them with both models."""
import csv, json, os, sys, time
import numpy as np
import msprime
from scipy import stats
from concurrent.futures import ProcessPoolExecutor

P2 = "/workspace/ghost-dna/phase2"
OUT = "/workspace/ghost-dna/phase3"
GEN = 29.0
MU = 1.25e-8
SEQ_LEN = 400_000
N_SAN, N_YOR, N_OTH = 6, 22, 72      # diploids; San/Yoruba HGDP sizes, rest = other Africans
N_REPS = int(os.environ.get("TC_REPS", 400))   # per model
N_WORK = int(os.environ.get("TC_WORKERS", 8))

EMP_RATES, EMP = [], {"REAL_DEEP_35": [], "uncensored_54": []}
with open(f"{P2}/paper2_checks/part2_uncensored_54.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        kb = float(r["new_kb_strict"]); cm = float(r["new_cm_strict"]); nd = int(r["n_def_strict"])
        EMP_RATES.append(max(0.05, float(r["span_cM_per_Mb"])) * 1e-8)
        EMP["uncensored_54"].append((kb, cm))
        if nd >= 30 and nd / kb >= 0.80:
            EMP["REAL_DEEP_35"].append((kb, cm))
EMP_RATES = np.array(EMP_RATES)

def build_dem(model):
    """Same core parameters as run_step3_length_showdown_deep.py, plus San/Yoruba branches."""
    d = msprime.Demography()
    if model == "ModelA_ghost_pulse_120ka":
        # Step 3 Ghost_pulse_120ka: AFR Ne=20k, GHOST Ne=15k, 5% pulse at 120 ka, split at 1.3 Ma
        d.add_population(name="SAN", initial_size=15000)
        d.add_population(name="YOR", initial_size=20000)
        d.add_population(name="AFR", initial_size=20000)
        d.add_population(name="GHOST", initial_size=15000)
        d.add_population(name="ANC", initial_size=18000)
        # San/Yoruba split at 120 ka, AFTER the pulse entered the common AFR population (pan-African pulse);
        # low post-split migration 1e-4 keeps them connected
        d.add_population_split(time=120000 / GEN, derived=["SAN", "YOR"], ancestral="AFR")
        d.set_symmetric_migration_rate(["SAN", "YOR"], 1e-4)
        d.add_mass_migration(time=120000 / GEN + 1, source="AFR", dest="GHOST", proportion=0.05)
        d.add_population_split(time=1300000 / GEN, derived=["AFR", "GHOST"], ancestral="ANC")
    elif model == "ModelB_weak_stems_1.2Ma":
        # Step 3 Weak_Stems_low_m: two stems Ne=15k, m=2e-5, split at 1.2 Ma. San-like from STEM2, Yoruba-like from AFR stem.
        # San-like samples drawn from STEM2 and Yoruba-like samples from the AFR stem (no extra disconnected pops)
        d.add_population(name="AFR", initial_size=15000)
        d.add_population(name="STEM2", initial_size=15000)
        d.add_population(name="ANC", initial_size=18000)
        d.set_symmetric_migration_rate(["AFR", "STEM2"], 2e-5)
        d.add_population_split(time=1200000 / GEN, derived=["AFR", "STEM2"], ancestral="ANC")
    else:
        raise ValueError(model)
    d.sort_events()
    return d

def pw_diff(H, A, B, exclude_same=False):
    """mean fraction of sites differing between haplotypes in index sets A and B"""
    if len(A) == 0 or len(B) == 0: return np.nan
    X = H[:, A].astype(np.int8); Y = H[:, B].astype(np.int8)
    D = (X[:, :, None] != Y[:, None, :]).mean(axis=0)
    if exclude_same:
        if len(A) < 2: return np.nan
        m = ~np.eye(len(A), dtype=bool)
        return float(D[m].mean())
    return float(D.mean())

def detect_and_score(pos, H, pop_of, r_rate):
    n_h = H.shape[1]
    res = []
    found = []
    w = 50_000
    while w <= SEQ_LEN - 80_000:
        i0 = int(np.searchsorted(pos, w, side="left"))
        i1 = int(np.searchsorted(pos, w + 30_000, side="right"))
        if i1 - i0 >= 20:
            Hw = H[i0:i1]
            cnt = Hw.sum(axis=0)
            top = int(np.argmax(cnt))
            if cnt[top] >= 18:
                di = np.where(Hw[:, top] == 1)[0]
                sim = Hw[di, :].mean(axis=0)
                blk = sim >= 0.75
                ord_m = sim <= 0.15
                if 4 <= blk.sum() <= int(0.40 * n_h) and ord_m.sum() >= 20:
                    p_blk = H[:, blk].mean(axis=1); p_ord = H[:, ord_m].mean(axis=1)
                    def_i = np.where((p_blk >= 0.75) & (p_ord <= 0.05))[0]
                    if len(def_i) >= 30:
                        dpos = pos[def_i]
                        in_core = np.where((dpos >= w - 5000) & (dpos <= w + 35000))[0]
                        if len(in_core) > 0:
                            li, ri = int(in_core[0]), int(in_core[-1])
                            while li > 0 and (dpos[li] - dpos[li-1]) <= 25000: li -= 1
                            while ri + 1 < len(dpos) and (dpos[ri+1] - dpos[ri]) <= 25000: ri += 1
                            span_bp = int(dpos[ri] - dpos[li]); n_def = int(ri - li + 1)
                            if span_bp >= 15000 and n_def >= 30 and n_def / (span_bp / 1000.0) >= 0.80:
                                s_bp, e_bp = int(dpos[li]), int(dpos[ri])
                                if not any(not (e_bp < ps - 25000 or s_bp > pe + 25000) for ps, pe in found):
                                    found.append((s_bp, e_bp))
                                    sel = def_i[li:ri + 1]
                                    Hd = H[sel]
                                    # re-derive carriers on defining SNPs
                                    frac = Hd.mean(axis=0)
                                    car = np.where(frac >= 0.70)[0]
                                    non = np.where(frac <= 0.05)[0]
                                    san_c = car[pop_of[car] == 0]; yor_c = car[pop_of[car] == 1]
                                    pi_w = pw_diff(Hd, car, car, exclude_same=True)
                                    dxy = pw_diff(Hd, car, non)
                                    res.append({
                                        "kb": span_bp / 1000.0, "cM": span_bp * r_rate * 100.0, "n_def": n_def,
                                        "n_car": int(len(car)), "n_san_car": int(len(san_c)), "n_yor_car": int(len(yor_c)),
                                        "pi_within": pi_w, "dxy": dxy,
                                        "pi_over_dxy": (pi_w / dxy) if dxy and dxy > 0 else np.nan,
                                        "san_vs_yor_car": pw_diff(Hd, san_c, yor_c),
                                        "yor_vs_yor_car": pw_diff(Hd, yor_c, yor_c, exclude_same=True),
                                        "san_vs_san_car": pw_diff(Hd, san_c, san_c, exclude_same=True),
                                    })
        w += 30_000
    return res

def run_chunk(args):
    model, idx, n_reps, base_seed = args
    dem = build_dem(model)
    if model == "ModelA_ghost_pulse_120ka":
        samples = [msprime.SampleSet(N_SAN, population="SAN", ploidy=2),
                   msprime.SampleSet(N_YOR, population="YOR", ploidy=2)]
    else:
        samples = [msprime.SampleSet(N_SAN, population="STEM2", ploidy=2),
                   msprime.SampleSet(N_YOR, population="AFR", ploidy=2)]
    if model == "ModelA_ghost_pulse_120ka":
        samples.append(msprime.SampleSet(N_OTH, population="YOR", ploidy=2))
    else:
        samples.append(msprime.SampleSet(N_OTH, population="AFR", ploidy=2))
    pop_of = np.array([0] * (2 * N_SAN) + [1] * (2 * N_YOR) + [2] * (2 * N_OTH))
    rng = np.random.default_rng(base_seed + idx)
    out = []
    for _ in range(n_reps):
        seed = int(rng.integers(1, 2**31 - 1))
        r_rate = float(rng.choice(EMP_RATES))
        ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SEQ_LEN,
                                  recombination_rate=r_rate, random_seed=seed)
        mts = msprime.sim_mutations(ts, rate=MU, random_seed=seed + 1)
        pos_l, G = [], []
        for var in mts.variants():
            if len(var.alleles) != 2: continue
            g = var.genotypes
            if 0.015 <= g.mean() <= 0.40:
                pos_l.append(int(var.site.position)); G.append(g)
        if len(pos_l) < 30: continue
        out.extend(detect_and_score(np.array(pos_l, dtype=np.int64), np.vstack(G), pop_of, r_rate))
    return out

def summ(vals):
    v = np.array([x for x in vals if x is not None and not np.isnan(x)], float)
    if len(v) == 0: return {"n": 0}
    return {"n": int(len(v)), "median": round(float(np.median(v)), 5), "mean": round(float(np.mean(v)), 5),
            "q25": round(float(np.percentile(v, 25)), 5), "q75": round(float(np.percentile(v, 75)), 5)}

def cliffs_delta(a, b):
    a = np.asarray(a); b = np.asarray(b)
    if len(a) == 0 or len(b) == 0: return None
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return round(float(2 * u / (len(a) * len(b)) - 1), 4)

def main():
    t0 = time.time()
    models = ["ModelA_ghost_pulse_120ka", "ModelB_weak_stems_1.2Ma"]
    sim = {}
    with ProcessPoolExecutor(max_workers=N_WORK) as ex:
        for mi, m in enumerate(models):
            per = N_REPS // N_WORK
            tasks = [(m, w, per, 90000 * (mi + 1) + w * 100) for w in range(N_WORK)]
            blocks = []
            for b in ex.map(run_chunk, tasks):
                blocks.extend(b)
            sim[m] = blocks
            print(f"[{m}] blocks={len(blocks)} simulated_Mb={N_WORK*per*SEQ_LEN/1e6:.0f} t={time.time()-t0:.0f}s", flush=True)

    keys = ["kb", "cM", "n_def", "n_car", "pi_within", "dxy", "pi_over_dxy", "san_vs_yor_car", "yor_vs_yor_car", "san_vs_san_car"]
    model_summary = {}
    for m, bl in sim.items():
        s = {k: summ([b[k] for b in bl]) for k in keys}
        both = [b for b in bl if b["n_san_car"] >= 1 and b["n_yor_car"] >= 1]
        s["n_blocks_with_san_and_yor_carriers"] = len(both)
        s["san_vs_yor_over_yor_vs_yor"] = summ([b["san_vs_yor_car"] / b["yor_vs_yor_car"] for b in both
                                               if not np.isnan(b["yor_vs_yor_car"]) and b["yor_vs_yor_car"] > 0])
        s["frac_kb_ge_100"] = round(float(np.mean([b["kb"] >= 100 for b in bl])), 4) if bl else None
        model_summary[m] = s

    A, B = sim[models[0]], sim[models[1]]
    sep = {}
    for k in ["kb", "cM", "pi_over_dxy", "san_vs_yor_car", "yor_vs_yor_car", "pi_within", "dxy"]:
        a = [b[k] for b in A if not np.isnan(b[k])]; b_ = [b[k] for b in B if not np.isnan(b[k])]
        if len(a) > 2 and len(b_) > 2:
            ks = stats.ks_2samp(a, b_)
            mw = stats.mannwhitneyu(a, b_, alternative="two-sided")
            sep[k] = {"ks_stat": round(float(ks.statistic), 4), "ks_p": float(ks.pvalue),
                      "mannwhitney_p": float(mw.pvalue), "cliffs_delta_A_vs_B": cliffs_delta(a, b_)}
    # cross-population ratio
    def ratio_list(bl):
        return [b["san_vs_yor_car"] / b["yor_vs_yor_car"] for b in bl if b["n_san_car"] >= 1 and b["n_yor_car"] >= 2
                and not np.isnan(b["yor_vs_yor_car"]) and b["yor_vs_yor_car"] > 0]
    ra, rb = ratio_list(A), ratio_list(B)
    if len(ra) > 2 and len(rb) > 2:
        ks = stats.ks_2samp(ra, rb)
        sep["san_vs_yor_over_yor_vs_yor"] = {"n_A": len(ra), "n_B": len(rb), "median_A": round(float(np.median(ra)), 4),
                                            "median_B": round(float(np.median(rb)), 4), "ks_stat": round(float(ks.statistic), 4),
                                            "ks_p": float(ks.pvalue), "cliffs_delta_A_vs_B": cliffs_delta(ra, rb)}

    # empirical L comparison (only observable on disk)
    emp = {}
    for name, lst in EMP.items():
        kb = [x[0] for x in lst]; cm = [x[1] for x in lst]
        e = {"n": len(lst), "kb": summ(kb), "cM": summ(cm)}
        for m, bl in sim.items():
            e[f"ks_cM_vs_{m}"] = float(stats.ks_2samp(cm, [b["cM"] for b in bl]).pvalue) if bl else None
            e[f"ks_kb_vs_{m}"] = float(stats.ks_2samp(kb, [b["kb"] for b in bl]).pvalue) if bl else None
        emp[name] = e

    out = {"track": "C", "downloads_bytes": 0,
           "simulation_settings": {"msprime": msprime.__version__, "reps_per_model": N_WORK * (N_REPS // N_WORK),
                                   "seq_len": SEQ_LEN, "Mb_per_model": N_WORK * (N_REPS // N_WORK) * SEQ_LEN / 1e6,
                                   "mu": MU, "gen_years": GEN, "recomb_rates": "empirical span rates from part2_uncensored_54 (as Step 3)",
                                   "samples_diploids": {"SAN": N_SAN, "YOR": N_YOR, "other_AFR": N_OTH},
                                   "detector": "Paper 2 Step 3 deep detector (>=30 defining SNPs, >=0.80 SNPs/kb)",
                                   "modelA": "Step3 Ghost_pulse_120ka core (AFR 20k, GHOST 15k, 5% pulse at 120 ka, ANC split 1.3 Ma); San+Yoruba split from AFR at 120 ka (after pulse), m=1e-4",
                                   "modelB": "Step3 Weak_Stems_low_m (stems 15k, m=2e-5, split 1.2 Ma); San sampled from STEM2, Yoruba from AFR stem",
                                   "note_no_gene_conversion": "as in Step 3 deep run"},
           "models": model_summary, "model_separation": sep, "empirical_lengths": emp,
           "empirical_carrier_diversity": "NOT COMPUTED: individual HGDP/1000G carrier haplotypes are not on disk (Paper 2 streamed HGDP slices remotely; ~6 MB per 34-kb locus). Without empirical pi_within/dxy and San-vs-Yoruba carrier divergence, no empirical model choice is possible.",
           "elapsed_sec": round(time.time() - t0, 1)}
    json.dump(out, open(f"{OUT}/track_c_model_tiebreaker.json", "w"), indent=2)
    with open(f"{OUT}/track_c_model_tiebreaker.tsv", "w") as f:
        cols = ["model"] + keys + ["n_san_car", "n_yor_car"]
        w = csv.writer(f, delimiter="\t"); w.writerow(cols)
        for m, bl in sim.items():
            for b in bl:
                w.writerow([m] + [round(b[k], 6) if isinstance(b[k], float) else b[k] for k in cols[1:]])
    print(json.dumps({k: v for k, v in out.items() if k != "track"}, indent=1))

if __name__ == "__main__":
    main()
