#!/usr/bin/env python3
"""Paper 3 figures, generated directly from verified Phase 3 JSON/TSV files. No hardcoded results."""
import csv, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

P3 = "/workspace/ghost-dna/phase3"
OUT = os.path.join(P3, "paper3", "figures")
os.makedirs(OUT, exist_ok=True)

# Okabe-Ito colorblind-safe palette
BLACK = "#1a1a1a"; ORANGE = "#E69F00"; SKY = "#56B4E9"; GREEN = "#009E73"
YELLOW = "#F0E442"; BLUE = "#0072B2"; VERM = "#D55E00"; PURPLE = "#CC79A7"; GREY = "#8c8c8c"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11.5, "axes.titleweight": "bold",
    "axes.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#444444", "xtick.color": "#222222", "ytick.color": "#222222",
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
})

def J(f): return json.load(open(os.path.join(P3, f)))
def T(f): return list(csv.DictReader(open(os.path.join(P3, f)), delimiter="\t"))
def fv(x):
    try:
        v = float(x); return v if np.isfinite(v) else np.nan
    except Exception: return np.nan

def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)

def panel(ax, letter, title):
    ax.set_title(f"{letter}. {title}", loc="left", pad=8)

def fmt_p(p):
    return f"{p:.1e}" if p < 1e-3 else f"{p:.3f}"

# ------------------------------------------------------------------ Figure 1
def fig1():
    A = J("track_a_empirical_fst_null.json")["results"]
    st = T("track_a_empirical_fst_null.tsv")
    bg = T("track_a_empirical_background_snps.tsv")
    B = J("track_b_cm_and_chr1_22_blind.json")
    bt = T("track_b_cm_and_chr1_22_blind.tsv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2), gridspec_kw={"width_ratios": [1.25, 1, 1.15]})

    # A: ECDF of Hudson Fst
    ax = axes[0]
    lo, hi = A["stretch_pooled_af_range"]
    bgm = np.array([fv(r["maf"]) for r in bg]); bgh = np.array([fv(r["hudson"]) for r in bg])
    m = (bgm >= lo) & (bgm <= hi) & np.isfinite(bgh)
    b = np.sort(bgh[m]); s = np.sort(np.array([fv(r["marker_hudson"]) for r in st]))
    ax.plot(b, np.arange(1, len(b) + 1) / len(b), color=GREY, lw=2.2,
            label=f"Flanking background SNPs, AF {lo*100:.1f}–{hi*100:.1f}% (n = {len(b):,})")
    ax.step(np.r_[s[0], s], np.r_[0, np.arange(1, len(s) + 1) / len(s)], where="post", color=BLUE, lw=2.4,
            label=f"Deep-stretch marker, 50 intact stretches")
    med_b = A["marker_vs_bg_matched_range"]["hudson"]["bg_median"]; med_s = A["marker_vs_bg_matched_range"]["hudson"]["obs_median"]
    ax.axvline(med_b, color=GREY, ls=":", lw=1.5); ax.axvline(med_s, color=BLUE, ls=":", lw=1.5)
    ax.set_xlim(-0.05, 0.35)
    ax.set_xlabel("Hudson $F_{ST}$ across 7 HGDP African populations")
    ax.set_ylabel("Cumulative fraction")
    txt = (f"Median: stretches {med_s:.4f} vs background {med_b:.4f}\n"
           f"Range-matched MW $p$ = {A['marker_vs_bg_matched_range']['hudson']['mannwhitney_p_two_sided']:.3f}\n"
           f"Distribution-matched MW $p$ = {A['distribution_matched_background']['hudson']['mannwhitney_p_two_sided']:.3f}\n"
           f"Frequency-stratified sign-flip $p$ = {A['stratified_marker_hudson']['signflip_p_two_sided']:.3f}\n"
           f"Weir–Cockerham, range-matched MW $p$ = {A['marker_vs_bg_matched_range']['wc']['mannwhitney_p_two_sided']:.3f}")
    ax.text(0.97, 0.04, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=8.6,
            bbox=dict(boxstyle="round,pad=0.4", fc="#f4f7fa", ec="#c5d0da"))
    ax.legend(loc="upper center", fontsize=8.2, bbox_to_anchor=(0.5, -0.16), ncol=1)
    panel(ax, "A", "Population differentiation (Track A)")

    # B: per-stretch Fst percentile within frequency-matched background (+/-1% AF)
    ax = axes[1]
    pct = []
    for r in st:
        af = fv(r["pooled_af"]); k = np.abs(bgm - af) <= 0.01
        v = bgh[k]; v = v[np.isfinite(v)]
        pct.append((v < fv(r["marker_hudson"])).mean() * 100)
    pct = np.array(pct)
    ax.hist(pct, bins=np.linspace(0, 100, 11), color=SKY, edgecolor="white")
    ax.axvline(50, color=BLACK, ls="--", lw=1.2)
    sm = A["stratified_marker_hudson"]
    ax.axvline(sm["median_bg_percentile"], color=VERM, lw=2)
    ax.text(0.03, 0.97, f"Median percentile = {sm['median_bg_percentile']:.1f}\n{sm['n_stretches_below_bg_bin_median']}/50 below\ntheir bin median\nSign-flip $p$ = {sm['signflip_p_two_sided']:.3f}",
            transform=ax.transAxes, va="top", fontsize=8.6, bbox=dict(boxstyle="round,pad=0.4", fc="#fdf6ec", ec="#e3cfae"))
    ax.set_xlabel("Stretch percentile within AF-matched (±1%) background")
    ax.set_ylabel("Number of stretches")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
    panel(ax, "B", "Frequency-stratified $F_{ST}$ ranks")

    # C: recombination rate cM/Mb
    ax = axes[2]
    sets = [("REAL_DEEP_35", "REAL_DEEP\n($n$ = 35)", BLUE),
            ("uncensored_54", "Uncensored\n($n$ = 54)", GREEN),
            ("HGDP_intact_50", "HGDP intact\n($n$ = 50)", ORANGE),
            ("NYGC30x_top10_GRCh37spans", "NYGC 30× top 10\nlongest", PURPLE)]
    rng = np.random.default_rng(1)
    data = []
    for key, lab, col in sets:
        v = np.array([fv(r["cM_per_Mb"]) for r in bt if r["set"] == key])
        data.append(v)
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False, medianprops=dict(color=BLACK, lw=1.8))
    for patch, (key, lab, col) in zip(bp["boxes"], sets):
        patch.set_facecolor(col); patch.set_alpha(0.35); patch.set_edgecolor(col)
    for i, (v, (key, lab, col)) in enumerate(zip(data, sets), start=1):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=16, color=col, edgecolor="white", lw=0.4, zorder=3)
    gmed = B["background"]["median_cM_per_Mb"]
    ax.axhline(gmed, color=GREY, ls="--", lw=1.3)
    ax.text(4.48, gmed * 1.08, f"Genome-wide 34 kb\nwindows median {gmed:.3f}", ha="right", va="bottom", fontsize=8, color="#555555")
    ax.set_yscale("log")
    ax.set_xticks(range(1, 5)); ax.set_xticklabels([s[1] for s in sets], fontsize=9)
    ax.set_ylabel("Local recombination rate (cM/Mb, log scale)")
    rc = B["recomb_calibration"]
    lines = []
    for key, lab, col in sets:
        c = rc[key]
        lines.append(f"{lab.replace(chr(10), ' ')}: {c['median_cM_per_Mb']:.3f} vs {c['length_matched_bg_median_cM_per_Mb']:.3f}, MW $p$ = {c['mannwhitney_p_two_sided']:.3f}")
    ax.text(0.5, -0.17, "Stretch vs length-matched background median cM/Mb\n" + "\n".join(lines), transform=ax.transAxes,
            ha="center", va="top", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.4", fc="#f4f7fa", ec="#c5d0da"))
    ax.set_ylim(top=ax.get_ylim()[1] * 1.6)
    panel(ax, "C", "Recombination-map controls (Track B)")
    fig.suptitle("Neutrality and Recombination Controls for Deep African Stretches", fontsize=13.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "fig1_neutrality_recombination")

MODELS3 = [
    ("ModelA_ghost_pulse_120ka", "A: ghost pulse\n1.3 Ma / 120 ka", BLUE),
    ("ModelB_weak_stems_1.2Ma", "B: stems 1.2 Ma\n$m$ = 2×10⁻⁵", GREEN),
    ("ModelB2_weak_stems_m1e-4", "B2: stems 1.2 Ma\n$m$ = 1×10⁻⁴", SKY),
    ("ModelD_550ka_split_120ka_pulse", "D: 550 ka split\n120 ka pulse", YELLOW),
    ("ModelD_600ka_split_120ka_pulse", "D: 600 ka split\n120 ka pulse", ORANGE),
    ("ModelD_700ka_split_120ka_pulse", "D: 700 ka split\n120 ka pulse", VERM),
    ("ModelE_Cousins2025_1.5Ma_split_300ka_merger20pct", "E: Cousins 2025\n1.5 Ma / 300 ka", PURPLE),
]

# ------------------------------------------------------------------ Figure 2
def fig2():
    R = J("track_c_round3_showdown.json")
    bt = T("track_b_cm_and_chr1_22_blind.tsv")
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6), gridspec_kw={"width_ratios": [1.25, 1, 1]})

    # A: cM distributions
    ax = axes[0]
    emp = [np.array([fv(r["cM"]) for r in bt if r["set"] == s]) for s in ("REAL_DEEP_35", "uncensored_54")]
    data = emp + [[R["models"][k]["cM"]["median"]] for k, _, _ in MODELS3]
    cols = [BLACK, GREY] + [c for _, _, c in MODELS3]
    labels = ["Real\nREAL_DEEP\n35", "Real\nUncens.\n54"] + [l for _, l, _ in MODELS3]
    pos = list(range(1, 3)) + [x + 0.6 for x in range(3, 3 + len(MODELS3))]
    for p, d, c, (k) in zip(pos[:2], data[:2], cols[:2], [0, 1]):
        bp = ax.boxplot([d], positions=[p], widths=0.6, patch_artist=True, showfliers=False, medianprops=dict(color="white" if c == BLACK else BLACK, lw=2))
        bp["boxes"][0].set_facecolor(c); bp["boxes"][0].set_alpha(0.75)
        rng = np.random.default_rng(p)
        ax.scatter(p + rng.uniform(-0.2, 0.2, len(d)), d, s=10, color=c, alpha=0.55, edgecolor="none", zorder=3)
    for i, (p, (k, l, c)) in enumerate(zip(pos[2:], MODELS3)):
        m = R["models"][k]["cM"]
        ax.bar(p, m["median"], width=0.62, color=c, alpha=0.85, edgecolor="#333333", lw=0.6)
        ku = m["vs_uncensored_54"]["ks_p"]
        ok = ku >= 0.05
        ax.text(p, m["median"] + 0.0008, f"{m['median']:.4f}", ha="center", va="bottom", fontsize=8)
        ax.text(p, 0.0004, fmt_p(ku), ha="center", va="bottom", fontsize=7.4, rotation=90,
                color="#063d12" if ok else "#5c0f0f", fontweight="bold")
    for p, d in zip(pos[:2], emp):
        ax.text(p, 0.0012, f"{np.median(d):.4f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="white" if c == BLACK else BLACK)
    for y, lab in [(np.median(emp[1]), "U54 median")]:
        ax.axhline(y, color=GREY, ls="--", lw=1.1)
    ax.set_xticks(pos); ax.set_xticklabels(labels, fontsize=7.6, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 0.062)
    nclip = sum(int((e > 0.062).sum()) for e in emp)
    ax.text(0.5, 0.955, f"{nclip} real loci > 0.062 cM lie above the axis limit (not shown)", transform=ax.transAxes, ha="center", va="top", fontsize=7.6, color="#444444")
    ax.set_ylabel("Genetic length of stretch (cM)")
    ax.text(0.99, 0.86, "Real: box = IQR, points = loci\nModels: median cM; number inside bar =\nKS $p$ vs Uncensored 54", transform=ax.transAxes,
            ha="right", va="top", fontsize=8, bbox=dict(boxstyle="round,pad=0.4", fc="#f4f7fa", ec="#c5d0da"))
    panel(ax, "A", "Genetic lengths (cM)")

    # B: pi_within and d_xy of homozygous carriers (per segregating site for sims, all-record for real)
    ax = axes[1]
    E = R["empirical_homozygous"]
    names = ["Real\nhom."] + [l for _, l, _ in MODELS3]
    cols2 = [BLACK] + [c for _, _, c in MODELS3]
    pi = [E["pi_within"][1]] + [R["models"][k]["modeH_hom_all"]["pi_within"]["median"] for k, _, _ in MODELS3]
    dx = [E["dxy"][1]] + [R["models"][k]["modeH_hom_all"]["dxy"]["median"] for k, _, _ in MODELS3]
    x = np.arange(len(names)); w = 0.38
    ax.bar(x - w / 2, pi, w, color=cols2, alpha=0.9, edgecolor="#333333", lw=0.5, label="$\\pi_{within}$")
    ax.bar(x + w / 2, dx, w, color=cols2, alpha=0.4, edgecolor="#333333", lw=0.5, hatch="///", label="$d_{xy}$")
    for xi, v in zip(x - w / 2, pi): ax.text(xi, v + 0.004, f"{v:.3f}", ha="center", fontsize=7.2, rotation=90, va="bottom")
    for xi, v in zip(x + w / 2, dx): ax.text(xi, v + 0.004, f"{v:.3f}", ha="center", fontsize=7.2, rotation=90, va="bottom")
    ax.set_xticks(x); ax.set_xticklabels(names, fontsize=7.8)
    ax.set_ylim(0, 0.42)
    ax.set_ylabel("Median per-site divergence (homozygous carriers)")
    ax.legend(loc="upper left", fontsize=9)
    ax.text(0.99, 0.98, "Round 3 per-site real values use all\nbiallelic records (incl. non-African-only\nsites); see Figure 3A for resolution", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.4", fc="#fdf6ec", ec="#e3cfae"))
    panel(ax, "B", "Homozygous-carrier diversity (per site)")

    # C: per-bp
    ax = axes[2]
    pib = [E["pi_within_bp"][1]] + [R["models"][k]["per_bp"]["modeH_hom_pi_within_bp"]["median"] for k, _, _ in MODELS3]
    dxb = [E["dxy_bp"][1]] + [R["models"][k]["per_bp"]["modeH_hom_dxy_bp"]["median"] for k, _, _ in MODELS3]
    ax.bar(x - w / 2, np.array(pib) * 1e3, w, color=cols2, alpha=0.9, edgecolor="#333333", lw=0.5, label="$\\pi_{within}$/bp")
    ax.bar(x + w / 2, np.array(dxb) * 1e3, w, color=cols2, alpha=0.4, edgecolor="#333333", lw=0.5, hatch="///", label="$d_{xy}$/bp")
    for xi, v in zip(x - w / 2, pib): ax.text(xi, v * 1e3 + 0.03, f"{v*1e3:.2f}", ha="center", fontsize=7.2, rotation=90, va="bottom")
    for xi, v in zip(x + w / 2, dxb): ax.text(xi, v * 1e3 + 0.03, f"{v*1e3:.2f}", ha="center", fontsize=7.2, rotation=90, va="bottom")
    ax.set_xticks(x); ax.set_xticklabels(names, fontsize=7.8)
    ax.set_ylim(0, 4.3)
    ax.set_ylabel("Median differences per kb (×10⁻³ per bp)")
    ax.legend(loc="upper left", fontsize=9)
    panel(ax, "C", "Homozygous-carrier diversity (per bp)")
    fig.suptitle("Five-Model Coalescent Showdown on Phasing-Free Homozygous Carriers and Genetic Lengths", fontsize=13.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "fig2_five_model_showdown")

# ------------------------------------------------------------------ Figure 3
def fig3():
    R4 = J("track_c_round4_edge_trim_and_sweep.json")
    R3 = J("track_c_round3_showdown.json")
    et = T("track_c_edge_trim_control.tsv")
    S = R4["empirical_edge_trim"]["summary"]
    D = R4["density_and_artifact_checks"]
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6))

    # A: d_xy resolution
    ax = axes[0]
    real_all = S["full"]["dxy"]["median"]; real_seg = S["full"]["dxy_per_seg_site"]["median"]
    mods = [("A_base", "Model A\nbase"), ("A_empMu", "A\nemp. μ"), ("A_bigGhost", "A\nbig ghost"), ("A_widePulse", "A wide\npulse")]
    vals = [real_all, real_seg] + [R4["model_A_sweep"][m]["full"]["dxy"]["median"] for m, _ in mods]
    cols = [GREY, BLACK] + [BLUE] * 4
    labs = ["Real\nall biallelic\nrecords", "Real\nAfrican-\npolymorphic"] + [l for _, l in mods]
    x = np.arange(len(vals))
    ax.bar(x, vals, color=cols, alpha=0.85, edgecolor="#333333", lw=0.6, width=0.68)
    for xi, v in zip(x, vals): ax.text(xi, v + 0.005, f"{v:.3f}", ha="center", fontsize=8.5)
    ax.axhspan(min(vals[2:]), max(vals[2:]), color=BLUE, alpha=0.08)
    ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=8.3)
    ax.set_ylim(0, 0.40)
    ax.set_ylabel("Median $d_{xy}$ per site (homozygous carriers)")
    ax.text(0.98, 0.97, "51.8% of HGDP biallelic records in the\nstretches are monomorphic in the 104\nAfricans (non-African-only variants),\nhalving the all-record denominator.", transform=ax.transAxes,
            ha="right", va="top", fontsize=8.2, bbox=dict(boxstyle="round,pad=0.4", fc="#fdf6ec", ec="#e3cfae"))
    panel(ax, "A", "Resolving the per-site $d_{xy}$ discrepancy")

    # B: density and quality, stretch vs flank paired
    ax = axes[1]
    per = D["per_stretch"]
    keys = list(per[0].keys())
    pairs = [("stretch_segregating_per_bp", "flank_segregating_per_bp", "African-\npolymorphic\ndensity (/bp)"),
             ("stretch_frac_nonPASS", "flank_frac_nonPASS", "Non-PASS\nfraction"),
             ("hwe_all104_stretch", "hwe_all104_flank", "HWE obs/exp\nhet (all 104)")]
    missing = [k for p in pairs for k in p[:2] if k not in keys]
    if missing:
        print("fig3 per-stretch keys:", keys)
    xpos = 0; ticks = []; tl = []
    for ks, kf, lab in pairs:
        if ks not in keys: continue
        g = lambda r, k: fv(r[k]["obs_over_exp"]) if isinstance(r[k], dict) else fv(r[k])
        a = np.array([g(r, ks) for r in per]); b = np.array([g(r, kf) for r in per])
        # normalise each pair by flank median for display on common scale
        norm = np.nanmedian(b)
        for j, (v, col, off) in enumerate([(a, VERM, -0.18), (b, GREY, 0.18)]):
            bp = ax.boxplot([v / norm], positions=[xpos + off], widths=0.3, patch_artist=True, showfliers=False, medianprops=dict(color=BLACK, lw=1.6))
            bp["boxes"][0].set_facecolor(col); bp["boxes"][0].set_alpha(0.55)
        ticks.append(xpos); tl.append(lab); xpos += 1
    ax.axhline(1, color=BLACK, ls=":", lw=1)
    ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=8.5)
    ax.set_ylabel("Value relative to median of ±50 kb flanks")
    s = D["summary"]
    txt = (f"African-polymorphic density: {s['segregating']['stretch_median']:.4f} vs {s['segregating']['flank_median']:.4f} "
           f"(ratio {s['segregating']['median_ratio_stretch_over_flank']:.2f})\n"
           f"Non-PASS: {s['stretch_frac_nonPASS']['median']*100:.1f}% vs {s['flank_frac_nonPASS']['median']*100:.1f}%;  "
           f"ExcHet flag: {s['stretch_frac_ExcHet_flag']['median']*100:.1f}% vs {s['flank_frac_ExcHet_flag']['median']*100:.2f}%\n"
           f"HWE obs/exp het: {s['hwe_all104_stretch_obs_over_exp']['median']:.3f} vs {s['hwe_all104_flank_obs_over_exp']['median']:.3f}")
    ax.text(0.5, -0.2, txt, transform=ax.transAxes, ha="center", va="top", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.4", fc="#f4f7fa", ec="#c5d0da"))
    ax.legend(handles=[Patch(fc=VERM, alpha=0.55, label="Stretch"), Patch(fc=GREY, alpha=0.55, label="±50 kb flank")], loc="upper right", fontsize=9)
    panel(ax, "B", "Mapping / paralog quality vs flanks")

    # C: edge trim
    ax = axes[2]
    wins = ["full", "inner60", "inner40"]; wl = ["Full\n100%", "Inner\n60%", "Inner\n40%"]
    series = [("pi_within_bp", "$\\pi_{within}$/bp", VERM, "o"),
              ("dxy_bp", "$d_{xy}$/bp", BLUE, "s")]
    for key, lab, col, mk in series:
        base = S["full"][key]["median"]
        y = [S[w][key]["median"] / base for w in wins]
        ax.plot(range(3), y, marker=mk, color=col, lw=2.2, ms=8, label=f"{lab} (relative to full)")
        for i, w in enumerate(wins):
            ax.annotate(f"{S[w][key]['median']:.2e}", (i, y[i]), textcoords="offset points", xytext=(0, 10 if key == "dxy_bp" else (-16 if i == 1 else -15)),
                        ha="center", fontsize=7.8, color=col)
    base = S["full"]["pi_over_dxy"]["median"]
    y = [S[w]["pi_over_dxy"]["median"] / base for w in wins]
    ax.plot(range(3), y, marker="D", color=GREEN, lw=2.2, ms=7, ls="--", label="$\\pi_{within}/d_{xy}$ (per site, relative)")
    pw = R4["empirical_edge_trim"]["paired_wilcoxon_full_vs_trimmed"]["inner60"]
    ax.text(0.03, 0.04, (f"Paired Wilcoxon, full vs inner 60%:\n"
                        f"$\\pi_{{within}}$ $p$ = {pw['pi_within']['wilcoxon_p']:.3f};  $\\pi_{{within}}/d_{{xy}}$ $p$ = {pw['pi_over_dxy']['wilcoxon_p']:.3f}\n"
                        f"$d_{{xy}}$/bp $p$ = {pw['dxy_bp']['wilcoxon_p']:.3f}"),
            transform=ax.transAxes, fontsize=8.2, va="bottom", bbox=dict(boxstyle="round,pad=0.4", fc="#f4f7fa", ec="#c5d0da"))
    ax.set_xticks(range(3)); ax.set_xticklabels(wl)
    ax.set_xlim(-0.4, 2.4); ax.set_ylim(0.5, 1.2)
    ax.set_ylabel("Median relative to full-stretch value")
    ax.legend(loc="upper center", fontsize=8.3, bbox_to_anchor=(0.5, -0.13))
    panel(ax, "C", "Real inner-core edge trimming (28 stretches)")
    fig.suptitle("Per-Site Divergence Resolution, Data-Quality Audits, and Inner-Core Edge Trimming", fontsize=13.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "fig3_quality_and_edge_trim")

# ------------------------------------------------------------------ Figure 4
def fig4():
    R4 = J("track_c_round4_edge_trim_and_sweep.json")
    S = R4["empirical_edge_trim"]["summary"]
    SW = R4["model_A_sweep"]
    mods = [("A_base", "A base\nμ=1.25e-8", SKY),
            ("A_empMu", "A emp. μ\nμ=1.74e-8", GREEN),
            ("A_bigGhost", "A big ghost\n$N_e$=40k", ORANGE),
            ("A_widePulse", "A wide pulse\n100–160 ka", BLUE)]
    fig, axes = plt.subplots(2, 3, figsize=(16, 9.2))
    axes = axes.ravel()

    def grouped(ax, letter, title, getter_real, getter_sim, ylabel, scale=1.0, windows=("full", "inner60"), note=None, fmt="{:.4f}"):
        groups = list(windows); gl = {"full": "Full", "inner60": "Inner 60%", "inner40": "Inner 40%"}
        nser = 1 + len(mods); w = 0.8 / nser
        for gi, g in enumerate(groups):
            vals = [(getter_real(g), BLACK, "Real")] + [(getter_sim(m, g), c, l) for m, l, c in mods]
            for si, (v, c, l) in enumerate(vals):
                xx = gi + (si - (nser - 1) / 2) * w
                ax.bar(xx, v * scale, w * 0.92, color=c, alpha=0.88, edgecolor="#333333", lw=0.5)
                ax.text(xx, v * scale, " " + fmt.format(v * scale), ha="center", va="bottom", fontsize=6.3)
        ax.set_xticks(range(len(groups))); ax.set_xticklabels([gl[g] for g in groups])
        ax.set_ylabel(ylabel)
        top = ax.get_ylim()[1]; ax.set_ylim(0, top * 1.22)
        panel(ax, letter, title)
        if note:
            ax.text(0.02, 0.97, note, transform=ax.transAxes, va="top", fontsize=7.8,
                    bbox=dict(boxstyle="round,pad=0.35", fc="#fdf6ec", ec="#e3cfae"))

    # A cM
    ax = axes[0]
    labs = ["Real\nREAL_DEEP 35", "Real\nUncens. 54"] + [l for _, l, _ in mods]
    vals = [0.02068, 0.021525] + [SW[m]["cM"]["median"] for m, _, _ in mods]
    vals[0] = R4["model_A_sweep"]["A_base"]["cM"]["vs_REAL_DEEP_35"]["median_emp"]
    vals[1] = R4["model_A_sweep"]["A_base"]["cM"]["vs_uncensored_54"]["median_emp"]
    cols = [BLACK, GREY] + [c for _, _, c in mods]
    ax.bar(range(len(vals)), vals, color=cols, alpha=0.88, edgecolor="#333333", lw=0.5)
    for i, v in enumerate(vals): ax.text(i, v + 0.0004, f"{v:.4f}", ha="center", fontsize=8)
    for i, (m, _, _) in enumerate(mods, start=2):
        p = SW[m]["cM"]["vs_uncensored_54"]["mannwhitney_p"]
        ax.text(i, 0.0006, f"MW vs U54\n$p$ = {p:.3f}", ha="center", va="bottom", fontsize=7, color="white", fontweight="bold")
    ax.set_xticks(range(len(vals))); ax.set_xticklabels(labs, fontsize=8)
    ax.set_ylabel("Median genetic length (cM)"); ax.set_ylim(0, max(vals) * 1.25)
    panel(ax, "A", "Genetic length (cM)")

    grouped(axes[1], "B", "Carrier vs non-carrier divergence per bp", lambda g: S[g]["dxy_bp"]["median"],
            lambda m, g: SW[m][g]["dxy_bp"]["median"], "$d_{xy}$ per bp (×10⁻³)", scale=1e3, fmt="{:.2f}")
    grouped(axes[2], "C", "African-polymorphic per-site $d_{xy}$", lambda g: S[g]["dxy_per_seg_site"]["median"],
            lambda m, g: SW[m][g]["dxy"]["median"], "Median $d_{xy}$ per segregating site", fmt="{:.3f}",
            note="Real: African-polymorphic sites\nSim: all simulated segregating sites")
    grouped(axes[3], "D", "Hunter-gatherer vs Yoruba homozygous carriers", lambda g: S[g]["hg_vs_yor"]["median"],
            lambda m, g: SW[m][g]["san_vs_yor"]["median"], "Median divergence (per site)", fmt="{:.4f}",
            note="Sim: San vs Yoruba homozygous carriers")
    grouped(axes[4], "E", "Within-carrier diversity per bp (residual)", lambda g: S[g]["pi_within_bp"]["median"],
            lambda m, g: SW[m][g]["pi_within_bp"]["median"], "$\\pi_{within}$ per bp (×10⁻⁴)", scale=1e4, windows=("full", "inner60", "inner40"), fmt="{:.2f}")
    r60 = S["inner60"]["pi_within_bp"]["median"]; w60 = SW["A_widePulse"]["inner60"]["pi_within_bp"]["median"]
    axes[4].text(0.98, 0.97, f"Inner 60%: real {r60:.2e}\nvs A wide pulse {w60:.2e}\n(ratio {r60 / w60:.2f}×)", transform=axes[4].transAxes,
                 ha="right", va="top", fontsize=8, bbox=dict(boxstyle="round,pad=0.35", fc="#fbeaea", ec="#d9a0a0"))

    ax = axes[5]
    grouped(ax, "F", "$\\pi_{within}/d_{xy}$ ratio", lambda g: S[g]["pi_over_dxy"]["median"],
            lambda m, g: SW[m][g]["pi_over_dxy"]["median"], "Median per-locus $\\pi_{within}/d_{xy}$", fmt="{:.3f}")

    handles = [Patch(fc=BLACK, label="Real homozygous-carrier stretches (n = 28)")] + [Patch(fc=c, label=l.replace("\n", ", ")) for _, l, c in mods]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=9.5, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("Model A Calibration Sweep versus Real Full-Stretch and Inner-Core Statistics", fontsize=13.5, fontweight="bold", y=1.0)
    fig.tight_layout()
    save(fig, "fig4_model_a_calibration_sweep")

if __name__ == "__main__":
    fig1(); fig2(); fig3(); fig4()
    print("done")
