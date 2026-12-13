"""Publication figures for the revised ESCC cuproptosis article (300 dpi PNG + PDF)."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

O = "output/"; F = "figures/"
E = os.path.join(os.environ.get("ECC_PROJECT", ".."), "results", "enrichment") + "/"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
GREY, INK, INK2, GRID = "#9c9c9c", "#191919", "#666666", "#e6e6e6"
C23, C53 = BLUE, ORANGE           # cohort identity: GSE23400 = slot 1, GSE53625 = slot 2
NORM, TUM = "#9c9c9c", RED         # tissue identity in PCA
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "axes.edgecolor": INK2, "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "legend.fontsize": 7, "savefig.dpi": 300, "figure.dpi": 100})

def panel(ax, letter, x=-0.14, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="left", color=INK)

def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, lw=0.5); ax.set_axisbelow(True)

def save(fig, name):
    fig.savefig(F + name + ".png", bbox_inches="tight", facecolor="white")
    fig.savefig(F + name + ".pdf", bbox_inches="tight", facecolor="white"); plt.close(fig)

core = "FDX1 LIAS LIPT1 DLD DLAT PDHA1 PDHB DLST MTF1 GLS CDKN2A SLC31A1 ATP7A ATP7B DBT GCSH HSPB1 HSPA9 NLRP3 NFE2L2 SLC31A2".split()
pro7 = core[:7]; anti3 = ["MTF1", "GLS", "CDKN2A"]

# ------------------------------------------------------------------ Figure 1: design
fig, ax = plt.subplots(figsize=(7.2, 4.4)); ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")
def box(x, y, w, h, title, body, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc="white", ec=ec, lw=1.2))
    ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top", fontsize=8, fontweight="bold", color=INK)
    ax.text(x + w / 2, y + h - 6.0, body, ha="center", va="top", fontsize=6.2, color=INK2, linespacing=1.35)
def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.9))
box(2, 44, 30, 16, "Discovery: GSE23400", "Affymetrix U133A (GPL96)\n53 tumor–normal pairs\n13,631 genes", C23)
box(68, 44, 30, 16, "Validation: GSE53625", "Agilent lncRNA+mRNA (GPL18109)\n179 tumor–normal pairs, survival\n20,275 genes (probe re-annotation)", C53)
box(35, 46, 30, 12, "Paired limma model", "patient fixed effect\nFDR < 0.05, |log2FC| > 1", INK2)
arrow(32, 52, 35, 52); arrow(68, 52, 65, 52)
box(2, 22, 30, 18, "Transcriptome-wide", "DEG signature & replication\nGO / KEGG / Reactome ORA, GSEA\nQC-outlier sensitivity", INK2)
box(35, 22, 30, 18, "Cuproptosis tests", "per-gene effects (21 regulators)\nROAST (self-contained) vs CAMERA\n(competitive); directional axes;\nco-expression coherence", INK2)
box(68, 22, 30, 18, "Network & clinical", "signed WGCNA (bicor);\nkME for all genes;\nvariance-matched placement null;\nmodule replication; Cox models", INK2)
for x in (17, 50, 83): arrow(50, 46, x, 40.5)
box(20, 2, 60, 15, "Integrated inference", "Which cuproptosis signals replicate across platforms?\nAre they specific (competitive) or part of global reprogramming?\nAre they explained by tissue composition? Are they prognostic?", INK)
for x in (17, 50, 83): arrow(x, 22, 50, 17.5)
save(fig, "Figure1_StudyDesign")

# ------------------------------------------------------------------ Figure 2: data structure & replication
pca = pd.read_csv(O + "pca_scores.csv"); de1 = pd.read_csv(O + "DE_GSE23400_paired_limma.csv", index_col=0)
cc = pd.read_csv(O + "crosscohort_logFC.csv"); rep = pd.read_csv(O + "replication_DEG_signature.csv").iloc[0]
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.2)); axs = axs.ravel()
for ax, coh, L in zip(axs[:2], ["GSE23400", "GSE53625"], "AB"):
    d = pca[pca.cohort == coh]
    for g, col in (("Normal", NORM), ("Tumor", TUM)):
        s = d[d.group == g]; ax.scatter(s.PC1, s.PC2, s=12, c=col, edgecolors="white", linewidths=0.4, label=f"{g} (n={len(s)})")
    ax.set_xlabel(f"PC1 ({d.ve1.iloc[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({d.ve2.iloc[0]*100:.1f}%)")
    ax.set_title(f"{coh}: top-2,000 variable genes", loc="left"); ax.legend(loc="best", handletextpad=0.2); panel(ax, L)
ax = axs[2]; sig = (de1["adj.P.Val"] < .05) & (de1.logFC.abs() > 1)
ax.scatter(de1.logFC[~sig], -np.log10(de1["P.Value"][~sig]), s=3, c="#cfcfcf", lw=0, rasterized=True)
up = sig & (de1.logFC > 0); dn = sig & (de1.logFC < 0)
ax.scatter(de1.logFC[up], -np.log10(de1["P.Value"][up]), s=5, c=RED, lw=0, label=f"Up (n={up.sum()})", rasterized=True)
ax.scatter(de1.logFC[dn], -np.log10(de1["P.Value"][dn]), s=5, c=BLUE, lw=0, label=f"Down (n={dn.sum()})", rasterized=True)
offs = {"CRNN": (-4, -9), "TGM3": (4, 3)}
for g in ["MMP1", "SPP1", "COL1A1", "POSTN", "CRISP3", "MAL", "CRNN", "TGM3"]:
    ax.annotate(g, (de1.loc[g, "logFC"], -np.log10(de1.loc[g, "P.Value"])), fontsize=6, color=INK, xytext=offs.get(g, (3, 2)), textcoords="offset points")
for g in pro7 + anti3:
    ax.scatter(de1.loc[g, "logFC"], -np.log10(de1.loc[g, "P.Value"]), s=14, facecolors="none", edgecolors=INK, lw=0.7)
ax.axvline(1, color=GREY, lw=0.5, ls="--"); ax.axvline(-1, color=GREY, lw=0.5, ls="--")
ax.set_xlabel("log2 fold change (tumor vs paired normal)"); ax.set_ylabel("-log10 P"); ax.set_title("GSE23400 paired limma (circles: Tsvetkov genes)", loc="left")
ax.legend(loc="upper left", markerscale=2); panel(ax, "C")
ax = axs[3]; dd = cc[cc.DEG_23400]
ax.scatter(cc.logFC_23400, cc.logFC_53625, s=3, c="#cfcfcf", lw=0, rasterized=True, label=f"All shared genes (n={len(cc):,})")
ax.scatter(dd.logFC_23400, dd.logFC_53625, s=6, c=C23, lw=0, rasterized=True, label=f"GSE23400 DEGs (n={len(dd)})")
lim = [-5, 5]; ax.plot(lim, lim, color=GREY, lw=0.6, ls="--"); ax.axhline(0, color=GRID, lw=0.6); ax.axvline(0, color=GRID, lw=0.6)
ax.set_xlim(lim); ax.set_ylim(lim); ax.set_xlabel("log2FC, GSE23400 (discovery)"); ax.set_ylabel("log2FC, GSE53625 (validation)")
ax.set_title("Cross-platform replication", loc="left"); ax.legend(loc="upper left", markerscale=2)
ax.text(0.98, 0.04, f"All genes r = {rep.logFC_pearson_all:.2f}\nDEGs r = {rep.logFC_pearson_DEGs:.2f}\n{int(rep.same_direction_FDR05)}/{int(rep.discovery_DEGs_shared)} DEGs replicated\n(same sign, FDR < 0.05)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=INK)
panel(ax, "D"); fig.tight_layout(); save(fig, "Figure2_DataStructure_Replication")

# ------------------------------------------------------------------ Figure 3: enrichment (replaces blank original Figure 4)
go = pd.read_csv(E + "AllSig_GO_BP_simplified.csv").head(10); kg = pd.read_csv(E + "AllSig_KEGG.csv").head(10); rc = pd.read_csv(E + "AllSig_Reactome.csv").head(10)
fig, axs = plt.subplots(3, 1, figsize=(6.0, 8.2))
for ax, d, t, L in zip(axs, [go, kg, rc], ["GO biological process", "KEGG", "Reactome"], "ABC"):
    d = d.iloc[::-1]; y = np.arange(len(d)); v = -np.log10(d["p.adjust"])
    ax.barh(y, v, height=0.62, color=BLUE)
    for yi, vi, n in zip(y, v, d["Count"]): ax.text(vi + 0.2, yi, str(n), va="center", fontsize=6, color=INK2)
    lab = [s if len(s) <= 62 else s[:60] + "…" for s in d.Description]
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=6.3); ax.set_xlabel("-log10 FDR"); ax.set_title(t, loc="left")
    grid(ax, "x"); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0); panel(ax, L, x=-0.75, y=1.0)
fig.text(0.99, 0.005, "Over-representation of the 524 GSE23400 DEGs (universe = all expressed genes); numbers = overlapping genes.", ha="right", fontsize=6, color=INK2)
fig.tight_layout(h_pad=1.0); save(fig, "Figure3_FunctionalEnrichment")

# ------------------------------------------------------------------ Figure 4: per-gene forest, both cohorts
pg = pd.read_csv(O + "cuproptosis_core_pergene.csv")
order = pro7 + anti3 + [g for g in core if g not in pro7 + anti3]
fig, ax = plt.subplots(figsize=(5.2, 6.4)); y0 = np.arange(len(order))[::-1]
for coh, col, off, mk in (("GSE23400", C23, 0.17, "o"), ("GSE53625", C53, -0.17, "s")):
    d = pg[pg.cohort == coh].set_index("gene").loc[order]
    ax.errorbar(d.logFC, y0 + off, xerr=[d.logFC - d["CI.L"], d["CI.R"] - d.logFC], fmt="none", ecolor=col, elinewidth=1.0, capsize=0)
    filled = d.FDR < 0.05
    ax.scatter(d.logFC[filled], (y0 + off)[filled.values], s=22, marker=mk, c=col, edgecolors="white", linewidths=0.5, zorder=3, label=f"{coh} (FDR < 0.05)")
    ax.scatter(d.logFC[~filled], (y0 + off)[~filled.values], s=22, marker=mk, facecolors="white", edgecolors=col, linewidths=0.9, zorder=3, label=f"{coh} (n.s.)")
ax.axvline(0, color=INK2, lw=0.6); ax.axvline(1, color=GREY, lw=0.5, ls="--"); ax.axvline(-1, color=GREY, lw=0.5, ls="--")
ax.set_yticks(y0); ax.set_yticklabels(order); ax.set_xlabel("log2 fold change, tumor vs paired normal (95% CI)")
for lo, hi, lab in ((0, 7, "Pro-cuproptosis\n(lipoylation / PDH)"), (7, 10, "Resistance\n(Tsvetkov 2022)"), (10, 21, "Other regulators /\ncopper transport")):
    ya, yb = y0[hi - 1] - 0.45, y0[lo] + 0.45; ax.axhspan(ya, yb, color="#f5f5f5" if lo == 7 else "white", zorder=0)
    ax.text(1.02, (ya + yb) / 2, lab, transform=ax.get_yaxis_transform(), fontsize=6.5, va="center", color=INK2)
ax.set_ylim(-0.7, len(order) - 0.3); grid(ax, "x"); ax.legend(loc="lower left", fontsize=6.3, ncol=1)
ax.set_title("21 cuproptosis regulators in two independent paired cohorts", loc="left")
save(fig, "Figure4_CuproptosisGenes_Forest")

# ------------------------------------------------------------------ Figure 5: axis-level tests
sc = pd.read_csv(O + "scores_per_sample.csv"); st = pd.read_csv(O + "cuproptosis_scores_paired.csv")
gs = pd.read_csv(O + "cuproptosis_geneset_tests.csv"); co = pd.read_csv(O + "cuproptosis_coexpression_coherence.csv")
fig = plt.figure(figsize=(7.4, 7.0)); gsp = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], hspace=0.62, wspace=0.42)
ax = fig.add_subplot(gsp[0, :])
labels = {"core21_meanZ_original": "Original composite\n(21-gene mean z)", "pro7": "Pro-cuproptosis axis\n(7 lipoylation/PDH)", "anti3": "Resistance axis\n(MTF1, GLS, CDKN2A)", "balance_pro_minus_anti": "Balance\n(pro − resistance)"}
pos = 0; ticks = []
for k, lab in labels.items():
    for coh, col, off in (("GSE23400", C23, -0.2), ("GSE53625", C53, 0.2)):
        d = sc[sc.cohort == coh]; dt = d[d.group == "Tumor"].set_index("patient")[k]; dn = d[d.group == "Normal"].set_index("patient")[k]
        diff = (dt - dn.loc[dt.index]).values
        parts = ax.violinplot(diff, positions=[pos + off], widths=0.36, showextrema=False)
        for p in parts["bodies"]: p.set_facecolor(col); p.set_alpha(0.28); p.set_edgecolor("none")
        q1, med, q3 = np.percentile(diff, [25, 50, 75]); ax.plot([pos + off] * 2, [q1, q3], color=col, lw=2.2); ax.scatter(pos + off, med, s=16, c="white", edgecolors=col, zorder=3, lw=1)
        p = st[(st.cohort == coh) & (st.score == k)].iloc[0]
        ax.text(pos + off, 4.75, f"dz {p.cohens_dz:+.2f}\nP={p.wilcoxon_p:.1g}", ha="center", fontsize=5.8, color=INK)
    ticks.append(pos); pos += 1
ax.axhline(0, color=INK2, lw=0.6); ax.set_xticks(ticks); ax.set_xticklabels(list(labels.values()), fontsize=7)
ax.set_ylabel("Paired difference\n(tumor − normal, z units)"); ax.set_ylim(-4.2, 5.9); ax.set_yticks(range(-4, 5)); grid(ax)
ax.scatter([], [], c=C23, s=20, label="GSE23400 (53 pairs)"); ax.scatter([], [], c=C53, s=20, label="GSE53625 (179 pairs)"); ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.22), ncol=2)
ax.set_title("A composite score masks opposite-signed arms (Wilcoxon signed-rank P; Cohen's dz)", loc="left"); panel(ax, "A", x=-0.07)
# B: self-contained vs competitive
ax = fig.add_subplot(gsp[1, 0]); sets = ["core21", "tsvetkov10", "pro_lipoylation7", "anti3", "copper_transport4", "mito_context_expanded"]
names = ["Core 21", "Tsvetkov 10", "Pro (7)", "Resistance (3)", "Cu transport (4)", "Mito context (148)"]
y = np.arange(len(sets))[::-1]
for coh, col, mk, off in (("GSE23400", C23, "o", 0.14), ("GSE53625", C53, "s", -0.14)):
    d = gs[gs.cohort == coh].set_index("set").loc[sets]
    ax.scatter(-np.log10(d.roast_p_mixed), y + off, marker=mk, c=col, s=22, edgecolors="white", lw=0.4, label=f"{coh} ROAST (self-contained)")
    ax.scatter(-np.log10(d.camera_p_estcorr), y + off, marker=mk, facecolors="white", edgecolors=col, s=22, lw=0.9, label=f"{coh} CAMERA (competitive)")
ax.axvline(-np.log10(0.05), color=GREY, ls="--", lw=0.6); ax.set_yticks(y); ax.set_yticklabels(names); ax.set_xlabel("-log10 P")
ax.set_title("Perturbed, but not more than the\naverage gene", loc="left"); grid(ax, "x"); ax.legend(fontsize=5.6, loc="upper left", bbox_to_anchor=(-0.45, -0.2), ncol=2); panel(ax, "B", x=-0.42)
ax.text(4.05, y[0] + 0.55, "ROAST minimum P\n(9,999 rotations)", fontsize=5.5, color=INK2, ha="right")
# C: coherence
ax = fig.add_subplot(gsp[1, 1]); cats = [("core21", "Normal"), ("core21", "Tumor"), ("pro7", "Normal"), ("pro7", "Tumor")]
x = np.arange(len(cats))
for coh, col, off in (("GSE23400", C23, -0.18), ("GSE53625", C53, 0.18)):
    d = co[co.cohort == coh].set_index(["set", "group"]).loc[cats]
    ax.bar(x + off, d.z, width=0.34, color=col, label=coh)
    for xi, (zv, pv) in enumerate(zip(d.z, d.p_upper)): ax.text(xi + off, zv + 0.12, f"{pv:.2g}", ha="center", fontsize=5.6, color=INK)
ax.axhline(1.645, color=GREY, ls="--", lw=0.6); ax.text(-0.45, 1.75, "z = 1.645", fontsize=5.5, color=INK2, ha="left"); ax.set_xticks(x); ax.set_xticklabels(["Core 21\nnormal", "Core 21\ntumor", "Pro (7)\nnormal", "Pro (7)\ntumor"])
ax.set_ylabel("Co-expression coherence (z vs\nexpression-matched random sets)"); ax.set_title("Only the lipoylation/PDH arm is a\nco-regulated unit", loc="left"); grid(ax); ax.legend(loc="upper left"); panel(ax, "C", x=-0.3)
save(fig, "Figure5_CuproptosisAxes")

# ------------------------------------------------------------------ Figure 6: corrected WGCNA
fi = pd.read_csv(O + "wgcna_soft_threshold.csv"); mt = pd.read_csv(O + "wgcna_module_trait.csv"); mr = pd.read_csv(O + "wgcna_module_replication_GSE53625.csv")
kme = pd.read_csv(O + "wgcna_kME_all_genes.csv", index_col=0); sd = pd.read_csv(O + "gene_sd_23400.csv", index_col=0).SD
fig, axs = plt.subplots(1, 3, figsize=(7.6, 3.1), gridspec_kw={"width_ratios": [0.9, 1.25, 1.0]})
ax = axs[0]; sr = -np.sign(fi.slope) * fi["SFT.R.sq"]
ax.plot(fi.Power, sr, color=BLUE, lw=1.6, marker="o", ms=3); ax.axhline(0.85, color=GREY, ls="--", lw=0.6)
pw = int(fi.Power[sr >= 0.85].iloc[0]); ax.axvline(pw, color=INK2, lw=0.6); ax.text(pw + 0.3, 0.1, f"β = {pw}", fontsize=7, color=INK)
ax.set_xlabel("Soft-threshold power"); ax.set_ylabel("Signed scale-free fit R²"); ax.set_title("Signed bicor network", loc="left"); grid(ax); panel(ax, "A", x=-0.3)
ax = axs[1]; mods = mt[mt.module != "grey"].sort_values("r_tumor"); y = np.arange(len(mods))
r2 = mr.set_index("module").r_tumor_53625.reindex(mods.module)
for yi, a, b in zip(y, mods.r_tumor, r2): ax.plot([a, b], [yi, yi], color=GRID, lw=2, zorder=1)
ax.scatter(mods.r_tumor, y, c=C23, s=24, zorder=3, label="GSE23400 (discovery)"); ax.scatter(r2, y, c=C53, marker="s", s=22, zorder=3, label="GSE53625 (same genes)")
lab = {"turquoise": "proliferation", "yellow": "basement membrane/ECM", "black": "interferon/MHC-I", "magenta": "immunoglobulin", "purple": "T cell/MHC-II",
       "green": "RNA processing", "pink": "UGT1A/xenobiotic", "brown": "smooth muscle", "blue": "squamous differentiation", "red": "stromal/adipose"}
ax.set_yticks(y); ax.set_yticklabels([f"{m} ({n}) · {lab.get(m, '')}" for m, n in zip(mods.module, mods.n_genes)], fontsize=6)
ax.axvline(0, color=INK2, lw=0.6); ax.set_xlabel("Eigengene correlation with tumor status"); ax.set_xlim(-1, 1)
ax.set_title("Modules replicate across platforms", loc="left"); grid(ax, "x"); ax.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.17), fontsize=5.8, ncol=2); panel(ax, "B", x=-0.75)
ax = axs[2]; kc = [c for c in kme.columns if c.startswith("kME_") and c != "kME_grey"]
maxk = kme[kc].abs().max(1); bins = pd.qcut(sd.rank(), 20, labels=False)
rng = np.random.default_rng(1); null = []
for _ in range(5000):
    pick = [rng.choice(sd.index[bins == bins[g]]) for g in core]; null.append(maxk[pick].mean())
null = np.array(null); obs = maxk[core].mean()
ax.hist(null, bins=40, color="#cfcfcf"); ax.axvline(obs, color=RED, lw=1.4)
ax.text(obs, ax.get_ylim()[1] * 0.92, f" 21 regulators\n mean = {obs:.2f}\n P(lower) = {(1+(null<=obs).sum())/5001:.3f}", fontsize=6.3, color=INK, va="top")
ax.set_xlabel("Mean max |kME| (SD-matched random sets)"); ax.set_ylabel("Count"); ax.set_title("Weaker integration than\nvariance-matched genes", loc="left"); panel(ax, "C", x=-0.25)
fig.tight_layout(w_pad=0.8); save(fig, "Figure6_WGCNA_Corrected")

# ------------------------------------------------------------------ Figure 7: survival
cx = pd.read_csv(O + "survival_cox_GSE53625.csv"); cl = pd.read_csv(O + "survival_clinical.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.4, 4.6), gridspec_kw={"width_ratios": [1.05, 1]})
ax = axs[0]; d = cx[cx.adjusted].copy(); orderS = ["pro7", "anti3", "balance"] + order
d = d.set_index("variable").loc[orderS]; y = np.arange(len(d))[::-1]
ax.errorbar(d.HR, y, xerr=[d.HR - d.lower95, d.upper95 - d.HR], fmt="none", ecolor=INK2, elinewidth=0.9)
ax.scatter(d.HR, y, c=[VIOLET if v in ("pro7", "anti3", "balance") else INK2 for v in d.index], s=[30 if v in ("pro7", "anti3", "balance") else 14 for v in d.index], zorder=3)
ax.axvline(1, color=INK2, lw=0.6); ax.set_xlim(0.65, 1.55)
ax.set_yticks(y); ax.set_yticklabels(["Pro axis", "Resistance axis", "Balance"] + list(d.index[3:]), fontsize=6.3)
ax.set_xlabel("HR per SD (age, sex, TNM-adjusted; 95% CI)"); ax.set_title("No cuproptosis feature is prognostic\n(179 patients, 106 deaths; min FDR = %.2f)" % cx[cx.adjusted].FDR_within_genes.min(), loc="left")
grid(ax, "x"); panel(ax, "A", x=-0.3)
ax = axs[1]; kmf = KaplanMeierFitter()
for g, col in (("Low", BLUE), ("High", ORANGE)):
    s = cl[cl.pro7_grp == g]; kmf.fit(s.time, s.event, label=f"Pro axis {g.lower()} (n={len(s)})"); kmf.plot_survival_function(ax=ax, ci_show=False, color=col, lw=1.6, show_censors=True, censor_styles={"ms": 3, "marker": "|"})
lr = logrank_test(cl.time[cl.pro7_grp == "Low"], cl.time[cl.pro7_grp == "High"], cl.event[cl.pro7_grp == "Low"], cl.event[cl.pro7_grp == "High"])
p_cont = cx[(cx.variable == "pro7") & (cx.adjusted)].p.iloc[0]
ax.text(0.97, 0.95, f"Log-rank P = {lr.p_value:.2f} (median split)\nAdjusted Cox, continuous: P = {p_cont:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=6.5, color=INK)
ax.set_xlabel("Months"); ax.set_ylabel("Overall survival probability"); ax.set_ylim(0, 1.02); ax.set_title("GSE53625 tumors", loc="left"); ax.legend(loc="lower left"); grid(ax); panel(ax, "B", x=-0.18)
fig.tight_layout(w_pad=1.2); save(fig, "Figure7_Survival")
print("figures done")
