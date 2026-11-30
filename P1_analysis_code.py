"""
P1 manuscript — custom analysis code
=====================================
Fig. 4a        Lipidomics volcano (Sen vs Prol): Student's t-test on log2 values + BH FDR
Fig. 2e, 3a,   RNA-seq heatmaps: row-wise z-score of TPM
    4d
Fig. 6b-d      Liver aging axis (Old-Veh vs Young): lipid OLS (~ group + cohort),
               DESeq2 (~ cohort + group) -> preranked GSEA

Not covered here (standard software / vendor pipeline; see Methods):
  GO enrichment (Fig. 2d) — Azenta; image quantification (Fig. 1, ED2) — ImageJ;
  t-tests / ANOVA on qPCR, TG, WB — GraphPad Prism; spatial lipidomics — see Methods.

Environment: Python 3.13, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1,
             pydeseq2 0.6.0, gseapy 1.3.2, matplotlib 3.11.2
Run:         python P1_analysis_code.py
"""
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({"svg.fonttype": "none", "font.size": 8})
RB = LinearSegmentedColormap.from_list("rb", ["#2166ac", "#f7f7f7", "#b2182b"])
LPL = ["LPC", "LPE", "LPG", "LPI", "LPS"]


# ======================================================================
# CONFIG — edit file names / sample columns to match your files
# ======================================================================
# Fig. 4a: Supplementary Table 2, sheet "1_Cells", "Individual species" block.
# Each biological sample has 3 technical replicates ("<sample>_RepN | source value");
# the technical mean is used per biological sample.
CELL_LIPID_XLSX = "Supplementary_Table_2_Lipidomics.xlsx"
CELL_LIPID_SHEET = "1_Cells"
CELL_SPECIES_HEADER_ROW = 50                             # 0-based row of the species header
PROL = ["Proliferating01", "Proliferating02", "Proliferating03"]
SEN = ["Senescent01", "Senescent02", "Senescent03"]
VOLCANO_FC, VOLCANO_FDR = 1.0, 0.05                      # |log2FC| and FDR cut-offs

# RNA-seq heatmaps: TPM table with columns ID (Ensembl), samples, Gene.name.
# Samples: Y = proliferating (Prol), S = senescent (Sen), LL/LH = Sen lipid-low/high.
FIG2E_GENES = ["IL1A", "FLT3LG", "CSF3", "IL12B", "CSF1", "CSF2", "CXCL8", "CXCL1", "VEGFA",
               "TNF", "CXCL10", "IL15", "CCL5", "CCL7", "CCL2", "IL27", "IL6", "CCL3",
               "IL1B", "PDGFA"]
FIG4D_GENES = {"Generation": ["PLA2G4C", "PLA2G6", "PLA2G12A", "PLA2G16", "PLBD2", "ABHD16A", "ABHD4"],
               "Remodeling": ["MBOAT1", "MBOAT2", "MBOAT7", "LPCAT3", "LPGAT1"],
               "Turnover":   ["PNPLA6", "PNPLA7", "GDPD1"]}
HEATMAPS = {
    "Fig2e": dict(tpm="TPM_SenLL_SenLH_Prol_Sen.csv", genes=FIG2E_GENES, genes_as_columns=True,
                  samples=["LL1", "LL2", "LL3", "LH1", "LH2", "LH3"]),
    "Fig3a": dict(tpm="TPM_SenLL_SenLH_Prol_Sen.csv", genes="genes_Fig3a.csv",   # columns: gene, category
                  samples=["Y1", "Y2", "Y3", "S1", "S2", "S3"], genes_as_columns=True),
    "Fig4d": dict(tpm="TPM_SenLL_SenLH_Prol_Sen.csv", genes=FIG4D_GENES,
                  samples=["Y1", "Y2", "Y3", "S1", "S2", "S3"]),
}
ALIAS = {"PLA2G16": "PLAAT3"}                             # renamed in newer annotations

# Fig. 6: liver. Input files contain the final sample set and labels.
LIVER_LIPID_XLSX = "Liver_lipidomics_perMG_normalized_QC.xlsx"
COUNTS_CSV = "raw_counts_Liver.csv"                       # liver RAW counts (not TPM)
HALLMARK_GMT = "HALLMARK_INFLAMMATORY_RESPONSE.v2026.2.Hs.gmt"   # MSigDB v2026.2
YOUNG = [f"P16-Y{i}" for i in range(1, 6)] + ["P21-Y4", "P21-Y5"]   # labels as deposited in GEO
OLD = ["P16-O-V1", "P16-O-V3", "P16-O-V4", "P16-O-V5",   # P16-O-V2, P21-O-V4 excluded (QC)
       "P21-O-V1", "P21-O-V2", "P21-O-V3", "P21-O-V5"]


# ======================================================================
# 1. Fig. 4a — lipidomics volcano (Sen vs Prol)
# ======================================================================
def fig4a_volcano():
    d = pd.read_excel(CELL_LIPID_XLSX, CELL_LIPID_SHEET, header=CELL_SPECIES_HEADER_ROW)
    d = d.dropna(subset=["Species"])
    for smp in PROL + SEN:                                         # technical mean per sample
        reps = [c for c in d.columns if str(c).startswith(smp + "_Rep") and "source value" in str(c)]
        d[smp] = d[reps].astype(float).mean(axis=1)
    keep = (d[PROL + SEN] > 0).all(axis=1)                         # log2 needs positive values
    print(f"[Fig4a] {len(d)} species; {(~keep).sum()} with a zero mean excluded")
    d = d[keep].copy()
    a = np.log2(d[PROL].values)
    b = np.log2(d[SEN].values)
    d["log2FC"] = b.mean(1) - a.mean(1)
    d["p"] = stats.ttest_ind(b, a, axis=1).pvalue                 # Student's t on log2 values
    d["FDR"] = stats.false_discovery_control(d["p"], method="bh")
    up = (d["FDR"] < VOLCANO_FDR) & (d["log2FC"] > VOLCANO_FC)
    dn = (d["FDR"] < VOLCANO_FDR) & (d["log2FC"] < -VOLCANO_FC)
    is_lpl = d["Subclass"].isin(LPL)
    d[["Subclass", "Species"] + PROL + SEN + ["log2FC", "p", "FDR"]].to_csv("Fig4a_volcano_stats.csv", index=False)

    fig, ax = plt.subplots(figsize=(2.6, 2.6))
    x, y = d["log2FC"], -np.log10(d["p"])
    ax.scatter(x[~(up | dn)], y[~(up | dn)], s=5, c="#bdbdbd", lw=0)
    ax.scatter(x[dn], y[dn], s=6, c="#2166ac", lw=0, label="Down")
    ax.scatter(x[up], y[up], s=6, c="#b2182b", lw=0, label="Up")
    ax.scatter(x[is_lpl & (up | dn)], y[is_lpl & (up | dn)], s=10, facecolors="none",
               edgecolors="#2ca02c", lw=0.7, label="LPL")
    ax.axvline(VOLCANO_FC, ls="--", c="k", lw=0.5); ax.axvline(-VOLCANO_FC, ls="--", c="k", lw=0.5)
    ax.set_xlabel("log2FC (Sen / Prol)"); ax.set_ylabel("-log10 P")
    ax.legend(frameon=False, fontsize=6)
    fig.savefig("Fig4a_volcano.svg", bbox_inches="tight"); plt.close(fig)


# ======================================================================
# 2. RNA-seq heatmaps — row-wise z-score of TPM
# ======================================================================
def _gene_groups(genes):
    """list -> one group; dict -> {group: genes}; .csv path -> columns gene, category."""
    if isinstance(genes, dict):
        return genes
    if isinstance(genes, str):
        g = pd.read_csv(genes)
        return {k: list(v["gene"]) for k, v in g.groupby("category", sort=False)}
    return {"": list(genes)}


def zscore_heatmap(name, tpm, genes, samples, genes_as_columns=False):
    import os
    if isinstance(genes, str) and not os.path.exists(genes):
        print(f"[{name}] gene list file not found ({genes}); skipped")
        return
    t = pd.read_csv(tpm)
    t["_sum"] = t[samples].sum(axis=1)                             # duplicated symbols: keep the
    t = (t.sort_values("_sum", ascending=False)                    # most highly expressed row
          .drop_duplicates("Gene.name").set_index("Gene.name"))
    groups, order, bounds = _gene_groups(genes), [], []
    for grp, gl in groups.items():
        for g in gl:
            hit = g if g in t.index else ALIAS.get(g)
            if hit in t.index:
                order.append((g, hit))
            else:
                print(f"[{name}] not found in TPM table: {g}")
        bounds.append((grp, len(order)))
    m = t.loc[[h for _, h in order], samples].astype(float)
    m.index = [g for g, _ in order]
    z = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1, ddof=1), axis=0)  # = Excel STANDARDIZE + STDEV.S
    z.to_csv(f"{name}_zscore.csv")

    show = z.T if genes_as_columns else z
    w, h = (0.14 * len(z) + 1.2, 0.18 * len(samples) + 1) if genes_as_columns \
        else (0.25 * len(samples) + 1.2, 0.14 * len(z) + 0.8)
    fig, ax = plt.subplots(figsize=(w, h))
    im = ax.imshow(show.values, cmap=RB, vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(show.shape[1])); ax.set_xticklabels(show.columns, rotation=90, fontsize=5)
    ax.set_yticks(range(show.shape[0])); ax.set_yticklabels(show.index, fontsize=5)
    for _, end in bounds[:-1]:                                    # category separators
        (ax.axvline if genes_as_columns else ax.axhline)(end - 0.5, color="k", lw=0.6)
    fig.colorbar(im, ax=ax, shrink=0.5, label="z-score")
    fig.savefig(f"{name}_heatmap.svg", bbox_inches="tight"); plt.close(fig)


# ======================================================================
# 3. Fig. 6b-d — liver aging axis (Old-Veh vs Young), cohorts pooled
# ======================================================================
def fig6_aging():
    import gseapy as gp
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    samples = YOUNG + OLD
    group = np.array([0] * len(YOUNG) + [1] * len(OLD))           # 0 = Young, 1 = Old-Veh
    cohort = np.array([0 if s.startswith("P16") else 1 for s in samples])
    classes = LPL + ["PC", "PE", "PG", "PI", "PS", "Cer", "SM", "ChE", "DG", "TG"]

    # --- lipidomics: log2(abundance per mg) ~ group + cohort (OLS) ---
    def read_permg(sheet):
        d = pd.read_excel(LIVER_LIPID_XLSX, sheet, header=1)
        d.columns = [str(c).replace(" (per mg)", "") for c in d.columns]
        return d

    X = np.column_stack([np.ones(len(samples)), group, cohort])
    dof = len(samples) - X.shape[1]
    XtX_inv = np.linalg.inv(X.T @ X)
    tcrit = stats.t.ppf(0.975, dof)

    def aging_effect(mat):
        rows = []
        for name, r in mat.iterrows():
            y = np.log2(r[samples].astype(float).values)
            b = XtX_inv @ X.T @ y
            resid = y - X @ b
            se = np.sqrt(resid @ resid / dof * XtX_inv[1, 1])
            p = 2 * stats.t.sf(abs(b[1] / se), dof)
            rows.append([name, b[1], se, b[1] - tcrit * se, b[1] + tcrit * se, 2 ** b[1], p])
        return pd.DataFrame(rows, columns=["Name", "log2FC", "SE", "CI low", "CI high", "FC", "p"])

    sub = read_permg("perMG_subclass_QC").set_index("Subclass").rename(index={"DAG": "DG", "TAG": "TG"})
    cls = aging_effect(sub.loc[classes])
    sp = read_permg("perMG_species_QC")
    sp = sp[sp["Subclass"] == "LPC"].copy()
    sp["Species"] = sp["Species"].str.replace(r"\+H$", "", regex=True)
    lpc = aging_effect(sp.set_index("Species").drop(columns="Subclass")).sort_values("log2FC")
    with pd.ExcelWriter("Fig6_lipid_aging_stats.xlsx") as w:
        cls.to_excel(w, sheet_name="class_Aging", index=False)
        lpc.to_excel(w, sheet_name="LPCsp_Aging", index=False)

    # Fig. 6c: lipid-class forest plot (log2FC ± s.e.)
    fig, ax = plt.subplots(figsize=(2.6, 3.2))
    y = np.arange(len(cls))[::-1]
    col = ["#d62728" if n in LPL else "#9e9e9e" for n in cls["Name"]]
    ax.errorbar(cls["log2FC"], y, xerr=cls["SE"], fmt="none", ecolor=col, elinewidth=1)
    ax.scatter(cls["log2FC"], y, c=col, s=22, zorder=3)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_yticks(y); ax.set_yticklabels(cls["Name"])
    ax.set_xlim(-1.5, 1.5); ax.set_xlabel("log2FC (Old / Young)")
    for yy, p in zip(y, cls["p"]):
        ax.text(1.55, yy, f"p={p:.3f}", fontsize=6, va="center")
    fig.savefig("Fig6c_lipid_class_forest.svg", bbox_inches="tight"); plt.close(fig)

    # Fig. 6d: LPC-species waterfall
    fig, ax = plt.subplots(figsize=(2.2, 3.6))
    ax.barh(np.arange(len(lpc)), lpc["log2FC"], color="#d62728", height=0.75)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_yticks(np.arange(len(lpc))); ax.set_yticklabels(lpc["Name"], fontsize=5.5)
    ax.set_xlim(-1.5, 1.5); ax.set_xlabel("log2FC (Old / Young)")
    fig.savefig("Fig6d_LPC_species_waterfall.svg", bbox_inches="tight"); plt.close(fig)

    # --- RNA-seq: DESeq2 (~ cohort + group) -> preranked GSEA ---
    counts = pd.read_csv(COUNTS_CSV).dropna(subset=["Gene.name"])
    symbol = counts.set_index("ID")["Gene.name"]
    M = counts.drop(columns="Gene.name").set_index("ID")[samples]
    M = M[(M >= 10).sum(axis=1) >= min(len(YOUNG), len(OLD))]     # >=10 counts in >=7 samples
    meta = pd.DataFrame({"group": np.where(group == 1, "Old", "Young"),
                         "cohort": np.where(cohort == 1, "P21", "P16")}, index=samples)
    dds = DeseqDataSet(counts=M.T.astype(int), metadata=meta, design="~cohort + group", quiet=True)
    dds.deseq2()
    res = DeseqStats(dds, contrast=["group", "Old", "Young"], quiet=True)
    res.summary()
    de = res.results_df.dropna(subset=["stat"]).copy()
    de["symbol"] = symbol.loc[de.index]
    de.to_csv("DESeq2_liver_OldVeh_vs_Young.csv")

    # Rank by Wald statistic; mouse -> human symbols by upper-casing; keep largest |stat|
    de["SYMBOL"] = de["symbol"].str.upper()
    rnk = (de.groupby("SYMBOL")["stat"].apply(lambda s: s.loc[s.abs().idxmax()])
             .sort_values(ascending=False))
    rnk.to_csv("liver_OldVeh_vs_Young.rnk", sep="\t", header=False)

    GS = "HALLMARK_INFLAMMATORY_RESPONSE"
    pre = gp.prerank(rnk=rnk, gene_sets={GS: gp.read_gmt(HALLMARK_GMT)[GS]},
                     permutation_num=3000, min_size=15, max_size=500, seed=7,
                     outdir=None, threads=1, verbose=False)
    row = pre.res2d.iloc[0]
    nes, pval = float(row["NES"]), float(row["NOM p-val"])
    print(f"{GS}: NES={nes:.2f}, nominal p={pval}")

    # Fig. 6b: enrichment plot
    d = pre.results[GS]
    RES, hits, n = np.asarray(d["RES"]), np.asarray(d["hits"]), len(rnk)
    fig = plt.figure(figsize=(2.3, 2.6))
    g = fig.add_gridspec(3, 1, height_ratios=[3.2, 1.0, 0.25], hspace=0)
    a = fig.add_subplot(g[0])
    a.plot(np.arange(n), RES, color="#2e7d32", lw=1.2); a.axhline(0, color="#888", lw=0.6)
    a.set_xlim(0, n); a.set_xticks([]); a.set_ylabel("Enrichment score")
    a.spines[["top", "right"]].set_visible(False)
    a.set_title("HALLMARK\ninflammatory response", fontsize=8, loc="left")
    ptxt = f"p<{1/3000:.4f}" if pval == 0 else f"p={pval:.4f}"
    a.text(0.04, 0.06, f"NES={nes:.2f}\n{ptxt}", transform=a.transAxes, fontsize=7)
    b = fig.add_subplot(g[1]); b.vlines(hits, 0, 1, color="k", lw=0.5)
    b.set_xlim(0, n); b.set_xticks([]); b.set_yticks([])
    c = fig.add_subplot(g[2])
    c.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", extent=[0, n, 0, 1],
             cmap=LinearSegmentedColormap.from_list("rb2", ["#d6604d", "#f7f7f7", "#4393c3"]))
    c.set_xticks([]); c.set_yticks([])
    c.text(0, -0.4, "Old", ha="left", va="top", fontsize=7, transform=c.get_xaxis_transform())
    c.text(n, -0.4, "Young", ha="right", va="top", fontsize=7, transform=c.get_xaxis_transform())
    fig.savefig("Fig6b_GSEA_HALLMARK_Inflammatory.svg", bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    fig4a_volcano()
    for name, cfg in HEATMAPS.items():
        zscore_heatmap(name, **cfg)
    fig6_aging()