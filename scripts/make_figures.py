"""Redraw the volcano plot and the gene-family plot from the saved DESeq2 tables.

Both use the UNSHRUNK log2 fold change (the estimate the Wald test is based on).
apeglm shrinkage pulls noisy genes towards 0, which is right for ranking but hides
family-level shifts when n = 8 per group.

Run from the repository root:  python scripts/make_figures.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
TABLES, FIGS = ROOT / "results" / "tables", ROOT / "figures"

UP, DOWN, NS, INK, GREY = "#c4501c", "#1f63b5", "#c9c8c3", "#111111", "#6B6B6B"
FAMILY_ORDER = ["Heat shock proteins", "Chitin-related", "DNA replication",
                "Superoxide dismutase", "Catalase", "Peroxiredoxin",
                "Glutathione S-transferase", "Glutathione peroxidase"]
PAPER = {"Heat shock proteins": "up", "Chitin-related": "up", "DNA replication": "down"}
LABEL_GENES = {"LOC663240": "l(2)efl (small Hsp)", "LOC662134": "Hsp23",
               "hsp68a": "Hsp68a", "hsp68b": "Hsp68b"}


def volcano(res, fam, path, figsize=(7.2, 4.4)):
    v = res.dropna(subset=["padj"]).copy()
    v["nlp"] = -np.log10(v["padj"].clip(lower=1e-300))
    sig = v["padj"] < 0.05
    up, dn = sig & (v["log2FC"] > 0), sig & (v["log2FC"] < 0)
    fig, ax = plt.subplots(figsize=figsize)
    ax.scatter(v.loc[~sig, "log2FC"], v.loc[~sig, "nlp"], s=4, color=NS, lw=0, rasterized=True)
    ax.scatter(v.loc[up, "log2FC"], v.loc[up, "nlp"], s=12, color=UP, lw=0, marker="o")
    ax.scatter(v.loc[dn, "log2FC"], v.loc[dn, "nlp"], s=12, color=DOWN, lw=0, marker="s")
    hsp = v[v["gene"].isin(fam.loc[fam["family"] == "Heat shock proteins", "gene"])]
    ax.scatter(hsp["log2FC"], hsp["nlp"], s=34, facecolor="none", edgecolor=INK, lw=0.9, zorder=4)
    ax.axhline(-np.log10(0.05), color=GREY, lw=0.7, ls="--")
    # label positions in data coordinates, placed in empty space (checked by eye on the saved figure)
    spots = {"LOC663240": (1.85, 4.15), "LOC662134": (1.85, 3.2), "hsp68b": (2.35, 1.15), "hsp68a": (2.35, 0.85)}
    for g, lab in LABEL_GENES.items():
        r = v[v["gene"] == g]
        if len(r):
            r = r.iloc[0]
            ax.annotate(lab, (r["log2FC"], r["nlp"]), xytext=spots[g], textcoords="data", va="center",
                        ha="right" if spots[g][0] < r["log2FC"] else "left", color=INK,
                        arrowprops=dict(arrowstyle="-", color=GREY, lw=0.6, shrinkA=2, shrinkB=4))
    ax.text(0.99, -np.log10(0.05), "FDR 0.05", transform=ax.get_yaxis_transform(), ha="right", va="bottom", color=GREY)
    ax.set_xlabel("log2 fold change, Hot vs Control (unshrunk)")
    ax.set_ylabel("−log10 adjusted p")
    ax.set_title(f"{int(up.sum())} genes higher and {int(dn.sum())} lower in Hot (8 vs 8 beetles)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=UP, label=f"higher in Hot (n={int(up.sum())})"),
                       Line2D([], [], marker="s", ls="", color=DOWN, label=f"lower in Hot (n={int(dn.sum())})"),
                       Line2D([], [], marker="o", ls="", color=NS, label="not significant"),
                       Line2D([], [], marker="o", ls="", mfc="none", mec=INK, label="heat shock protein genes")],
              loc="upper left")
    ax.margins(0.04)
    fig.savefig(path)
    return fig


def families(fam, path, figsize=(6.1, 4.2), seed=42):
    rng = np.random.default_rng(seed)
    fams = [f for f in FAMILY_ORDER if (fam["family"] == f).any()]
    fig, ax = plt.subplots(figsize=figsize)
    for i, f in enumerate(fams):
        sub = fam[fam["family"] == f]
        x = sub["log2FC"].to_numpy()
        y = i + rng.uniform(-0.17, 0.17, len(x))
        sigp = (sub["padj"] < 0.05).to_numpy()
        ax.scatter(x[~sigp], y[~sigp], s=14, color=GREY, alpha=0.7, lw=0, zorder=3)
        ax.scatter(x[sigp], y[sigp], s=22, color=INK, lw=0, zorder=4)
        med = np.median(x)
        ax.plot([med, med], [i - 0.32, i + 0.32], color=UP if med > 0 else DOWN, lw=2.4, zorder=5)
        if f in PAPER:
            ax.text(1.01, i, f"paper: {PAPER[f]}", transform=ax.get_yaxis_transform(), va="center", color=GREY)
    ax.axvline(0, color=INK, lw=0.7)
    ax.set_yticks(range(len(fams)))
    ax.set_yticklabels([f"{f} (n={(fam['family'] == f).sum()})" for f in fams])
    ax.invert_yaxis()
    ax.set_xlabel("log2 fold change, Hot vs Control (unshrunk); bar = family median")
    ax.set_title("Hsp and chitin genes shift up, DNA-replication genes down; antioxidants do not")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=INK, label="gene, FDR < 0.05"),
                       Line2D([], [], marker="o", ls="", color=GREY, label="gene, not significant")],
              loc="lower right")
    ax.margins(x=0.04)
    fig.savefig(path)
    return fig


def load():
    res = pd.read_csv(TABLES / "deseq2_hot_vs_control_all.csv")
    fam = pd.read_csv(TABLES / "family_members.csv")
    return res, fam


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left",
                         "savefig.dpi": 300, "savefig.bbox": "tight"})
    res, fam = load()
    FIGS.mkdir(exist_ok=True)
    volcano(res, fam, FIGS / "volcano.png")
    families(fam, FIGS / "gene_families.png")
    print("wrote", FIGS / "volcano.png", "and", FIGS / "gene_families.png")
