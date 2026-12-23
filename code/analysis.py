"""
analysis.py
-----------
CHO-K1 thermal excursion transcriptomics: is the heat-stress response set by
peak temperature or by cumulative thermal dose?

The design crosses dose with duration, and the two conditions of interest make
opposite predictions:

    40.0 C for 6 h  = 18.0 degree-hours above 37 C, peak 40.0 C
    42.5 C for 1 h  =  5.5 degree-hours above 37 C, peak 42.5 C

A cumulative-dose model predicts the larger response in 40C_6h. A peak-
temperature model predicts it in 42.5C_1h. Stage 4 tests this directly.

Stages
  1. Load counts and metadata
  2. Filter, normalise, variance-stabilise, and run sample-level QC
  3. Differential expression with PyDESeq2: each heated condition vs control
  4. Peak temperature vs cumulative dose, and pathway over-representation
  5. Excursion-severity classifier, leave-one-out, with a permutation null

Every statistic quoted in the report is written to results/summary.json.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score, roc_auc_score
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from load_data import CONDITION_ORDER, build_metadata, load_counts
from genesets import ora

warnings.filterwarnings("ignore")
RNG = np.random.default_rng(42)

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGS, TABLES = RESULTS / "figures", RESULTS / "tables"
for d in (FIGS, TABLES):
    d.mkdir(parents=True, exist_ok=True)

PADJ_CUT = 0.05
LFC_CUT = 1.0
MIN_COUNT = 10

sns.set_theme(style="whitegrid", context="notebook")
PALETTE = {"control": "#55606b", "40C_1h": "#8ab0c4", "40C_6h": "#2f5d7c", "42.5C_1h": "#c1663a"}


# ---------------------------------------------------------------- stage 2
def filter_counts(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Keep genes with at least MIN_COUNT in at least as many samples as the
    smallest group. Filtering below the group size would retain genes that are
    detectable in one condition only by chance and destabilise dispersion."""
    min_samples = int(meta.groupby("condition", observed=True).size().min())
    keep = (counts >= MIN_COUNT).sum(axis=1) >= min_samples
    return counts.loc[keep]


def size_factors(counts: pd.DataFrame) -> pd.Series:
    """Median-of-ratios size factors, the DESeq2 normalisation."""
    logc = np.log(counts.replace(0, np.nan))
    ref = logc.mean(axis=1)
    return np.exp((logc.sub(ref, axis=0)).median(axis=0, skipna=True)).fillna(1.0)


def vst(counts: pd.DataFrame) -> pd.DataFrame:
    """Size-factor normalise then log2, for clustering and visualisation."""
    return np.log2(counts.div(size_factors(counts), axis=1) + 1)


def qc(counts_raw, counts_filt, vsd, meta):
    sf = size_factors(counts_filt)
    tbl = pd.DataFrame({
        "library_total_M": (counts_raw.sum() / 1e6).round(2),
        "genes_detected": (counts_raw > 0).sum(),
        "genes_after_filter": int(counts_filt.shape[0]),
        "size_factor": sf.round(3),
        "frac_top100_genes": counts_raw.apply(
            lambda c: c.nlargest(100).sum() / c.sum(), axis=0).round(4),
    }).join(meta[["condition", "temperature_C", "hours", "dose_degC_hours"]])
    tbl.to_csv(TABLES / "table1_qc_metrics.csv")

    corr = vsd.corr(method="spearman")
    off = corr.values[np.triu_indices_from(corr, 1)]
    within = []
    for cond in meta["condition"].cat.categories:
        s = meta.index[meta["condition"] == cond]
        sub = corr.loc[s, s].values
        within.extend(sub[np.triu_indices_from(sub, 1)])
    return tbl, corr, {
        "median_pairwise_spearman": round(float(np.median(off)), 4),
        "min_pairwise_spearman": round(float(off.min()), 4),
        "median_within_group_spearman": round(float(np.median(within)), 4),
        "genes_before_filter": int(counts_raw.shape[0]),
        "genes_after_filter": int(counts_filt.shape[0]),
    }


def pca(vsd: pd.DataFrame, n_top=1000):
    top = vsd.var(axis=1).nlargest(min(n_top, vsd.shape[0])).index
    X = vsd.loc[top].T
    Xc = X - X.mean(axis=0)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    var_exp = (S ** 2 / np.sum(S ** 2)) * 100
    return pd.DataFrame(U[:, :3] * S[:3], index=X.index,
                        columns=["PC1", "PC2", "PC3"]), var_exp[:3]


def plot_qc(qc_tbl, corr, pcs, var_exp, meta, fname="figure2_qc.png"):
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5), dpi=200)

    ax = axes[0]
    colors = [PALETTE[c] for c in meta.loc[qc_tbl.index, "condition"]]
    ax.bar(range(len(qc_tbl)), qc_tbl["library_total_M"], color=colors)
    ax.set_xticks(range(len(qc_tbl)))
    ax.set_xticklabels(qc_tbl.index, rotation=90, fontsize=6.5)
    ax.set_ylabel("library total (millions of reads)")
    ax.set_title("A. Sequencing depth", loc="left", fontsize=11, fontweight="bold")

    ax = axes[1]
    for cond in meta["condition"].cat.categories:
        m = meta["condition"] == cond
        ax.scatter(pcs.loc[m, "PC1"], pcs.loc[m, "PC2"], s=95, color=PALETTE[cond],
                   edgecolor="white", linewidth=1.2, label=cond)
    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}%)")
    ax.set_title("B. PCA, top 1000 variable genes", loc="left", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.5, title="condition", title_fontsize=7.5)

    ax = axes[2]
    sns.heatmap(corr, cmap="mako", ax=ax, square=True,
                cbar_kws={"label": "Spearman rho", "shrink": 0.8},
                xticklabels=True, yticklabels=True)
    ax.tick_params(labelsize=5.5)
    ax.set_title("C. Sample-sample correlation", loc="left", fontsize=11, fontweight="bold")

    plt.tight_layout()
    plt.savefig(FIGS / fname, bbox_inches="tight", facecolor="white")
    plt.close()


# ---------------------------------------------------------------- stage 3
def run_deseq(counts: pd.DataFrame, meta: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """One DESeq2 fit over all 16 samples, then each heated condition contrasted
    against the 37 C control.

    Fitting once across the whole design, rather than a separate model per pair,
    lets dispersion be estimated from all 16 libraries. With four replicates per
    group that matters: per-pair fits would use eight samples each and give
    noisier dispersion estimates.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    md = meta[["condition"]].copy()
    md["condition"] = md["condition"].astype(str)
    dds = DeseqDataSet(counts=counts.T, metadata=md, design="~condition",
                       refit_cooks=True, quiet=True)
    dds.deseq2()

    out = {}
    for cond in CONDITION_ORDER[1:]:
        res = DeseqStats(dds, contrast=["condition", cond, "control"], quiet=True)
        res.summary()
        df = res.results_df.copy()
        df.index.name = "gene_id"
        out[cond] = df
    return out, dds


def annotate(df: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    return df.join(ann[["symbol", "name"]], how="left")


def call_sig(df: pd.DataFrame) -> pd.Series:
    return (df["padj"] < PADJ_CUT) & (df["log2FoldChange"].abs() > LFC_CUT)


def plot_volcanoes(results: dict, fname="figure4_volcano.png"):
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.6), dpi=200, sharey=True)
    for ax, cond in zip(axes, CONDITION_ORDER[1:]):
        d = results[cond].dropna(subset=["padj", "log2FoldChange"]).copy()
        d["nl10"] = -np.log10(d["padj"].clip(lower=1e-300))
        sig = call_sig(d)
        up, dn = sig & (d["log2FoldChange"] > 0), sig & (d["log2FoldChange"] < 0)
        ax.scatter(d.loc[~sig, "log2FoldChange"], d.loc[~sig, "nl10"], s=4,
                   color="#c3cbd3", alpha=0.5, linewidths=0)
        ax.scatter(d.loc[up, "log2FoldChange"], d.loc[up, "nl10"], s=7,
                   color="#c1663a", linewidths=0, label=f"up (n={int(up.sum()):,})")
        ax.scatter(d.loc[dn, "log2FoldChange"], d.loc[dn, "nl10"], s=7,
                   color="#2f5d7c", linewidths=0, label=f"down (n={int(dn.sum()):,})")
        ax.axhline(-np.log10(PADJ_CUT), ls="--", lw=0.8, color="#55606b")
        for v in (-LFC_CUT, LFC_CUT):
            ax.axvline(v, ls="--", lw=0.8, color="#55606b")
        ax.set_xlabel("log2 fold change vs 37 C control")
        ax.set_title(f"{cond} vs control", loc="left", fontsize=11, fontweight="bold")
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_ylabel("-log10 adjusted p")
    plt.tight_layout()
    plt.savefig(FIGS / fname, bbox_inches="tight", facecolor="white")
    plt.close()


def hsp_positive_control(results, ann, vsd, meta, fname="figure3_hsp.png"):
    """The pipeline's own sanity check.

    A heat experiment that does not induce heat shock genes indicates a broken
    pipeline, not interesting biology. This panel is therefore reported before
    any novel claim.
    """
    from genesets import GENE_SETS
    hsps = {g.upper() for g in GENE_SETS["Heat shock response and chaperones"]}
    sym = ann["symbol"].dropna().astype(str).str.upper()
    hsp_ids = sym[sym.isin(hsps)].index

    rows = []
    for cond in CONDITION_ORDER[1:]:
        d = results[cond]
        ids = [i for i in hsp_ids if i in d.index]
        rows.append({"condition": cond,
                     "n_hsp_tested": len(ids),
                     "n_hsp_significant": int(call_sig(d.loc[ids]).sum()),
                     "median_lfc_hsp": round(float(d.loc[ids, "log2FoldChange"].median()), 3),
                     "median_lfc_all": round(float(d["log2FoldChange"].median()), 3),
                     "max_lfc_hsp": round(float(d.loc[ids, "log2FoldChange"].max()), 3)})
    summary = pd.DataFrame(rows)
    summary.to_csv(TABLES / "table2_hsp_positive_control.csv", index=False)

    present = [i for i in hsp_ids if i in vsd.index]
    top = (results["42.5C_1h"].loc[present, "log2FoldChange"]
           .sort_values(ascending=False).head(14).index)
    mat = vsd.loc[top]
    mat = mat.sub(mat.loc[:, meta.index[meta["condition"] == "control"]].mean(axis=1), axis=0)
    labels = [str(ann.loc[i, "symbol"]) for i in top]
    order = [s for c in CONDITION_ORDER for s in meta.index[meta["condition"] == c]]

    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.0), dpi=200,
                             gridspec_kw={"width_ratios": [1.45, 1]})
    sns.heatmap(mat.loc[:, order], cmap="RdBu_r", center=0, ax=axes[0],
                yticklabels=labels, xticklabels=order,
                cbar_kws={"label": "log2 vs control mean", "shrink": 0.8})
    axes[0].set_ylabel("heat shock gene")
    axes[0].set_xlabel("")
    axes[0].tick_params(labelsize=6.5)
    axes[0].set_title("A. Heat shock genes, expression relative to control",
                      loc="left", fontsize=11, fontweight="bold")

    ax = axes[1]
    x = np.arange(len(summary))
    ax.bar(x, summary["median_lfc_hsp"], 0.55,
           color=[PALETTE[c] for c in summary["condition"]])
    ax.axhline(0, lw=0.8, color="#55606b")
    for i, (v, n) in enumerate(zip(summary["median_lfc_hsp"], summary["n_hsp_significant"])):
        ax.text(i, v, f"{v:+.2f}\n({n} sig.)", ha="center",
                va="bottom" if v >= 0 else "top", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(summary["condition"])
    ax.set_ylabel("median log2 fold change, heat shock set")
    ax.set_title("B. Heat shock induction by condition", loc="left",
                 fontsize=11, fontweight="bold")
    plt.tight_layout()
    plt.savefig(FIGS / fname, bbox_inches="tight", facecolor="white")
    plt.close()
    return summary


# ---------------------------------------------------------------- stage 4
def peak_vs_dose(results, dds, counts, meta, ann):
    """Does the response scale with cumulative thermal dose or with peak temperature?

    40C_6h delivers 18.0 degree-hours above 37 C; 42.5C_1h delivers 5.5. If the
    response is driven by accumulated dose, 40C_6h should dominate. If it is
    driven by peak temperature, 42.5C_1h should.
    """
    from pydeseq2.ds import DeseqStats

    rows = []
    for cond in CONDITION_ORDER[1:]:
        d = results[cond].dropna(subset=["padj", "log2FoldChange"])
        sig = call_sig(d)
        rows.append({
            "condition": cond,
            "peak_temp_C": float(meta.loc[meta["condition"] == cond, "temperature_C"].iloc[0]),
            "hours": float(meta.loc[meta["condition"] == cond, "hours"].iloc[0]),
            "cumulative_dose_degC_h": float(meta.loc[meta["condition"] == cond, "dose_degC_hours"].iloc[0]),
            "n_significant": int(sig.sum()),
            "n_up": int((sig & (d["log2FoldChange"] > 0)).sum()),
            "n_down": int((sig & (d["log2FoldChange"] < 0)).sum()),
            "median_abs_lfc_sig": round(float(d.loc[sig, "log2FoldChange"].abs().median()), 3) if sig.any() else np.nan,
            "max_abs_lfc": round(float(d["log2FoldChange"].abs().max()), 3),
        })
    magnitude = pd.DataFrame(rows)
    magnitude.to_csv(TABLES / "table3_response_magnitude.csv", index=False)

    # Direct head-to-head contrast of the two competing exposures.
    res = DeseqStats(dds, contrast=["condition", "42.5C_1h", "40C_6h"], quiet=True)
    res.summary()
    head = res.results_df.copy()
    head.index.name = "gene_id"
    head = annotate(head, ann)
    head.sort_values("padj").to_csv(TABLES / "table4_42p5_vs_40C6h.csv")
    n_head = int(call_sig(head.dropna(subset=["padj", "log2FoldChange"])).sum())

    # Are the heated conditions the same response at different amplitudes, or
    # qualitatively different programs?
    shared = results["40C_6h"].index.intersection(results["42.5C_1h"].index)
    corrs = {}
    for a, b in (("40C_1h", "40C_6h"), ("40C_1h", "42.5C_1h"), ("40C_6h", "42.5C_1h")):
        ia = results[a].loc[shared, "log2FoldChange"]
        ib = results[b].loc[shared, "log2FoldChange"]
        ok = np.isfinite(ia) & np.isfinite(ib)
        r, p = stats.spearmanr(ia[ok], ib[ok])
        corrs[f"{a}_vs_{b}"] = {"spearman_rho": round(float(r), 4), "p": float(p),
                                "n": int(ok.sum())}

    verdict = ("peak temperature" if magnitude.loc[magnitude["condition"] == "42.5C_1h",
                                                   "n_significant"].iloc[0] >
               magnitude.loc[magnitude["condition"] == "40C_6h", "n_significant"].iloc[0]
               else "cumulative dose")
    return {"magnitude": magnitude, "head_to_head": head,
            "n_sig_head_to_head": n_head, "cross_condition_correlation": corrs,
            "verdict": verdict}


def plot_peak_vs_dose(pvd, fname="figure5_peak_vs_dose.png"):
    m = pvd["magnitude"]
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.4), dpi=200)

    ax = axes[0]
    x = np.arange(len(m))
    ax.bar(x - 0.19, m["n_up"], 0.36, color="#c1663a", label="up")
    ax.bar(x + 0.19, m["n_down"], 0.36, color="#2f5d7c", label="down")
    for i, (u, d) in enumerate(zip(m["n_up"], m["n_down"])):
        ax.text(i - 0.19, u, f"{u:,}", ha="center", va="bottom", fontsize=8.5)
        ax.text(i + 0.19, d, f"{d:,}", ha="center", va="bottom", fontsize=8.5)
    ax.set_xticks(x); ax.set_xticklabels(m["condition"])
    ax.set_ylabel("differentially expressed genes")
    ax.set_title("A. Response size by condition", loc="left", fontsize=11, fontweight="bold")
    ax.legend(fontsize=8.5)

    ax = axes[1]
    ax.scatter(m["cumulative_dose_degC_h"], m["n_significant"], s=130,
               color=[PALETTE[c] for c in m["condition"]], edgecolor="white", linewidth=1.3)
    for _, r in m.iterrows():
        ax.annotate(r["condition"], (r["cumulative_dose_degC_h"], r["n_significant"]),
                    textcoords="offset points", xytext=(7, 5), fontsize=8.5)
    ax.set_xlabel("cumulative thermal dose (degree-hours above 37 C)")
    ax.set_ylabel("differentially expressed genes")
    ax.set_title("B. Response vs cumulative dose", loc="left", fontsize=11, fontweight="bold")

    ax = axes[2]
    ax.scatter(m["peak_temp_C"], m["n_significant"], s=130,
               color=[PALETTE[c] for c in m["condition"]], edgecolor="white", linewidth=1.3)
    for _, r in m.iterrows():
        ax.annotate(r["condition"], (r["peak_temp_C"], r["n_significant"]),
                    textcoords="offset points", xytext=(7, 5), fontsize=8.5)
    ax.set_xlabel("peak temperature (C)")
    ax.set_ylabel("differentially expressed genes")
    ax.set_title("C. Response vs peak temperature", loc="left", fontsize=11, fontweight="bold")

    plt.tight_layout()
    plt.savefig(FIGS / fname, bbox_inches="tight", facecolor="white")
    plt.close()


def plot_enrichment(enr_by_cond, n_terms=12, fname="figure6_enrichment.png"):
    frames = []
    for cond, df in enr_by_cond.items():
        if df is None or df.empty:
            continue
        d = df.copy(); d["condition"] = cond
        frames.append(d)
    if not frames:
        return
    allenr = pd.concat(frames)
    allenr.to_csv(TABLES / "table5_enrichment.csv", index=False)
    terms = (allenr.groupby("Term")["Adjusted P-value"].min()
             .sort_values().head(n_terms).index.tolist())[::-1]

    fig, ax = plt.subplots(figsize=(10.2, 0.46 * len(terms) + 1.8), dpi=200)
    for j, cond in enumerate(CONDITION_ORDER[1:]):
        d = allenr[allenr["condition"] == cond].set_index("Term")
        xs, ys, ss = [], [], []
        for i, term in enumerate(terms):
            if term in d.index:
                q = float(d.loc[term, "Adjusted P-value"])
                xs.append(-np.log10(max(q, 1e-300)))
                ys.append(i + (j - 1) * 0.24)
                ss.append(float(d.loc[term, "n_hits_in_set"]) * 9 + 28)
        ax.scatter(xs, ys, s=ss, color=PALETTE[cond], edgecolor="white",
                   linewidth=0.7, label=cond)
    ax.axvline(-np.log10(0.05), ls="--", lw=1.1, color="#9c2f2f")
    ax.set_yticks(range(len(terms)))
    ax.set_yticklabels(terms, fontsize=9)
    ax.set_xlabel("-log10 adjusted p   (dashed line: q = 0.05)")
    ax.set_title("Pathway over-representation by condition\n(point size: genes from the set in the signature)",
                 loc="left", fontsize=11, fontweight="bold")
    ax.legend(fontsize=8.5, title="condition", title_fontsize=8.5)
    plt.tight_layout()
    plt.savefig(FIGS / fname, bbox_inches="tight", facecolor="white")
    plt.close()


# ---------------------------------------------------------------- stage 5
def loocv_classify(vsd, meta, labels: pd.Series, name: str, n_features=50,
                   n_perm=1000, multiclass=False):
    """Leave-one-out classification of excursion state from expression.

    Feature selection runs inside every training fold. Selecting genes on all
    16 samples first and cross-validating afterwards leaks the held-out label
    into feature choice and inflates accuracy; with n=16 that inflation is
    large enough to manufacture a perfect classifier from noise. The
    permutation null re-runs the entire procedure on shuffled labels, so the
    reported score is judged against what this pipeline yields on nothing.
    """
    X = vsd.T.loc[meta.index]
    y = labels.loc[X.index].values

    def cv(yv):
        pred = np.empty(len(yv), dtype=object)
        prob = np.zeros(len(yv))
        for tr, te in LeaveOneOut().split(X):
            Xtr, ytr = X.iloc[tr], yv[tr]
            # rank genes by one-way ANOVA F on the training fold only
            groups = [Xtr.values[ytr == c] for c in np.unique(ytr)]
            with np.errstate(invalid="ignore"):
                F, p = stats.f_oneway(*groups)
            sel = np.argsort(np.nan_to_num(p, nan=1.0))[:n_features]
            pipe = Pipeline([("sc", StandardScaler()),
                             ("clf", LogisticRegression(penalty="l2", C=1.0,
                                                        max_iter=4000))])
            pipe.fit(Xtr.iloc[:, sel], ytr)
            pred[te] = pipe.predict(X.iloc[te, sel])[0]
            if not multiclass:
                prob[te] = pipe.predict_proba(X.iloc[te, sel])[0, 1]
        return pred, prob

    pred, prob = cv(y)
    acc = float(accuracy_score(y, pred))
    f1 = float(f1_score(y, pred, average="macro"))
    cm = confusion_matrix(y, pred, labels=list(pd.unique(y)))
    auc = None
    if not multiclass:
        auc = float(roc_auc_score((y == pd.unique(y)[1]).astype(int)
                                  if set(np.unique(y)) != {0, 1} else y, prob))

    null = []
    for _ in range(n_perm):
        yp = RNG.permutation(y)
        pr, _ = cv(yp)
        null.append(accuracy_score(yp, pr))
    null = np.array(null)
    emp_p = float((np.sum(null >= acc) + 1) / (n_perm + 1))

    return {"task": name, "n_samples": int(len(y)), "classes": list(pd.unique(y)),
            "accuracy": round(acc, 4), "macro_f1": round(f1, 4),
            "roc_auc": round(auc, 4) if auc is not None else None,
            "confusion_matrix": cm.tolist(),
            "permutation_p": emp_p, "null_mean_accuracy": round(float(null.mean()), 4),
            "n_permutations": int(n_perm),
            "predictions": dict(zip(X.index, [str(v) for v in pred]))}


def plot_classifier(res_multi, res_pair, fname="figure7_classifier.png"):
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.7), dpi=200)

    cm = np.array(res_multi["confusion_matrix"])
    classes = res_multi["classes"]
    sns.heatmap(cm, annot=True, fmt="d", cmap="Blues", ax=axes[0], cbar=False,
                xticklabels=classes, yticklabels=classes)
    axes[0].set_xlabel("predicted"); axes[0].set_ylabel("true")
    axes[0].tick_params(labelsize=8)
    axes[0].set_title(f"A. Four-way severity, leave-one-out\n"
                      f"accuracy {res_multi['accuracy']:.2f}, permutation p = {res_multi['permutation_p']:.3f}",
                      loc="left", fontsize=11, fontweight="bold")

    ax = axes[1]
    labels = ["4-way severity", "42.5C/1h vs 40C/6h"]
    accs = [res_multi["accuracy"], res_pair["accuracy"]]
    nulls = [res_multi["null_mean_accuracy"], res_pair["null_mean_accuracy"]]
    x = np.arange(2)
    ax.bar(x - 0.19, accs, 0.36, color="#2f5d7c", label="observed")
    ax.bar(x + 0.19, nulls, 0.36, color="#c3cbd3", label="permuted-label null")
    for i, (a, n) in enumerate(zip(accs, nulls)):
        ax.text(i - 0.19, a, f"{a:.2f}", ha="center", va="bottom", fontsize=9)
        ax.text(i + 0.19, n, f"{n:.2f}", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylim(0, 1.12); ax.set_ylabel("leave-one-out accuracy")
    ax.set_title("B. Observed vs permuted-label null", loc="left",
                 fontsize=11, fontweight="bold")
    ax.legend(fontsize=8.5)
    plt.tight_layout()
    plt.savefig(FIGS / fname, bbox_inches="tight", facecolor="white")
    plt.close()


# ---------------------------------------------------------------- main
def main():
    counts_raw, ann = load_counts()
    meta = build_metadata(counts_raw.columns)
    if (meta["condition"].astype(str) == "unknown").any():
        raise ValueError("A sample could not be assigned a condition; check data/metadata.csv.")
    counts_raw.columns = meta.index
    print(f"loaded {counts_raw.shape[0]} genes x {counts_raw.shape[1]} samples")

    counts = filter_counts(counts_raw, meta)
    vsd = vst(counts)
    qc_tbl, corr, qc_stats = qc(counts_raw, counts, vsd, meta)
    pcs, var_exp = pca(vsd)
    plot_qc(qc_tbl, corr, pcs, var_exp, meta)
    outliers = detect_outliers(vsd, meta)
    flagged = outliers.index[outliers["flagged"]].tolist()
    print("QC:", qc_stats)
    print("outlier screen:\n", outliers.to_string())
    print("flagged:", flagged)

    results, dds = run_deseq(counts, meta)
    results = {k: annotate(v, ann) for k, v in results.items()}
    for cond, df in results.items():
        df.sort_values("padj").to_csv(TABLES / f"table6_de_{cond}.csv")
    plot_volcanoes(results)

    hsp = hsp_positive_control(results, ann, vsd, meta)
    print("\nheat shock positive control:\n", hsp.to_string(index=False))

    pvd = peak_vs_dose(results, dds, counts, meta, ann)
    plot_peak_vs_dose(pvd)
    print("\nresponse magnitude:\n", pvd["magnitude"].to_string(index=False))
    print("verdict:", pvd["verdict"])

    universe = ann.loc[counts.index, "symbol"].dropna().astype(str).tolist()
    enr_by_cond = {}
    for cond in CONDITION_ORDER[1:]:
        d = results[cond]
        hits = d.loc[call_sig(d), "symbol"].dropna().astype(str).tolist()
        enr_by_cond[cond] = ora(hits, universe)
    plot_enrichment(enr_by_cond)

    multi = loocv_classify(vsd, meta, meta["condition"].astype(str),
                           "four-way severity", multiclass=True)
    pair_meta = meta[meta["condition"].isin(["40C_6h", "42.5C_1h"])]
    pair = loocv_classify(vsd[pair_meta.index], pair_meta,
                          pair_meta["condition"].astype(str),
                          "42.5C_1h vs 40C_6h", multiclass=True)
    plot_classifier(multi, pair)
    print("\nclassifier:", {k: multi[k] for k in ("accuracy", "macro_f1", "permutation_p")},
          "| pair:", {k: pair[k] for k in ("accuracy", "permutation_p")})

    sens = (sensitivity_without(flagged[0], counts_raw, meta, ann)
            if flagged else None)
    if sens is not None:
        print(f"\nsensitivity, {flagged[0]} removed:\n", sens.to_string(index=False))

    summary = {
        "dataset": "GEO GSE199531, CHO-K1 (ATCC CCL-61), raw gene counts",
        "design": {"groups": CONDITION_ORDER, "replicates_per_group": 4,
                   "cumulative_dose_degC_hours": {"40C_1h": 3.0, "40C_6h": 18.0,
                                                  "42.5C_1h": 5.5}},
        "thresholds": {"padj": PADJ_CUT, "abs_log2FC": LFC_CUT, "min_count": MIN_COUNT},
        "qc": qc_stats,
        "pca_variance_explained_pct": [round(float(v), 2) for v in var_exp],
        "qc_table": qc_tbl.reset_index().to_dict("records"),
        "outlier_screen": outliers.reset_index().round(4).to_dict("records"),
        "flagged_outliers": flagged,
        "sensitivity_outlier_removed": (sens.to_dict("records") if sens is not None else []),
        "hsp_positive_control": hsp.to_dict("records"),
        "response_magnitude": pvd["magnitude"].to_dict("records"),
        "n_sig_42p5_vs_40C6h": pvd["n_sig_head_to_head"],
        "cross_condition_correlation": pvd["cross_condition_correlation"],
        "verdict_driver": pvd["verdict"],
        "enrichment": {c: (df.head(8)[["Term", "Overlap", "fold_enrichment",
                                        "Adjusted P-value"]].to_dict("records")
                           if df is not None and not df.empty else [])
                       for c, df in enr_by_cond.items()},
        "classifier_four_way": {k: v for k, v in multi.items() if k != "predictions"},
        "classifier_pairwise": {k: v for k, v in pair.items() if k != "predictions"},
    }
    with open(RESULTS / "summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)
    print("\nwrote results/summary.json")
    return summary




# ------------------------------------------- QC addendum: outlier detection
def detect_outliers(vsd: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Flag samples that correlate poorly with their own replicate group.

    The statistic is each sample's median Spearman correlation to the other
    members of its condition, compared against the distribution of that
    statistic across all samples by a robust z score (median and MAD). This is
    a sample-level diagnostic, and it is only possible because per-replicate
    data exist.
    """
    corr = vsd.corr(method="spearman")
    rows = []
    for s in vsd.columns:
        peers = [p for p in meta.index[meta["condition"] == meta.loc[s, "condition"]] if p != s]
        others = [p for p in vsd.columns if p != s]
        rows.append({"sample": s, "condition": str(meta.loc[s, "condition"]),
                     "median_corr_within_group": float(corr.loc[s, peers].median()),
                     "median_corr_all": float(corr.loc[s, others].median())})
    df = pd.DataFrame(rows).set_index("sample")
    v = df["median_corr_within_group"]
    mad = float(np.median(np.abs(v - v.median()))) or 1e-9
    df["robust_z"] = ((v - v.median()) / (1.4826 * mad)).round(2)
    df["flagged"] = df["robust_z"] < -3
    df.round(4).to_csv(TABLES / "table7_outlier_screen.csv")
    return df


def sensitivity_without(sample: str, counts, meta, ann):
    """Refit the whole differential expression stage with one sample dropped.

    A conclusion that depends on a single library is not a conclusion.
    """
    keep = [s for s in meta.index if s != sample]
    m2 = meta.loc[keep]
    c2 = filter_counts(counts[keep], m2)
    res2, _ = run_deseq(c2, m2)
    rows = []
    for cond in CONDITION_ORDER[1:]:
        d = res2[cond].dropna(subset=["padj", "log2FoldChange"])
        rows.append({"condition": cond, "n_significant": int(call_sig(d).sum())})
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / f"table8_sensitivity_without_{sample}.csv", index=False)
    return out


if __name__ == "__main__":
    main()
