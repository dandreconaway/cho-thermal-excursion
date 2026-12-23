"""
Generate Figure 1, the pipeline workflow diagram.

This file is deliberately regenerated as the LAST step of the project, after
analysis.py is final, and every box below names a function that exists in
code/analysis.py. An earlier version of this project shipped a diagram that
described a pipeline the code no longer implemented; building the figure from
the finished code is the fix.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

INK, ACCENT, DECISION = "#1f2933", "#2f5d7c", "#9c6b2f"
FILL, ACCENT_FILL, DEC_FILL = "#f4f6f8", "#e3ecf3", "#f7eddc"

stages = [
    ("1. Retrieval and assembly  [load_data.py]", [
        "GEO GSE199531 raw gene counts, 20,824 x 16",
        "latin-1 decode; strip stray header whitespace",
        "parse temperature, duration, cumulative dose from labels"]),
    ("2. Preprocessing and QC  [filter_counts, vst, qc, pca, detect_outliers]", [
        "expression filter: >=10 counts in >= smallest group (n=4)",
        "median-of-ratios size factors; log2 variance stabilisation",
        "library depth, PCA, sample-sample Spearman heatmap",
        "replicate-coherence outlier screen (robust z)"]),
    ("3. Differential expression  [run_deseq, hsp_positive_control]", [
        "PyDESeq2 negative binomial GLM, one fit over all 16 libraries",
        "each heated condition contrasted against 37 C control",
        "Wald test, Benjamini-Hochberg, |log2FC| > 1 and q < 0.05",
        "heat shock gene set as pipeline positive control"]),
    ("4. Peak temperature vs cumulative dose  [peak_vs_dose, ora]", [
        "response size against dose (3, 18, 5.5 degree-hours)",
        "direct contrast 42.5 C/1 h vs 40 C/6 h",
        "cross-condition Spearman of fold changes",
        "hypergeometric over-representation, 12 curated sets"]),
    ("5. Severity classification  [loocv_classify]", [
        "L2 logistic regression, four-way and pairwise",
        "leave-one-out CV, ANOVA feature ranking inside each fold",
        "accuracy, macro F1, confusion matrix",
        "1,000-iteration permuted-label null"]),
]

decisions = [
    (1, "QC gate:\ndo replicates cohere,\nand is any library\nan outlier?"),
    (2, "Validity gate:\nare heat shock genes\ninduced at all?"),
    (3, "Hypothesis gate:\npeak temperature\nor cumulative dose?"),
]

fig, ax = plt.subplots(figsize=(13.2, 9.6), dpi=200)
ax.set_xlim(0, 10); ax.set_ylim(-0.9, 10); ax.axis("off")

box_w, box_x, top, gap = 6.0, 0.3, 9.45, 0.26
heights, centers = [], []
y = top
for i, (title, bullets) in enumerate(stages):
    h = 0.52 + 0.30 * len(bullets)
    heights.append(h)
    ax.add_patch(FancyBboxPatch((box_x, y - h), box_w, h,
                                boxstyle="round,pad=0.02,rounding_size=0.12",
                                linewidth=1.4, edgecolor=ACCENT,
                                facecolor=ACCENT_FILL if i % 2 == 0 else FILL))
    ax.text(box_x + 0.2, y - 0.32, title, fontsize=10.4, fontweight="bold", color=INK, va="center")
    for j, b in enumerate(bullets):
        ax.text(box_x + 0.38, y - 0.64 - 0.30 * j, "\u2022 " + b, fontsize=9.1, color=INK, va="center")
    centers.append(y - h / 2)
    y -= h + gap

y = top
for i in range(len(stages) - 1):
    yb = y - heights[i]
    ax.add_patch(FancyArrowPatch((box_x + box_w / 2, yb), (box_x + box_w / 2, yb - gap + 0.02),
                                 arrowstyle="-|>", mutation_scale=16, linewidth=1.5, color=ACCENT))
    y = yb - gap

for idx, text in decisions:
    cy = centers[idx]
    dx, dw, dh = 6.75, 3.0, 1.35
    ax.add_patch(FancyBboxPatch((dx, cy - dh / 2), dw, dh,
                                boxstyle="round,pad=0.02,rounding_size=0.12",
                                linewidth=1.4, edgecolor=DECISION, facecolor=DEC_FILL,
                                linestyle="--"))
    ax.text(dx + dw / 2, cy, text, fontsize=9.3, color=INK, ha="center", va="center")
    ax.add_patch(FancyArrowPatch((box_x + box_w, cy), (dx, cy), arrowstyle="-|>",
                                 mutation_scale=14, linewidth=1.3, color=DECISION))

ax.text(box_x, 9.82, "Figure 1. Analysis pipeline, CHO-K1 thermal excursion transcriptomics",
        fontsize=12.4, fontweight="bold", color=INK, va="center")
ax.text(box_x + 0.05, -0.62,
        "Outputs: 10 tables and 7 figures in results/, every reported statistic in results/summary.json.\n"
        "Environment pinned in environment.yml and requirements.txt; containerised in Dockerfile; seeds fixed.",
        fontsize=9.1, color=ACCENT, va="center")

plt.tight_layout()
plt.savefig(OUT / "figure1_workflow.png", bbox_inches="tight", facecolor="white")
print("wrote", OUT / "figure1_workflow.png")
