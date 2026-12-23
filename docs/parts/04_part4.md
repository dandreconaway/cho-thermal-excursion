# Part 4: Results & Visualization

## Q7. Quality control

Of 20,824 deposited gene models, 10,586 passed the expression filter. Library depth ranged from 10.5 to 14.7 million reads with no condition systematically shallower (Figure 2A). Replicate coherence was high: median pairwise Spearman 0.991 across all 16 libraries, and 0.997 within conditions.

Principal components separated the conditions along PC1 (45.7 percent of variance), PC2 adding 13.1 percent (Figure 2B). The 42.5 °C samples sit far from everything else on PC1, the six-hour samples displace on PC2, the one-hour samples sit by the controls. The structure follows the experiment, not the batch.

**The outlier screen flagged one library.** Ctrl_D1 has a median within-group correlation of 0.975 against roughly 0.997 for every other sample, a robust z of **-50.5**; nothing else falls below -3. It is the isolated point atop the PCA and the dark band in the heatmap (Figure 2C). Refitting differential expression without it changed nothing qualitative: counts moved from 11, 59 and 241 to 10, 68 and 269, ordering intact, power slightly higher as expected. It was retained in the primary analysis with the refit reported as a sensitivity check.

![**Figure 2.** Quality control. (A) Sequencing depth per library, coloured by condition. (B) PCA on the 1,000 most variable genes. (C) Sample-sample Spearman correlation. Ctrl_D1 is the isolated point in B and the dark band in C.](results/figures/figure2_qc.png){width=100%}

## Q8. Results

**The positive control passes.** Heat shock induction is present in all three heated conditions and scales with peak temperature (Figure 3, Table 1). Against a genome-wide median fold change of essentially zero, the heat shock set shifts by +0.23, +0.50 and +0.64 log2 units, the strongest single induction reaching +3.75 at 42.5 °C. Dnajb1, Hsph1, Bag3 and Hspb1 lead. The pipeline recovers the expected biology, so its negative findings can be taken seriously.

![**Figure 3.** Heat shock positive control. (A) Expression of the leading heat shock genes relative to the control mean, samples ordered by severity. (B) Median log2 fold change of the heat shock set, with the number of members reaching significance.](results/figures/figure3_hsp.png){width=100%}

Table: **Table 1.** Heat shock positive control by condition.

| condition | HSPs tested | significant | median log2FC (HSP) | median log2FC (all genes) | max log2FC |
|---|---|---|---|---|---|
| 40C_1h | 18 | 2 | 0.228 | -0.003 | 1.575 |
| 40C_6h | 18 | 3 | 0.503 | 0.001 | 1.241 |
| 42.5C_1h | 18 | 5 | 0.642 | -0.005 | 3.745 |

![**Figure 4.** Differential expression in each heated condition against the 37 °C control. Dashed lines mark q = 0.05 and absolute log2 fold change of 1.](results/figures/figure4_volcano.png){width=100%}

**The response is strongly graded, and not by dose.** Figure 4 plots each contrast against the 37 °C control, and Table 2 and Figure 5 give the central result: the three heated conditions yield 11, 59 and 241 differentially expressed genes respectively, with median absolute fold changes of 1.21, 1.33 and 1.39 among significant genes.

Table: **Table 2.** Response magnitude against both candidate drivers. Dose is degree-hours above 37 °C; the final column is the median absolute log2 fold change among significant genes.

| condition | peak C | hours | dose C·h | DE genes | up | down | med. abs log2FC |
|---|---|---|---|---|---|---|---|
| 40C_1h | 40.0 | 1.0 | 3.0 | 11 | 10 | 1 | 1.214 |
| 40C_6h | 40.0 | 6.0 | 18.0 | 59 | 35 | 24 | 1.327 |
| 42.5C_1h | 42.5 | 1.0 | 5.5 | 241 | 129 | 112 | 1.388 |

![**Figure 5.** Peak temperature versus cumulative dose. (A) Differentially expressed genes by condition. (B) Response against cumulative thermal dose: the ranking inverts. (C) Response against peak temperature: the ranking holds, with duration separating the two 40 °C arms.](results/figures/figure5_peak_vs_dose.png){width=100%}

Ten supporting CSV tables are in the repository.

## Q9. Statistical significance

**Peak temperature wins decisively.** The 42.5 °C one-hour exposure delivers 5.5 degree-hours and produces 241 differentially expressed genes; the 40 °C six-hour exposure delivers 18.0 degree-hours, over three times as much, and produces 59. Ranked by cumulative dose the response inverts, the largest dose giving the second smallest response; ranked by peak temperature it never inverts, both 40 °C arms falling below the 42.5 °C arm (Figure 5B, 5C). Duration still matters at a fixed peak, separating the two 40 °C arms at 11 and 59 genes, but it is much the smaller effect.

The two exposures are not merely different in amplitude but different states: contrasted head to head in the same model, **246 genes** separate them. Cross-condition correlation agrees. The two exposures sharing a temperature correlate at Spearman 0.617, while the two differing in temperature correlate at 0.331, the weakest pairing. Duration changes amplitude; temperature changes which program runs.

**Enrichment is specific, not a generic stress smear.** Heat shock and chaperones is the only set significant in all three conditions, at adjusted p of 0.0018, 0.0011 and 0.0004 as severity rises. Regulation of apoptosis becomes significant **only** at 42.5 °C (3 of 16 genes, adjusted p = 0.028). No other set reaches significance anywhere, including the unfolded protein response, oxidative stress and lipid metabolism (Figure 6).

![**Figure 6.** Pathway over-representation by condition against all twelve curated sets, ordered by significance. The dashed line marks q = 0.05. Only heat shock, in every condition, and apoptosis, at 42.5 °C alone, cross it.](results/figures/figure6_enrichment.png){width=90%}

**Severity is recoverable from expression.** Four-way leave-one-out classification reaches 0.875 accuracy and 0.875 macro F1 against a permuted-label null averaging 0.160 (p = 0.001, 1,000 permutations). Both errors are control against 40 °C for one hour, in both directions; the six-hour and 42.5 °C groups classify perfectly (Figure 7A). Separating 42.5 °C for one hour from 40 °C for six hours is 8 of 8 correct against a null of 0.361 (p = 0.027). The errors locate the detection floor: one hour at 40 °C leaves a trace too faint to distinguish from an unstressed culture.

![**Figure 7.** Severity classification. (A) Four-way leave-one-out confusion matrix. (B) Observed accuracy against the permuted-label null for both tasks.](results/figures/figure7_classifier.png){width=100%}
