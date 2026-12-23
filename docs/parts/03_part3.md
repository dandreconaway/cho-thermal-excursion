# Part 3: Methods Overview

## Q5. Workflow diagram

![**Figure 1.** Analysis pipeline. Solid boxes are stages, annotated with the functions in `code/analysis.py` that implement them. Dashed boxes are the three gates at which the analysis can fail informatively.](results/figures/figure1_workflow.png){width=100%}

Figure 1 was generated from the finished code, and every box names a function in the repository. The three dashed gates are decision points: whether replicates cohere and any library is an outlier, whether heat shock genes are induced at all, and which model the response follows. A negative answer at any gate is a reportable result.

## Q6. Methodology

**Retrieval and assembly.** `load_data.py` downloads the counts matrix from the GEO FTP mirror, decodes it as latin-1, strips header whitespace, and parses temperature, duration and cumulative dose from sample labels. A label that fails to parse is marked unknown and the pipeline refuses to run, so no sample is silently misassigned.

**Preprocessing.** Genes are kept if they reach at least 10 counts in at least four libraries, the smallest group size; filtering below that would retain genes detectable in one condition by chance and destabilise dispersion. Normalisation uses median-of-ratios size factors, and a log2 variance-stabilising transform is used for clustering and visualisation only, never for the differential test.

**Quality control.** Four diagnostics per library: depth, genes detected, size factor, and the fraction of counts in the top 100 genes. Principal components are computed on the 1,000 most variable genes and a Spearman correlation matrix is clustered. An outlier screen converts each library's median correlation to its own group into a robust z score and flags anything below minus three; where a library is flagged the differential expression stage is refit without it, because a conclusion that depends on one library is not a conclusion.

**Differential expression.** PyDESeq2 fits a single negative binomial generalised linear model across all 16 libraries with condition as the design factor, rather than a separate model per comparison, so dispersion is informed by the full dataset. Each heated condition is then contrasted against the 37 °C control by Wald test with Benjamini-Hochberg adjustment. Significance is fixed in advance at adjusted p below 0.05 and absolute log2 fold change above 1.

**Positive control.** Before any novel claim, the curated heat shock set is evaluated in every contrast: members reaching significance, median fold change, and that figure against the genome-wide median. This validates the pipeline against an external expectation.

**Peak temperature versus cumulative dose.** Response size is tabulated per condition and plotted against both candidate drivers. The two competing exposures are then contrasted directly against each other within the same model, which tests whether they are distinguishable states rather than merely different in magnitude. Cross-condition Spearman correlation of fold-change profiles asks whether the heated conditions represent one program at different amplitudes or qualitatively different programs.

**Enrichment.** Hypergeometric over-representation against twelve curated sets spanning heat shock, the unfolded protein response, oxidative stress, lipid metabolism, cholesterol biosynthesis, apoptosis, cell cycle, translation, protein degradation, autophagy, DNA damage and NF-kB signalling. The background is the filtered gene set, not the whole annotation, so the expression filter cannot masquerade as enrichment. Sets are frozen in `genesets.py` rather than fetched from a web service.

**Classification.** An L2-regularised logistic regression is evaluated by leave-one-out cross-validation on two tasks: four-way severity, and the pairwise discrimination of 42.5 °C for one hour from 40 °C for six hours. Genes are ranked by one-way ANOVA **inside each training fold**; ranking them on all 16 samples first and cross-validating afterwards leaks the held-out label into feature selection and, at this sample size, can manufacture a near-perfect classifier from noise. Performance is reported as accuracy, macro F1 and the confusion matrix, against a 1,000-iteration permuted-label null that re-runs the whole procedure including feature selection.

**Software.** Python 3.13.18 with numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, scikit-learn 1.9.1, PyDESeq2 0.7.0, matplotlib 3.11.2 and seaborn 0.13.2. These are the exact versions that produced every number reported here, pinned in `requirements.txt` and containerised in a `Dockerfile`. Seeds are fixed, and every statistic quoted in Parts 4 and 5 is written to `results/summary.json` by the pipeline.
