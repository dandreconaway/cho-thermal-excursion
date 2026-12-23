# Part 2: Dataset Selection

## Q3. Data source

The dataset is GEO series **GSE199531**, "Distinct cellular tools of mild hyperthermia-induced acquired stress tolerance in Chinese Hamster Ovary cells" (PMID 35625909), organism *Cricetulus griseus*, cell line CHO (ATCC CCL-61).

The deposit includes a submitter-generated raw gene counts matrix of 20,824 gene models by 16 libraries, integers throughout, with library totals between 10.5 and 14.7 million reads. The design is four biological replicates of each of four conditions: an unheated 37 °C control, 40 °C for one hour, 40 °C for six hours, and 42.5 °C for one hour. Sample labels encode temperature and duration, from which the cumulative thermal dose above 37 °C is derived as 0, 3.0, 18.0 and 5.5 degree-hours respectively.

Two practical notes on the file, both handled in `load_data.py`. It is latin-1 encoded rather than UTF-8 because the column headers contain a degree sign, and several headers carry stray leading or trailing whitespace that produces phantom groups if parsed naively.

## Q4. Dataset justification

**The design answers the question and nothing else would.** Separating peak temperature from cumulative dose requires two exposures that rank in opposite orders on the two quantities. This series supplies exactly that pair: 40 °C for six hours is the larger accumulated dose at the lower peak, 42.5 °C for one hour the reverse. A conventional dose-response series, where temperature and duration rise together, cannot distinguish the models at all. The third heated arm, 40 °C for one hour, anchors the low end of both scales and makes the comparison interpretable.

**Raw counts, not a summary table.** The deposit is an integer count matrix with per-replicate values, which is what a negative binomial model such as DESeq2 requires and what makes sample-level quality control possible at all. Principal components, sample-correlation clustering and outlier detection all operate on individual libraries, and none of them can be computed from group-level summaries. This mattered concretely: the quality control stage flagged a control library that a summary-level deposit would have hidden.

**Four replicates per group.** Four is above the three-replicate floor at which dispersion estimation becomes unstable, and with 16 libraries dispersion is fitted across the whole design rather than from eight samples per comparison. It also makes leave-one-out cross-validation of a four-class problem meaningful rather than decorative.

**A built-in positive control.** Heat shock gene induction is the most reliably reproduced result in stress biology. A heat experiment that fails to induce chaperones indicates a broken pipeline, not novel biology, so the analysis can be validated against an expectation external to the dataset before any claim is made. Few questions come with a control that strong.

The limitations are stated here rather than deferred. One cell line, one harvest per condition and no recovery timepoint, so this is the acute response only. Productivity is not measured, so the manufacturing relevance argued in Part 1 is mechanistic inference. Duration is tested only at 40 °C, so the dose model is refuted at that temperature and not in general. And *Cricetulus griseus* annotation is incomplete, limiting pathway analysis to well-characterised genes.
