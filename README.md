# Peak temperature, not cumulative dose, sets the CHO-K1 thermal excursion response

An end-to-end RNA-seq pipeline applied to GEO series **GSE199531** (PMID 35625909), CHO-K1
(ATCC CCL-61), asking whether the transcriptional response to a thermal excursion is governed by
the peak temperature reached or by the cumulative thermal dose absorbed.

**RBIF-125 final project. Author: D'Andre Conaway.**

## Why this design can answer that

The two exposures of interest rank in **opposite orders** on the two candidate drivers:

| condition | peak | duration | cumulative dose above 37 °C |
|---|---|---|---|
| 40 °C, 6 h | 40.0 °C | 6 h | **18.0** degree-hours |
| 42.5 °C, 1 h | **42.5 °C** | 1 h | 5.5 degree-hours |

A cumulative-dose model predicts the bigger response in the six-hour arm. A peak-temperature
model predicts it in the one-hour arm. One of them has to be wrong.

## Headline result

Peak temperature, decisively. The 42.5 °C one-hour exposure changes **241** genes on 5.5
degree-hours; the 40 °C six-hour exposure changes **59** on more than three times the dose.
Response size is non-monotone in cumulative dose and strictly monotone in peak temperature.

The two exposures are different states, not one state at two amplitudes: **246 genes** separate
them head to head, and the conditions sharing a temperature correlate more tightly with each
other (Spearman 0.617) than either does with the higher-temperature condition (0.331).

Chaperone induction is graded with peak temperature; **apoptotic regulation crosses significance
only at 42.5 °C** (q = 0.028). The graded part of the response is folding capacity, the
discontinuous part is engaging death signalling.

A four-way severity classifier reaches 0.875 leave-one-out accuracy against a permuted-label
null of 0.160 (p = 0.001). Its only errors are control versus 40 °C for one hour, which locates
the detection floor.

## Pipeline

| Stage | Step | Output |
|---|---|---|
| 1 | Download counts; parse temperature, duration, cumulative dose from labels | `data/` |
| 2 | Expression filter, median-of-ratios normalisation, VST, PCA, correlation, outlier screen | Figure 2, Table 1, Table 7 |
| 3 | PyDESeq2 across all 16 libraries; each condition vs control; heat shock positive control | Figures 3-4, Tables 2, 6 |
| 4 | Peak vs dose, head-to-head contrast, cross-condition correlation, enrichment | Figures 5-6, Tables 3-5 |
| 5 | Leave-one-out severity classifier with 1,000-iteration permutation null | Figure 7 |

Three design decisions are load-bearing:

- **One DESeq2 fit across all 16 libraries**, not a model per pair, so dispersion is informed by
  the whole design rather than eight samples at a time.
- **Feature selection inside every cross-validation fold.** Ranking genes on all 16 samples
  first and cross-validating afterwards leaks the held-out label into feature choice; at this
  sample size that can manufacture a near-perfect classifier out of noise.
- **The heat shock set is a positive control, checked before any novel claim.** A heat
  experiment that fails to induce chaperones means a broken pipeline, not new biology.

## Two traps in the deposited file

`load_data.py` handles both, and they are worth knowing about before you parse it yourself:

1. The file is **latin-1**, not UTF-8, because the headers contain a degree sign. `pd.read_csv`
   fails outright.
2. Several column headers carry **stray leading or trailing whitespace**, which produces phantom
   condition groups if you parse labels naively.

## Repository layout

```
.
├── code/
│   ├── load_data.py             # download, parse design, derive thermal dose
│   ├── genesets.py              # 12 frozen pathway sets + offline hypergeometric ORA
│   ├── analysis.py              # stages 2-5; writes every figure, table and summary.json
│   └── make_workflow_figure.py  # Figure 1, generated LAST from the finished code
├── notebooks/walkthrough.ipynb
├── data/raw/                    # counts matrix (gitignored; re-downloaded by load_data.py)
├── results/figures | tables | summary.json
├── docs/                        # report sections and built PDF
├── Dockerfile, environment.yml, requirements.txt
└── build_report.sh
```

## Installation

**Python 3.12 or newer is required**, and 3.13 is what the results were verified on. numpy 2.5.3
declares `Requires-Python >=3.12`, so the pins will not install on 3.11. `python3 -m venv`
inherits whatever `python3` happens to be, so if that is older than 3.12, create the interpreter
explicitly:

```bash
conda create -y -n cho313 python=3.13 && conda activate cho313
```

`load_data.py` checks the version on import and exits with one clear line if it is too old.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# or
conda env create -f environment.yml && conda activate cho-thermal-excursion
# or
docker build -t cho-thermal . && docker run --rm -v "$PWD/results:/app/results" -v "$PWD/data:/app/data" cho-thermal
```

## Running

```bash
python code/load_data.py             # fetch counts, print the parsed design
python code/analysis.py              # stages 2-5, writes results/
python code/make_workflow_figure.py  # regenerate Figure 1
./build_report.sh                    # rebuild the PDF (needs pandoc + xelatex)
```

Runtime is about five minutes, dominated by the two 1,000-iteration permutation tests. Seeds are
fixed (numpy generator at 42), so results reproduce exactly rather than approximately.

## Reading the output

`results/summary.json` holds every number quoted in the report:

- `response_magnitude` is the central result; compare `n_significant` against
  `cumulative_dose_degC_h` and `peak_temp_C`.
- `hsp_positive_control` is the validity check. If this is flat, distrust everything else.
- `outlier_screen` and `sensitivity_outlier_removed` show that Ctrl_D1 is aberrant and that
  removing it does not change the conclusion.
- `classifier_four_way` must be read with `permutation_p`, never alone.

## Limitations

One cell line, parental rather than producing, so manufacturing relevance is mechanistic
inference and not a demonstrated effect on titer. One harvest per condition and no recovery
timepoint, so this is the acute response. Duration is tested only at 40 °C, so cumulative dose is
refuted at that temperature and not in general. Four replicates per group and 16 libraries total
make the classifier a feasibility result rather than a validated assay. *Cricetulus griseus*
annotation is incomplete, so unnamed gene models cannot contribute to enrichment.

## Reference

Gombos I, et al. Distinct cellular tools of mild hyperthermia-induced acquired stress tolerance
in Chinese Hamster Ovary cells. PMID 35625909. GEO: GSE199531.
