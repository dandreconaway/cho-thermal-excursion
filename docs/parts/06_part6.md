# Part 6: Code Reproducibility

**Repository:** `https://github.com/dandreconaway/cho-thermal-excursion`

**`README.md`** states the question and the headline result, documents the two parsing traps in the deposited file (latin-1 encoding and whitespace-padded headers), gives a stage-by-stage table of the pipeline, three installation routes, the run commands, a guide to reading `results/summary.json`, and the limitations.

**Code.** Three commented modules under `code/`. `load_data.py` downloads the counts matrix from the GEO FTP mirror and derives temperature, duration and cumulative dose from sample labels, refusing to run on any label it cannot parse. `genesets.py` holds twelve frozen pathway definitions and a local hypergeometric test, so enrichment is reproducible without a web service. `analysis.py` implements preprocessing, quality control including the outlier screen, the PyDESeq2 contrasts, the heat shock positive control, the peak-versus-dose comparison, enrichment, and the leave-one-out classifier with its permutation null. `make_workflow_figure.py` generates Figure 1 and is run last, after the analysis is final, so the diagram cannot describe a pipeline the code no longer implements. `notebooks/walkthrough.ipynb` steps through the same functions with figures inline.

**Environment.** `requirements.txt` pins the exact versions that produced the reported results, verified by listing them from the interpreter that ran the analysis rather than written from memory, and a `Dockerfile` builds from `python:3.13-slim` using those pins. `load_data.py` checks the interpreter version on import and exits with one clear line rather than letting pip emit a compiler traceback. The numpy generator is seeded at 42, so the 1,000-iteration permutation tests reproduce exactly. `build_report.sh` rebuilds this PDF with pandoc and xelatex.

**Provenance.** Every statistic quoted in Parts 4 and 5 is written to `results/summary.json` by the pipeline, alongside eight CSV tables in `results/tables/`. If a number in the text disagrees with the JSON, the JSON is correct.
