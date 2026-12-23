#!/usr/bin/env python3
"""
verify.py - every consistency check applied to this project, in one place.

Run from the repository root:  python verify.py
Exit code 0 means every check passed.

The checks are grouped by the category of defect they catch. Each category was
added after a defect of that kind was found, so this file is the accumulated
memory of everything that has gone wrong and must not go wrong again.
"""
import json, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FAIL, PASS = [], []

def check(name, ok, detail=""):
    (PASS if ok else FAIL).append(name)
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"   [{detail}]" if detail and not ok else ""))

# ---------------------------------------------------------------- inputs
summary = json.loads((ROOT / "results/summary.json").read_text())
parts = sorted((ROOT / "docs/parts").glob("*.md"))
md = "\n".join(p.read_text() for p in parts)
prose = re.sub(r'!\[.*?\]\([^)]*\)\{[^}]*\}', '', md, flags=re.S)
prose = re.sub(r'^\|.*$', '', prose, flags=re.M)

print("\n== 1. numbers in the report match results/summary.json ==")
mag = {r['condition']: r for r in summary['response_magnitude']}
hsp = {r['condition']: r for r in summary['hsp_positive_control']}
qc, cc = summary['qc'], summary['cross_condition_correlation']
c4, c2 = summary['classifier_four_way'], summary['classifier_pairwise']
conds = ('40C_1h', '40C_6h', '42.5C_1h')
for name, ok in [
    ("genes before filter 20,824", qc['genes_before_filter'] == 20824),
    ("genes after filter 10,586", qc['genes_after_filter'] == 10586),
    ("median pairwise Spearman 0.991", round(qc['median_pairwise_spearman'], 3) == 0.991),
    ("within-group Spearman 0.997", round(qc['median_within_group_spearman'], 3) == 0.997),
    ("PCA 45.7 / 13.1", summary['pca_variance_explained_pct'][:2] == [45.67, 13.1]),
    ("DE counts 11 / 59 / 241", [mag[c]['n_significant'] for c in conds] == [11, 59, 241]),
    ("up/down splits", [(mag[c]['n_up'], mag[c]['n_down']) for c in conds] == [(10,1),(35,24),(129,112)]),
    ("thermal dose 3.0 / 18.0 / 5.5", [mag[c]['cumulative_dose_degC_h'] for c in conds] == [3.0,18.0,5.5]),
    ("HSP significant 2 / 3 / 5", [hsp[c]['n_hsp_significant'] for c in conds] == [2,3,5]),
    ("HSP medians .228/.503/.642", [hsp[c]['median_lfc_hsp'] for c in conds] == [0.228,0.503,0.642]),
    ("head-to-head 246 genes", summary['n_sig_42p5_vs_40C6h'] == 246),
    ("cross-condition rho 0.617", cc['40C_1h_vs_40C_6h']['spearman_rho'] == 0.6168),
    ("cross-condition rho 0.331", cc['40C_6h_vs_42.5C_1h']['spearman_rho'] == 0.3307),
    ("four-way accuracy 0.875", c4['accuracy'] == 0.875),
    ("four-way null 0.160", round(c4['null_mean_accuracy'], 3) == 0.16),
    ("pairwise accuracy 1.00", c2['accuracy'] == 1.0),
    ("verdict is peak temperature", summary['verdict_driver'] == 'peak temperature'),
]:
    check(name, ok)
# every number printed in the report must appear in the text
for num in ["20,824", "10,586", "0.991", "0.997", "45.7", "13.1", "11, 59 and 241",
            "246", "0.617", "0.331", "0.875", "0.160", "0.361", "-50.5"]:
    check(f"report states {num}", num in md)

print("\n== 2. figures: exist, numbered in order, each cited ==")
figs = re.findall(r'\*\*Figure (\d)\.\*\*.*?\((results/figures/[^)]+)\)', md, re.S)
check("figures appear in numerical order", [n for n, _ in figs] == [str(i) for i in range(1, 8)])
for n, path in figs:
    check(f"Figure {n} file exists", (ROOT / path).exists(), path)
    check(f"Figure {n} filename matches its number", f"figure{n}_" in path, path)
for i in range(1, 8):
    check(f"Figure {i} cited in text", len(re.findall(rf'Figure {i}(?![0-9])', prose)) > 0)
on_disk = {p.name for p in (ROOT / "results/figures").glob("*.png")}
referenced = {Path(p).name for _, p in figs}
check("no orphan figure files", on_disk == referenced, str(on_disk ^ referenced))

print("\n== 3. tables: cited, and counts match reality ==")
for i in (1, 2):
    check(f"Table {i} cited in text", len(re.findall(rf'Table {i}(?![0-9])', prose)) > 0)
n_mod = len(list((ROOT / "code").glob("*.py")))
n_csv = len(list((ROOT / "results/tables").glob("*.csv")))
n_fig = len(list((ROOT / "results/figures").glob("*.png")))
check(f"report's module count matches {n_mod}", "Four commented modules" in md and n_mod == 4)
check(f"report's CSV count matches {n_csv}", "ten CSV tables" in md and n_csv == 10)

print("\n== 4. no stale or contradictory text ==")
for name, bad in [("no Part 7 / video section", r'Part 7|video'),
                  ("no unfilled placeholder", r'to be added|TODO|TBD'),
                  ("no architecture leak", r'aarch64|x86'),
                  ("no old-project terms", r'Cuffdiff|spike-in|ERCC|GSE100908'),
                  ("no monotonicity overclaim", r'strictly monotone|which is monotone'),
                  ("no em dashes", r'—')]:
    check(name, not re.search(bad, md, re.I))
check("no repeated words", not re.findall(r'\b(\w+)\s+\1\b', prose, re.I))
check("parentheses balanced", prose.count("(") == prose.count(")"))

print("\n== 5. word counts clear the rubric minimums ==")
mins = {"01": 400, "02": 300, "03": 400, "04": 300, "05": 400, "06": 0}
for f in parts:
    t = re.sub(r'!\[.*?\]\([^)]*\)\{[^}]*\}', '', f.read_text(), flags=re.S)
    t = re.sub(r'^\|.*$|^Table: .*$|^#+ .*$', '', t, flags=re.M)
    t = t.replace('\\clearpage', '').replace('\\pagenumbering{arabic}', '')
    n, m = len(t.split()), mins[f.name[:2]]
    check(f"{f.name} >= {m} words (has {n})", n >= m)

print("\n== 6. code integrity ==")
for f in sorted((ROOT / "code").glob("*.py")):
    r = subprocess.run([sys.executable, "-m", "py_compile", str(f)], capture_output=True)
    check(f"{f.name} compiles", r.returncode == 0, r.stderr.decode()[:120])
check("no debug leftovers", not re.search(r'breakpoint\(\)|FIXME|XXX',
      "\n".join(f.read_text() for f in (ROOT / "code").glob("*.py"))))

print("\n== 7. notebook references resolve ==")
nb = json.loads((ROOT / "notebooks/walkthrough.ipynb").read_text())
nbsrc = "".join("".join(c['source']) for c in nb['cells'])
for ref in sorted(set(re.findall(r'figure\d_\w+\.png', nbsrc))):
    check(f"notebook figure {ref} exists", (ROOT / "results/figures" / ref).exists())
import importlib.util
spec = importlib.util.spec_from_file_location("analysis", ROOT / "code/analysis.py")
sys.path.insert(0, str(ROOT / "code"))
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
for attr in sorted(set(re.findall(r'\bA\.(\w+)', nbsrc))):
    check(f"notebook calls analysis.{attr}", hasattr(mod, attr))

print("\n== 8. packaging ==")
gi = (ROOT / ".gitignore").read_text()
for name, ok in [(".venv ignored", ".venv" in gi),
                 ("data/raw ignored", "data/raw" in gi),
                 ("requirements pinned", all("==" in l for l in
                     (ROOT/"requirements.txt").read_text().splitlines() if l.strip() and not l.startswith("#"))),
                 ("Dockerfile present", (ROOT/"Dockerfile").exists()),
                 ("environment.yml present", (ROOT/"environment.yml").exists()),
                 ("README present", (ROOT/"README.md").exists())]:
    check(name, ok)

print(f"\n{'='*60}\n{len(PASS)} passed, {len(FAIL)} failed")
if FAIL:
    print("FAILURES:"); [print("  -", f) for f in FAIL]
sys.exit(1 if FAIL else 0)

# counts baked into the workflow figure's own source (not visible to text checks)
wf = (ROOT / "code/make_workflow_figure.py").read_text()
m = re.search(r"Outputs: (\d+) tables and (\d+) figures", wf)
check("workflow figure's table count matches", bool(m) and int(m.group(1)) == n_csv)
check("workflow figure's figure count matches", bool(m) and int(m.group(2)) == n_fig)
