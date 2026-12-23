"""
load_data.py
------------
Retrieve and assemble the GSE199531 raw count matrix and its sample metadata.

GSE199531 (Gombos et al., PMID 35625909) profiles CHO-K1 (ATCC CCL-61) under
three heat treatments plus an unheated control, four biological replicates each:

    37 C control        Ctrl_A1  .. Ctrl_D1
    40 C for 1 hour     40C_1h_A2  .. 40C_1h_D2
    40 C for 6 hours    40C_6h_A3  .. 40C_6h_D3
    42.5 C for 1 hour   42.5C_1h_A4 .. 42.5C_1h_D4

That is a dose factor (40 vs 42.5 C) crossed with a duration factor (1 vs 6 h),
which is what makes the dose-versus-duration question in Part 1 answerable.

Two things about the deposited file need handling. It is latin-1 encoded, not
UTF-8, because the column headers contain a degree sign. And several column
names carry stray leading or trailing spaces, so naive parsing produces
duplicate-looking groups.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

if sys.version_info < (3, 12):
    raise SystemExit(
        f"Python 3.12 or newer is required; this interpreter is "
        f"{sys.version_info.major}.{sys.version_info.minor}. numpy 2.5.3 declares "
        "Requires-Python >=3.12, so pip cannot install the pinned stack here.\n"
        "    conda create -y -n cho313 python=3.13 && conda activate cho313\n"
        "    pip install -r requirements.txt"
    )

import pandas as pd

GSE = "GSE199531"
FILENAME = f"{GSE}_Raw_gene_counts_matrix.csv.gz"
URL = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/{GSE}/suppl/{FILENAME}"

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
RAW_DIR.mkdir(parents=True, exist_ok=True)

# Condition order is biologically meaningful: increasing thermal dose.
CONDITION_ORDER = ["control", "40C_1h", "40C_6h", "42.5C_1h"]


def fetch(force: bool = False) -> Path:
    """Download the counts matrix from the GEO FTP mirror if it is not present."""
    import urllib.request
    dest = RAW_DIR / FILENAME
    if force or not dest.exists():
        print(f"Downloading {FILENAME} ...")
        urllib.request.urlretrieve(URL, dest)
    return dest


def load_counts(path: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (counts, gene_annotation).

    `counts` is genes x samples of integers, indexed by Ensembl gene ID.
    `gene_annotation` maps that ID to the submitter's gene name.
    """
    path = path or fetch()
    # latin-1: the headers contain a degree sign and the file is not UTF-8.
    df = pd.read_csv(path, encoding="latin-1")
    df.columns = [str(c).strip() for c in df.columns]

    annotation = (df[["Identifier", "Name"]]
                  .rename(columns={"Identifier": "gene_id", "Name": "name"})
                  .drop_duplicates("gene_id")
                  .set_index("gene_id"))
    # Submitters wrote unnamed models as "gene:ENSCGRG...", which is an ID, not a symbol.
    annotation["symbol"] = annotation["name"].where(
        ~annotation["name"].astype(str).str.startswith("gene:"), other=pd.NA)

    counts = df.set_index("Identifier").drop(columns=["Name"])
    counts.index.name = "gene_id"
    counts = counts.loc[:, ~counts.columns.duplicated()]
    counts = counts[~counts.index.duplicated(keep="first")].astype(int)
    return counts, annotation


def build_metadata(columns) -> pd.DataFrame:
    """Parse temperature and exposure duration out of the sample column names.

    Anything unmatched is marked unknown and the pipeline refuses to run on it,
    so a sample is never silently assigned to the wrong group.
    """
    rows = []
    for col in columns:
        label = str(col).strip()
        if re.match(r"(?i)^ctrl", label):
            condition, temp, hours, heated = "control", 37.0, 0.0, "no"
        else:
            m = re.match(r"^(\d+(?:\.\d+)?)\D*C?_(\d+)h", label.replace("°", ""))
            if m:
                temp, hours = float(m.group(1)), float(m.group(2))
                condition = f"{m.group(1)}C_{m.group(2)}h"
                heated = "yes"
            else:
                condition, temp, hours, heated = "unknown", float("nan"), float("nan"), "unknown"
        rows.append({"sample": label, "condition": condition, "temperature_C": temp,
                     "hours": hours, "heated": heated,
                     "replicate": label[-2] if len(label) >= 2 else "?"})

    meta = pd.DataFrame(rows).set_index("sample")
    meta["condition"] = pd.Categorical(meta["condition"], categories=CONDITION_ORDER, ordered=True)
    # Thermal dose in degree-hours above 37 C: one number combining both factors.
    meta["dose_degC_hours"] = ((meta["temperature_C"] - 37.0) * meta["hours"]).round(2)
    return meta


if __name__ == "__main__":
    counts, ann = load_counts()
    meta = build_metadata(counts.columns)
    print(f"counts: {counts.shape[0]} genes x {counts.shape[1]} samples")
    print(meta.to_string())
    print("\nlibrary totals (millions):")
    print((counts.sum() / 1e6).round(2).to_string())
