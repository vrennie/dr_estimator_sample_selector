#!/usr/bin/env python3
import pandas as pd
import re
import glob
import os
import zipfile
import requests

# ─── CONFIG ────────────────────────────────────────────────────────────
ZIP_FILE = "dr_estimated_summaries.zip"
SRC_DIR = "dr_estimated_summaries"
OUT_DIR = "data"
os.makedirs(OUT_DIR, exist_ok=True)

# Try to get the Excels folder:
if not os.path.isdir(SRC_DIR):
    if os.path.exists(ZIP_FILE):
        print(f"Extracting {ZIP_FILE} → {SRC_DIR}/")
        with zipfile.ZipFile(ZIP_FILE, "r") as z:
            z.extractall(SRC_DIR)
    else:
        # fallback to GitHub Release download
        token = os.getenv("GITHUB_TOKEN")
        if not token:
            raise FileNotFoundError(
                f"Neither '{SRC_DIR}' nor '{ZIP_FILE}' found, and no GITHUB_TOKEN in env!"
            )
        url = "https://github.com/<org>/<repo>/releases/download/v1.0/dr_estimated_summaries.zip"
        print(f"Downloading Release asset from {url}")
        r = requests.get(url, headers={"Authorization": f"token {token}"})
        r.raise_for_status()
        with open(ZIP_FILE, "wb") as f:
            f.write(r.content)
        with zipfile.ZipFile(ZIP_FILE, "r") as z:
            z.extractall(SRC_DIR)

# Only these files:
FILE_GLOB = os.path.join(SRC_DIR, "DREst_*.xls*")

# ─── RANK MAP ──────────────────────────────────────────────────────────
CONCLUSION_CATEGORIES = [
    "R", "Very high probability", "High probability",
    "Moderate probability", "Low probability",
    "Very low probability", "S",
]
CONCLUSION_RANK = {
    "R": 6,
    "Very high probability": 5,
    "High probability": 5,
    "Moderate probability": 4,
    "Low probability": 3,
    "Very low probability": 2,
    "S": 1,
}

# ─── HELPERS ───────────────────────────────────────────────────────────
def extract_sample_name(fp: str) -> str:
    base = os.path.basename(fp)
    name, _ = os.path.splitext(base)
    return re.sub(r"^DREst_", "", name)

def clean_conclusion(raw: pd.Series) -> pd.Series:
    pattern = r"^(" + "|".join(re.escape(c) for c in CONCLUSION_CATEGORIES) + r")"
    return raw.str.extract(pattern, expand=False)

# ─── MAIN ──────────────────────────────────────────────────────────────
def main():
    files = sorted(glob.glob(FILE_GLOB))
    if not files:
        raise FileNotFoundError(f"No files matched {FILE_GLOB}")

    variant_frames = []
    summary_rows = []

    for fp in files:
        df = pd.read_excel(fp, sheet_name=0)
        sample = extract_sample_name(fp)

        df["Sample"] = sample
        df["Gene"] = df["Variant"].str.extract(r"^([A-Za-z0-9]+)_[a-z]", expand=False)
        df["Numeric_Frequency"] = (
            df["Frequency"].astype(str)
               .str.replace("%", "", regex=False)
               .astype(float)
        )
        df["Conclusion_Clean"] = clean_conclusion(df["Conclusion"])
        df["Conclusion_Rank"] = (
            df["Conclusion_Clean"]
              .map(CONCLUSION_RANK)
              .fillna(0)
              .astype(int)
        )

        variant_frames.append(df)

        summary = {"Sample": sample}
        for drug, sub in df.groupby("Drug"):
            best = sub.loc[sub["Conclusion_Rank"].idxmax()]
            summary[f"{drug}_DrugConclusion"] = best["Conclusion_Clean"]
        summary_rows.append(summary)

    variant_df = pd.concat(variant_frames, ignore_index=True)
    summary_df = pd.DataFrame(summary_rows).drop_duplicates()

    variant_out = os.path.join(OUT_DIR, "variant.parquet")
    summary_out = os.path.join(OUT_DIR, "summary.parquet")

    print(f"Writing {len(variant_df)} variant rows → {variant_out}")
    variant_df.to_parquet(variant_out, index=False)

    print(f"Writing {len(summary_df)} summary rows → {summary_out}")
    summary_df.to_parquet(summary_out, index=False)


if __name__ == "__main__":
    main()
