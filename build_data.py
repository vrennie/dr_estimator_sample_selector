#!/usr/bin/env python3
"""Rebuild Parquet tables from a nested DR Estimator Excel ZIP release.

Preserves the original conclusion ranks (R=6, VH/H=5, M=4, L=3, VL=2, S=1).
Uses worksheet XML for efficient reading of thousands of XLSX workbooks.
"""
import csv
import io
import os
import re
import zipfile
from pathlib import Path

import pandas as pd
from lxml import etree

ZIP_FILE = os.environ.get("DREST_ZIP", "DREstimated_summaries_20Nov2026.zip")
OUT_DIR = Path("data")
XML_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
CONCLUSIONS = ["R", "Very high probability", "High probability",
               "Moderate probability", "Low probability",
               "Very low probability", "S"]
RANK = {"R": 6, "Very high probability": 5, "High probability": 5,
        "Moderate probability": 4, "Low probability": 3,
        "Very low probability": 2, "S": 1}
VARIANT_COLUMNS = ["Drug", "Variant", "Resistance interpretation", "Type",
                   "Frequency", "Method", "Literature", "Source notation",
                   "Conclusion", "Comments", "Sample", "Gene",
                   "Numeric_Frequency", "Conclusion_Clean", "Conclusion_Rank"]
GENE_PATTERN = re.compile(r"^([A-Za-z0-9]+)_[a-z]")


def worksheet_rows(binary):
    with zipfile.ZipFile(io.BytesIO(binary)) as workbook:
        shared = []
        if "xl/sharedStrings.xml" in workbook.namelist():
            root = etree.fromstring(workbook.read("xl/sharedStrings.xml"))
            shared = ["".join(item.itertext())
                      for item in root.findall(XML_NS + "si")]
        root = etree.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
        sheet = root.find(XML_NS + "sheetData")
        if sheet is None:
            return
        for row in sheet.findall(XML_NS + "row"):
            indexed = {}
            for cell in row.findall(XML_NS + "c"):
                ref = cell.get("r", "A")
                letters = "".join(ch for ch in ref if ch.isalpha())
                col = 0
                for letter in letters:
                    col = col * 26 + ord(letter) - ord("A") + 1
                value_node = cell.find(XML_NS + "v")
                if value_node is not None and value_node.text is not None:
                    value = value_node.text
                    if cell.get("t") == "s":
                        value = shared[int(value)]
                else:
                    inline = cell.find(XML_NS + "is")
                    value = "".join(inline.itertext()) if inline is not None else None
                indexed[col - 1] = value
            yield [indexed.get(i) for i in range(max(indexed, default=-1) + 1)]


def build():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    variant_count = 0
    with zipfile.ZipFile(ZIP_FILE) as source, (OUT_DIR / "variant.csv").open(
        "w", newline="", encoding="utf-8"
    ) as output:
        writer = csv.DictWriter(output, fieldnames=VARIANT_COLUMNS)
        writer.writeheader()
        paths = sorted(name for name in source.namelist()
                       if name.lower().endswith(".xlsx")
                       and not name.startswith("__MACOSX/")
                       and Path(name).name.startswith("DREst_"))
        if not paths:
            raise ValueError("No DREst_*.xlsx reports found in ZIP")
        for index, path in enumerate(paths, start=1):
            sample = Path(path).stem.removeprefix("DREst_")
            rows = worksheet_rows(source.read(path))
            headers = next(rows, None)
            if headers is None:
                raise ValueError(f"Empty workbook: {path}")
            fields = [str(value).strip() if value is not None else ""
                      for value in headers]
            required = {"Drug", "Variant", "Frequency", "Conclusion"}
            if not required.issubset(fields):
                raise ValueError(f"Missing columns in {path}: {required - set(fields)}")
            best = {}
            for values in rows:
                if not any(value is not None for value in values):
                    continue
                record = dict(zip(fields, values))
                drug = record.get("Drug")
                if not drug:
                    continue
                raw = record.get("Conclusion")
                conclusion = next((name for name in CONCLUSIONS
                                   if isinstance(raw, str) and raw.startswith(name)), None)
                rank = RANK.get(conclusion, 0)
                variant = record.get("Variant")
                matched = GENE_PATTERN.match(variant) if variant else None
                raw_frequency = record.get("Frequency")
                frequency = None
                if raw_frequency not in (None, ""):
                    try:
                        frequency = float(str(raw_frequency).replace("%", ""))
                    except ValueError:
                        pass
                record.update(Sample=sample,
                              Gene=matched.group(1) if matched else None,
                              Numeric_Frequency=frequency,
                              Conclusion_Clean=conclusion,
                              Conclusion_Rank=rank)
                writer.writerow(record)
                variant_count += 1
                if drug not in best or rank > best[drug][0]:
                    best[drug] = (rank, conclusion)
            summary_rows.append({"Sample": sample, **{
                f"{drug}_DrugConclusion": value[1] for drug, value in best.items()
            }})
            if index % 1000 == 0:
                print(f"Processed {index}/{len(paths)} workbooks", flush=True)

    summary_columns = ["Sample"] + sorted(
        set().union(*(set(row) for row in summary_rows)) - {"Sample"}
    )
    with (OUT_DIR / "summary.csv").open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=summary_columns)
        writer.writeheader()
        writer.writerows(summary_rows)
    summary = pd.read_csv(OUT_DIR / "summary.csv", dtype=str)
    variants = pd.read_csv(OUT_DIR / "variant.csv", low_memory=False)
    variants["Conclusion_Rank"] = pd.to_numeric(
        variants["Conclusion_Rank"], errors="coerce").fillna(0).astype(int)
    variants["Numeric_Frequency"] = pd.to_numeric(
        variants["Numeric_Frequency"], errors="coerce")
    summary.to_parquet(OUT_DIR / "summary.parquet", index=False)
    variants.to_parquet(OUT_DIR / "variant.parquet", index=False)
    assert len(summary) == len(paths)
    assert len(variants) == variant_count
    print(f"Built {len(summary)} sample profiles and {len(variants)} variants")
    (OUT_DIR / "summary.csv").unlink()
    (OUT_DIR / "variant.csv").unlink()


if __name__ == "__main__":
    build()
