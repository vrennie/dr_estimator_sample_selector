# app.py

import streamlit as st
import pandas as pd
import re
import zipfile
import tempfile
import os

st.title("DR-Estimated Profiles Selector")

# Folder in your repo containing all Excel summaries
DATA_DIR = "dr_estimated_summaries"

def list_excel_files():
    """Return list of all .xlsx/.xls file paths in DATA_DIR."""
    if not os.path.isdir(DATA_DIR):
        st.error(f"Folder '{DATA_DIR}' not found. Make sure it exists in your repo root.")
        return []
    return [
        os.path.join(DATA_DIR, fn)
        for fn in os.listdir(DATA_DIR)
        if fn.lower().endswith((".xlsx", ".xls"))
    ]

def zip_filtered_excels(filtered_sample_names):
    """
    Zip and return path containing only Excel files whose sample
    names match filtered_sample_names.
    """
    temp_zip = tempfile.NamedTemporaryFile(delete=False, suffix=".zip")
    zip_path = temp_zip.name
    with zipfile.ZipFile(zip_path, "w") as zipf:
        for fp in list_excel_files():
            basename = os.path.basename(fp)
            match = re.search(r"(FSDOH-\d{3}-\d{2})", basename)
            sample_name = match.group(1) if match else basename
            if sample_name in filtered_sample_names:
                zipf.write(fp, arcname=basename)
    return zip_path

@st.cache_data
def load_data(file_paths):
    variant_records = []
    drug_summary_records = []

    conclusion_rank = {
        "R": 6,
        "High probability": 5,
        "Moderate probability": 4,
        "Low probability": 3,
        "Very low probability": 2,
        "S": 1
    }

    for fp in file_paths:
        df = pd.read_excel(fp)
        basename = os.path.basename(fp)
        match = re.search(r"(FSDOH-\d{3}-\d{2})", basename)
        sample_name = match.group(1) if match else basename

        df["Sample"] = sample_name
        df["Gene"] = df["Variant"].str.extract(r"^([A-Za-z0-9]+)_[a-z]")
        df["Numeric_Frequency"] = (
            df["Frequency"]
            .astype(str)
            .str.replace("%", "", regex=False)
            .astype(float)
        )
        df["Conclusion_Rank"] = df["Conclusion"].map(conclusion_rank).fillna(0).astype(int)
        variant_records.append(df)

        # Build one‐row-per‐sample drug‐level summary
        drug_summary = {"Sample": sample_name}
        for drug in df["Drug"].dropna().unique():
            ranked = df[df["Drug"] == drug].copy()
            ranked["Rank"] = ranked["Conclusion"].map(conclusion_rank)
            ranked = ranked.dropna(subset=["Rank"])
            if not ranked.empty:
                best = ranked.loc[ranked["Rank"].idxmax()]
                drug_summary[f"{drug}_DrugConclusion"] = best["Conclusion"]
        drug_summary_records.append(drug_summary)

    variant_df = pd.concat(variant_records, ignore_index=True)
    drug_summary_df = pd.DataFrame(drug_summary_records).drop_duplicates()
    return variant_df, drug_summary_df

# ─── Load data ──────────────────────────────────────────────────────
all_files = list_excel_files()
if not all_files:
    st.info("No Excel files found in `dr_estimated_summaries/`. Please add them to your repo.")
    st.stop()

variant_df, drug_summary_df = load_data(all_files)
all_samples = set(drug_summary_df["Sample"])
filtered_samples = all_samples.copy()

# ─── Sidebar: Drug‐Level Resistance Conclusions ────────────────────
with st.sidebar.expander("💊 Drug-Level Resistance Conclusions"):
    drug_columns = [c for c in drug_summary_df.columns if c.endswith("_DrugConclusion")]
    drug_names = [c.replace("_DrugConclusion", "") for c in drug_columns]
    selected_drugs = st.multiselect("Drugs", drug_names)

    for drug in selected_drugs:
        col = f"{drug}_DrugConclusion"
        drug_methods = sorted(variant_df[variant_df["Drug"] == drug]["Method"].dropna().unique().tolist())
        sel_methods = st.multiselect(f"{drug} — Methods", drug_methods, key=f"{drug}_method")
        allowed_values = drug_summary_df[col].dropna().unique().tolist()
        allowed = st.multiselect(f"{drug} — allowed conclusions", allowed_values, key=f"{drug}_dc")
        interp = st.selectbox(
            f"{drug} — Final Interpreter",
            options=["Both", "DR Estimator", "WHO catalogue"],
            key=f"{drug}_interp"
        )

        # Filter samples by drug-level conclusion
        matching = set(drug_summary_df[drug_summary_df[col].isin(allowed)]["Sample"])
        # Filter by interpreter if needed
        if interp != "Both":
            df_temp = drug_summary_df[["Sample", col]].copy()
            def get_int(c):
                return "DR Estimator" if c in ["High probability", "Moderate probability", "Low probability"] else "WHO catalogue"
            df_temp["Interpreter"] = df_temp[col].apply(get_int)
            matching &= set(df_temp[df_temp["Interpreter"] == interp]["Sample"])
        # Filter by method if selected
        if sel_methods:
            meth_samps = set(
                variant_df[
                    (variant_df["Drug"] == drug) &
                    (variant_df["Method"].isin(sel_methods))
                ]["Sample"]
            )
            matching &= meth_samps

        filtered_samples &= matching

# ─── Sidebar: Variant-Level Resistance Conclusions ────────────────
with st.sidebar.expander("🧬 Variant-Level Resistance Conclusions"):
    method_options = sorted(variant_df["Method"].dropna().unique())
    sel_methods_variant = st.multiselect("Method", method_options, key="variant_method")
    sel_interp_variant = st.selectbox("Variant Interpreter", ["Both", "DR Estimator", "WHO catalogue"], key="variant_interp")
    drug_list = sorted(variant_df["Drug"].dropna().unique())
    sel_drugs_variant = st.multiselect("Drugs to filter", drug_list, key="v_drug_list")

    for drug in sel_drugs_variant:
        conclusions = variant_df[variant_df["Drug"] == drug]["Conclusion"].dropna().unique().tolist()
        allowed = st.multiselect(f"{drug} — allowed variant conclusions", conclusions, key=f"{drug}_vc")

        df_sub = variant_df.copy()
        matching = set(df_sub[
            (df_sub["Drug"] == drug) &
            (df_sub["Conclusion"].isin(allowed))
        ]["Sample"])

        if sel_methods_variant:
            matching &= set(df_sub[df_sub["Method"].isin(sel_methods_variant)]["Sample"])

        if sel_interp_variant != "Both":
            df_int = df_sub[df_sub["Drug"] == drug][["Sample", "Comments"]].copy()
            def var_int(c):
                return "DR Estimator" if pd.notna(c) and c != "" else "WHO catalogue"
            df_int["Interpreter"] = df_int["Comments"].apply(var_int)
            matching &= set(df_int[df_int["Interpreter"] == sel_interp_variant]["Sample"])

        filtered_samples &= matching

# ─── Sidebar: DR-Mono Profiles ───────────────────────────────────────
with st.sidebar.expander("🧩 DR Profile Type"):
    st.markdown("Filter samples matching specific resistance profiles.")
    rank_map = {"R":6, "High probability":5, "Moderate probability":4, "Low probability":3, "Very low probability":2, "S":1}
    df_ranked = variant_df.copy()
    df_ranked["Rank"] = df_ranked["Conclusion"].map(rank_map).fillna(0).astype(int)
    rank_matrix = df_ranked.pivot_table(
        index="Sample", columns="Drug", values="Rank", aggfunc="max", fill_value=0
    )

    apply_rr = st.checkbox("RR-Mono (rifampicin High+ only, others Low/S)", key="rrmono")
    if apply_rr and "rifampicin" in rank_matrix.columns:
        allowed_high = ["rifampicin","rifabutin"]
        rr_samps = rank_matrix[
            (rank_matrix["rifampicin"] >= 5) &
            (rank_matrix.drop(columns=allowed_high, errors="ignore") <= 3).all(axis=1)
        ].index
        filtered_samples &= set(rr_samps)

    apply_fq = st.checkbox("FQ-resistant (levofloxacin or moxifloxacin High+)", key="fq_resistant")
    if apply_fq:
        fq_samps = rank_matrix[
            (rank_matrix.get("levofloxacin", 0) >= 5) |
            (rank_matrix.get("moxifloxacin", 0) >= 5)
        ].index
        filtered_samples &= set(fq_samps)

    apply_bpal = st.checkbox("BPaL-resistant (bedaquiline, pretomanid, linezolid High+)", key="bpal_resistant")
    if apply_bpal:
        bpal_samps = rank_matrix[
            (rank_matrix.get("bedaquiline", 0) >= 5) |
            (rank_matrix.get("pretomanid", 0) >= 5) |
            (rank_matrix.get("linezolid", 0) >= 5)
        ].index
        filtered_samples &= set(bpal_samps)

# ─── Sidebar: DR Estimator Module Filter ────────────────────────────
with st.sidebar.expander("🧪 DR Estimator Module Filter"):
    global_prefixes = variant_df["Comments"].dropna().apply(lambda x: x.split(" -",1)[0].strip()).unique().tolist()
    global_prefixes = sorted(global_prefixes)
    sel_global = st.multiselect("Filter by Comment Prefix (Global)", global_prefixes, key="global_comments")
    if sel_global:
        matches = set()
        for prefix in sel_global:
            matches |= set(
                variant_df[variant_df["Comments"].str.startswith(prefix + " -", na=False)]["Sample"]
            )
        filtered_samples &= matches

# ─── Sidebar: Gene + Frequency Filters ──────────────────────────────
with st.sidebar.expander("📊 Gene + Frequency Filters"):
    gene_opts = sorted(variant_df["Gene"].dropna().unique())
    num_filters = st.number_input("Number of Gene-Frequency Filters", 0, 10, step=1)
    for i in range(int(num_filters)):
        gene = st.selectbox(f"Gene {i+1}", gene_opts, key=f"gf_{i}")
        freq_min, freq_max = st.slider(
            f"Frequency Range for {gene} (%)", 0.0, 100.0, (20.0, 100.0), 0.5, key=f"fr_{i}"
        )
        methods_gene = sorted(variant_df[variant_df["Gene"] == gene]["Method"].dropna().unique().tolist())
        sel_methods_gene = st.multiselect(f"Methods for Gene {i+1}", methods_gene, key=f"gm_{i}")
        prefixes = variant_df[variant_df["Gene"] == gene]["Comments"].dropna().apply(lambda x: x.split("-",1)[0].strip()).unique().tolist()
        sel_prefixes = st.multiselect(f"DR Estimator Module for Gene {i+1}", sorted(prefixes), key=f"gp_{i}")

        df_f = variant_df[variant_df["Gene"] == gene].copy()
        df_f = df_f[(df_f["Numeric_Frequency"] >= freq_min) & (df_f["Numeric_Frequency"] <= freq_max)]
        if sel_methods_gene:
            df_f = df_f[df_f["Method"].isin(sel_methods_gene)]
        if sel_prefixes:
            df_f = df_f[df_f["Comments"].apply(lambda x: isinstance(x, str) and any(x.startswith(pref) for pref in sel_prefixes))]
        filtered_samples &= set(df_f["Sample"])

# ─── Output ─────────────────────────────────────────────────────────
final_samples = sorted(filtered_samples)
st.markdown("### 🧾 Matching Samples")
st.write(final_samples)

# Download CSV of sample list
sample_df = pd.DataFrame(final_samples, columns=["Sample"])
st.download_button(
    label="📄 Download Sample List (CSV)",
    data=sample_df.to_csv(index=False),
    file_name="matching_samples.csv",
    mime="text/csv"
)

# Download ZIP of matching Excel files
zip_path = zip_filtered_excels(final_samples)
with open(zip_path, "rb") as f:
    st.download_button(
        label="📥 Download Matching Excel Files as ZIP",
        data=f,
        file_name="matching_samples_excels.zip",
        mime="application/zip"
    )
