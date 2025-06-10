
import streamlit as st
import pandas as pd
import re
import zipfile
import tempfile
import os

st.title("DR-Estimated Profiles Selector")

# Path to your folder of Excel summaries in the repo
DATA_DIR = "dr_estimated_summaries"

def list_excel_files():
    """Return list of full paths to all .xls/.xlsx files in DATA_DIR."""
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
    Create a temporary ZIP containing only those files in DATA_DIR
    whose sample name (from filename) matches filtered_sample_names.
    """
    temp_zip = tempfile.NamedTemporaryFile(delete=False, suffix=".zip")
    zip_path = temp_zip.name

    with zipfile.ZipFile(zip_path, "w") as zipf:
        for fn in list_excel_files():
            basename = os.path.basename(fn)
            match = re.search(r"(FSDOH-\d{3}-\d{2})", basename)
            sample_name = match.group(1) if match else basename
            if sample_name in filtered_sample_names:
                zipf.write(fn, arcname=basename)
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
        df['Sample'] = sample_name
        df['Gene'] = df['Variant'].str.extract(r'^([A-Za-z0-9]+)_[a-z]')
        df['Numeric_Frequency'] = (
            df['Frequency']
            .astype(str)
            .str.replace('%', '', regex=False)
            .astype(float)
        )
        df['Conclusion_Rank'] = df['Conclusion'].map(conclusion_rank).fillna(0).astype(int)
        variant_records.append(df)

        # build one-row summary per sample
        drug_summary = {'Sample': sample_name}
        for drug in df['Drug'].dropna().unique():
            ranked = df[df['Drug'] == drug].copy()
            ranked['Rank'] = ranked['Conclusion'].map(conclusion_rank)
            ranked = ranked.dropna(subset=['Rank'])
            if not ranked.empty:
                best = ranked.loc[ranked['Rank'].idxmax()]
                drug_summary[f"{drug}_DrugConclusion"] = best['Conclusion']
        drug_summary_records.append(drug_summary)

    variant_df = pd.concat(variant_records, ignore_index=True)
    drug_summary_df = pd.DataFrame(drug_summary_records).drop_duplicates()
    return variant_df, drug_summary_df

# Load everything at start
all_files = list_excel_files()
if not all_files:
    st.info("No Excel files found in `dr_estimated_summaries/`. Please add them to your repo.")
    st.stop()

variant_df, drug_summary_df = load_data(all_files)
all_samples = set(drug_summary_df['Sample'])
filtered_samples = all_samples.copy()

#
# ——— Sidebar Filters ——————————————————————————————————————————————————————————
#

# 1) Drug‐level conclusions
with st.sidebar.expander("💊 Drug‐Level Resistance Conclusions"):
    drug_cols = [c for c in drug_summary_df.columns if c.endswith("_DrugConclusion")]
    drug_names = [c.replace("_DrugConclusion", "") for c in drug_cols]
    sel_drugs = st.multiselect("Drugs", drug_names)
    for drug in sel_drugs:
        col = f"{drug}_DrugConclusion"
        methods = sorted(variant_df[variant_df['Drug'] == drug]['Method'].dropna().unique())
        sel_methods = st.multiselect(f"{drug} Methods", methods, key=f"{drug}_m")
        allowed = st.multiselect(f"{drug} Conclusions", drug_summary_df[col].dropna().unique(), key=f"{drug}_c")
        interp = st.selectbox(f"{drug} Interpreter", ["Both","DR Estimator","WHO catalogue"], key=f"{drug}_i")

        # apply drug‐level filters
        samples = set(drug_summary_df[drug_summary_df[col].isin(allowed)]['Sample'])
        if interp != "Both":
            # derive interpreter per sample
            def get_int(c):
                return "DR Estimator" if c in ["High probability","Moderate probability","Low probability"] else "WHO catalogue"
            mask = drug_summary_df[col].apply(get_int) == interp
            samples &= set(drug_summary_df.loc[mask,'Sample'])
        if sel_methods:
            method_samps = set(variant_df[
                (variant_df['Drug']==drug)&(variant_df['Method'].isin(sel_methods))
            ]['Sample'])
            samples &= method_samps

        filtered_samples &= samples

# 2) Variant‐level conclusions
with st.sidebar.expander("🧬 Variant‐Level Conclusions"):
    methods = sorted(variant_df['Method'].dropna().unique())
    sel_methods = st.multiselect("Method", methods, key="vm_m")
    interp = st.selectbox("Interpreter", ["Both","DR Estimator","WHO catalogue"], key="vm_i")
    drugs = sorted(variant_df['Drug'].dropna().unique())
    sel_drugs_v = st.multiselect("Drugs", drugs, key="vm_d")
    for drug in sel_drugs_v:
        cons = variant_df[variant_df['Drug']==drug]['Conclusion'].dropna().unique()
        allowed = st.multiselect(f"{drug} Conclusions", cons, key=f"{drug}_vc")
        samp = set(variant_df[
            (variant_df['Drug']==drug)&(variant_df['Conclusion'].isin(allowed))
        ]['Sample'])
        if sel_methods:
            samp &= set(variant_df[variant_df['Method'].isin(sel_methods)]['Sample'])
        if interp!="Both":
            # comments present → DR Estimator, else WHO
            df_sub = variant_df[variant_df['Drug']==drug][['Sample','Comments']].copy()
            df_sub['Int'] = df_sub['Comments'].apply(lambda x: "DR Estimator" if pd.notna(x) and x!="" else "WHO catalogue")
            samp &= set(df_sub[df_sub['Int']==interp]['Sample'])
        filtered_samples &= samp

# 3) DR‐Mono profiles, global DR Estimator filters, gene‐frequency, etc.
# … (keep your existing code here exactly as before) …

#
# ——— Output ——————————————————————————————————————————————————————————————
#
final = sorted(filtered_samples)
st.markdown("### 🧾 Matching Samples")
st.write(final)

# CSV download
sample_df = pd.DataFrame(final, columns=["Sample"])
st.download_button(
    "📄 Download Sample List (CSV)",
    data=sample_df.to_csv(index=False),
    file_name="matching_samples.csv",
    mime="text/csv"
)

# ZIP download
zip_path = zip_filtered_excels(final)
with open(zip_path, "rb") as f:
    st.download_button(
        "📥 Download Matching Excel Files as ZIP",
        data=f,
        file_name="matching_samples_excels.zip",
        mime="application/zip"
    )
