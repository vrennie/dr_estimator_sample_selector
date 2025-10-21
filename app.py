import os
import zipfile
import streamlit as st
import pandas as pd
import requests
import io
import re

st.title("DR-Estimated Profiles Selector")

ZIP_FILE = "dr_estimated_summaries.zip"
SRC_DIR = "dr_estimated_summaries"

# Ensure the Excel folder exists by:
# 1) unzipping a local ZIP, or
# 2) downloading it from the private Release using GITHUB_TOKEN
if not os.path.isdir(SRC_DIR):
    if os.path.exists(ZIP_FILE):
        with zipfile.ZipFile(ZIP_FILE, "r") as z:
            z.extractall(SRC_DIR)
    else:
        token = os.getenv("GITHUB_TOKEN")
        if not token:
            st.error(
                "Folder 'dr_estimated_summaries' not present, "
                "ZIP not found, and no GITHUB_TOKEN available to download!"
            )
            st.stop()
        url = "https://github.com//vrennie/dr_estimator_sample_selector/releases/download/v1.0/dr_estimated_summaries.zip"
        r = requests.get(url, headers={"Authorization": f"token {token}"})
        if r.status_code != 200:
            st.error(f"Failed to download data ZIP (status {r.status_code})")
            st.stop()
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            z.extractall(SRC_DIR)

# ─── PARQUET LOADER ─────────────────────────────────────────────────────
PARQUET_VARIANT = "data/variant.parquet"
PARQUET_SUMMARY = "data/summary.parquet"

if not os.path.exists(PARQUET_VARIANT) or not os.path.exists(PARQUET_SUMMARY):
    st.error(
        "❗️ Parquet data not found. Please run `build_data.py` "
        "to generate `data/variant.parquet` and `data/summary.parquet`."
    )
    st.stop()

@st.cache_data
def load_data():
    variant_df = pd.read_parquet(PARQUET_VARIANT)
    drug_summary_df = pd.read_parquet(PARQUET_SUMMARY)
    return variant_df, drug_summary_df

variant_df, drug_summary_df = load_data()

all_samples = set(drug_summary_df["Sample"])
filtered_samples = all_samples.copy()

# ─── Sidebar: Drug-Level Resistance Conclusions ───────────────────────
with st.sidebar.expander("💊 Drug-Level Resistance Conclusions"):
    drug_cols = [c for c in drug_summary_df.columns if c.endswith("_DrugConclusion")]
    drug_names = [c.removesuffix("_DrugConclusion") for c in drug_cols]
    sel_drugs = st.multiselect("Drugs", drug_names)

    for drug in sel_drugs:
        col = f"{drug}_DrugConclusion"
        methods = sorted(variant_df.loc[variant_df["Drug"] == drug, "Method"].dropna().unique())
        sel_methods = st.multiselect(f"{drug} — Methods", methods, key=f"{drug}_m")
        allowed = st.multiselect(
            f"{drug} — allowed conclusions",
            drug_summary_df[col].dropna().unique(),
            key=f"{drug}_c"
        )
        interp = st.selectbox(
            f"{drug} — Final Interpreter",
            ["Both", "DR Estimator", "WHO catalogue"],
            key=f"{drug}_i"
        )

        # Filter by drug-level conclusion
        samples = set(drug_summary_df.loc[drug_summary_df[col].isin(allowed), "Sample"])
        if interp != "Both":
            def get_int(c):
                return "DR Estimator" if c in ["High probability", "Moderate probability", "Low probability"] else "WHO catalogue"
            mask = drug_summary_df[col].apply(get_int) == interp
            samples &= set(drug_summary_df.loc[mask, "Sample"])
        if sel_methods:
            m_samps = set(
                variant_df[
                    (variant_df["Drug"] == drug) &
                    (variant_df["Method"].isin(sel_methods))
                ]["Sample"]
            )
            samples &= m_samps

        filtered_samples &= samples

# ─── Sidebar: Variant-Level Resistance Conclusions ────────────────────
with st.sidebar.expander("🧬 Variant-Level Resistance Conclusions"):
    methods_v = sorted(variant_df["Method"].dropna().unique())
    sel_methods_v = st.multiselect("Method", methods_v, key="vm_m")
    sel_interp_v = st.selectbox("Variant Interpreter", ["Both", "DR Estimator", "WHO catalogue"], key="vm_i")
    drugs_v = sorted(variant_df["Drug"].dropna().unique())
    sel_drugs_v = st.multiselect("Drugs to filter", drugs_v, key="vm_d")

    for drug in sel_drugs_v:
        concls = variant_df.loc[variant_df["Drug"] == drug, "Conclusion_Clean"].dropna().unique().tolist()
        allowed = st.multiselect(f"{drug} — allowed variant conclusions", concls, key=f"{drug}_vc")

        df_sub = variant_df.copy()
        samp = set(
            df_sub[
                (df_sub["Drug"] == drug) &
                (df_sub["Conclusion_Clean"].isin(allowed))
            ]["Sample"]
        )
        if sel_methods_v:
            samp &= set(df_sub[df_sub["Method"].isin(sel_methods_v)]["Sample"])
        if sel_interp_v != "Both":
            df_int = df_sub[df_sub["Drug"] == drug][["Sample", "Comments"]].copy()
            df_int["Interpreter"] = df_int["Comments"].apply(
                lambda x: "DR Estimator" if pd.notna(x) and x != "" else "WHO catalogue"
            )
            samp &= set(df_int.loc[df_int["Interpreter"] == sel_interp_v, "Sample"])

        filtered_samples &= samp

# ─── Sidebar: DR-Mono Profiles ────────────────────────────────────────
with st.sidebar.expander("🧩 DR Profile Type"):
    st.markdown("Filter samples matching specific resistance profiles.")
    # pivot on the numeric rank computed offline
    rank_matrix = variant_df.pivot_table(
        index="Sample", columns="Drug", values="Conclusion_Rank",
        aggfunc="max", fill_value=0
    )

    if st.checkbox("RR-Mono (rifampicin High+ only, others Low/S)", key="rr"):
        if "rifampicin" in rank_matrix.columns:
            allowed_high = ["rifampicin", "rifabutin"]
            rr_samps = rank_matrix[
                (rank_matrix["rifampicin"] >= 5) &
                (rank_matrix.drop(columns=allowed_high, errors="ignore") <= 3).all(axis=1)
            ].index
            filtered_samples &= set(rr_samps)

    if st.checkbox("FQ-resistant (levofloxacin or moxifloxacin High+)", key="fq"):
        fq_samps = rank_matrix[
            (rank_matrix.get("levofloxacin", 0) >= 5) |
            (rank_matrix.get("moxifloxacin", 0) >= 5)
        ].index
        filtered_samples &= set(fq_samps)

    if st.checkbox("BPaL-resistant (bedaquiline, pretomanid, linezolid High+)", key="bpal"):
        bpal_samps = rank_matrix[
            (rank_matrix.get("bedaquiline", 0) >= 5) |
            (rank_matrix.get("pretomanid", 0) >= 5) |
            (rank_matrix.get("linezolid", 0) >= 5)
        ].index
        filtered_samples &= set(bpal_samps)

# ─── Sidebar: DR Estimator Module Filter ──────────────────────────────
with st.sidebar.expander("🧪 DR Estimator Module Filter"):
    prefixes = sorted(variant_df["Comments"].dropna().apply(lambda x: x.split(" -", 1)[0].strip()).unique())
    sel_pref = st.multiselect("Comment Prefix (Global)", prefixes, key="gp")
    if sel_pref:
        match = set()
        for p in sel_pref:
            match |= set(variant_df[variant_df["Comments"].str.startswith(p + " -", na=False)]["Sample"])
        filtered_samples &= match

# ─── Sidebar: Variant Text / Regex Search ─────────────────────────────
with st.sidebar.expander("🔎 Variant Text / Regex Search"):
    st.caption("Search in the Variant column. Use * as a wildcard (e.g., embBp*60*), or a full regex (e.g., embB.*p\\.[A-Za-z]{3}60[A-Za-z]{3}).")

    patt = st.text_input("Variant contains (wildcard * or regex):", key="variant_regex_input")
    use_wildcards = st.checkbox("Treat * as wildcard", value=True, key="variant_use_wildcards")
    case_insensitive = st.checkbox("Case-insensitive", value=True, key="variant_case")
    exact_pos_numbers = st.checkbox("Match numbers as exact positions", value=True, key="variant_exact_positions")

    def _enforce_number_boundaries(expr: str) -> str:
        """
        Wrap every digit-run with (?<!\\d) and (?!\\d) so numbers match whole positions only.
        Example: '60' -> '(?<!\\d)60(?!\\d)' so it won't match '1602'.
        """
        def _wrap(m: re.Match) -> str:
            num = m.group(0)
            return rf"(?<!\d){num}(?!\d)"
        return re.sub(r"\d+", _wrap, expr)

    if patt:
        # Translate simple wildcards into regex if requested
        regex = patt.replace("*", ".*") if use_wildcards else patt

        # If user wants exact position numbers, protect every digit-run
        if exact_pos_numbers:
            regex = _enforce_number_boundaries(regex)

        try:
            flags = re.IGNORECASE if case_insensitive else 0
            mask = variant_df["Variant"].astype(str).str.contains(regex, regex=True, flags=flags, na=False)
            samp = set(variant_df.loc[mask, "Sample"])
            # AND with your existing filters (switch to |= for OR logic)
            filtered_samples &= samp
            st.write(f"Matched {len(samp)} sample(s) in Variant.")
        except re.error as e:
            st.error(f"Invalid regex: {e}")

# ─── Sidebar: Low-Frequency High-Impact Variant Filter (selected-drug only) ────
with st.sidebar.expander("📉 Low-Frequency High-Impact Variant Filter"):
    enable_lfhi = st.checkbox("Enable filter", value=False, key="lfhi_enable")
    st.caption(
        "Keep samples where, for the selected drug(s), low-frequency variant(s) "
        "(< threshold) elevate the drug to resistant (R / High / Very High). "
        "Exclude any sample that also has resistant low-frequency variants in other drugs."
    )

    freq_thresh = st.slider("Frequency threshold (%)", 0.0, 100.0, 25.0, 0.5, key="lfhi_freq_thresh")
    drugs_list = sorted(variant_df["Drug"].dropna().unique())
    sel_drugs_hi = st.multiselect("Select drug(s) of interest", drugs_list, key="lfhi_drugs_required")

    if enable_lfhi:
        if not sel_drugs_hi:
            st.warning("Select at least one drug to apply this filter.")
        else:
            df = variant_df.copy()

            # ----- Ensure numeric frequency -----
            if "Numeric_Frequency" in df.columns:
                FREQ_COL = "Numeric_Frequency"
            elif "Frequency" in df.columns:
                # parse '100%' -> 100.0; '2%' -> 2.0
                df = df.copy()
                df["Frequency"] = df["Frequency"].astype(str).str.replace("%", "", regex=False)
                df["Frequency"] = pd.to_numeric(df["Frequency"], errors="coerce")
                FREQ_COL = "Frequency"
            else:
                st.error("No frequency column found (need 'Numeric_Frequency' or 'Frequency').")
                FREQ_COL = None

            # ----- Ensure rank (numeric) -----
            RANK_COL = None
            if "Conclusion_Rank" in df.columns:
                RANK_COL = "Conclusion_Rank"
            else:
                # fall back to mapping textual interpretation
                txt_col = None
                for c in ["Conclusion_Clean", "Resistance interpretation"]:
                    if c in df.columns:
                        txt_col = c
                        break
                rank_map = {
                    "Very high probability": 5,
                    "High probability": 4,
                    "Moderate probability": 3,
                    "Low probability": 2,
                    "Very low probability": 1,
                    "S": 0, "Susceptible": 0, "R": 5, "Unknown": -1
                }
                if txt_col is not None:
                    df["__RankTmp__"] = df[txt_col].map(rank_map)
                    RANK_COL = "__RankTmp__"
                else:
                    st.error("No rank column found (need 'Conclusion_Rank' or a textual interpretation column).")

            if FREQ_COL and RANK_COL:
                # -------- Step 1: dependency for selected drug(s) only --------
                df_sel = df[df["Drug"].isin(sel_drugs_hi)].copy()

                # Full max rank with all variants
                full_max = (
                    df_sel.groupby(["Sample", "Drug"])[RANK_COL]
                    .max()
                    .rename("FullMaxRank")
                    .reset_index()
                )

                # Max rank after removing low-frequency (< threshold)
                df_sel_no_low = df_sel[df_sel[FREQ_COL] >= freq_thresh].copy()
                no_low_max = (
                    df_sel_no_low.groupby(["Sample", "Drug"])[RANK_COL]
                    .max()
                    .rename("NoLowMaxRank")
                    .reset_index()
                )

                dep = full_max.merge(no_low_max, on=["Sample", "Drug"], how="left")
                dep["NoLowMaxRank"] = dep["NoLowMaxRank"].fillna(0)

                # Resistant = rank ≥ 4 (R / High / Very High)
                dep["FullIsResistant"] = dep["FullMaxRank"] >= 4
                dep["NoLowIsResistant"] = dep["NoLowMaxRank"] >= 4

                # Selected-drug dependency: becomes non-resistant if low-freq are removed
                dep["SelectedDrugDependsOnLow"] = dep["FullIsResistant"] & ~dep["NoLowIsResistant"]

                # Samples that pass step 1 (at least one selected drug shows dependency)
                samples_step1 = set(dep.loc[dep["SelectedDrugDependsOnLow"], "Sample"])

                # -------- Step 2: exclude if any OTHER drug has low-freq resistant variant --------
                df_other = df[~df["Drug"].isin(sel_drugs_hi)].copy()
                df_other_low = df_other[df_other[FREQ_COL] < freq_thresh]
                samples_with_other_low_resistant = set(
                    df_other_low.loc[df_other_low[RANK_COL] >= 4, "Sample"]
                )

                keep_samples = samples_step1 - samples_with_other_low_resistant

                # Diagnostics
                st.caption(
                    f"Step1 matched samples: {len(samples_step1)} • "
                    f"Excluded (other-drug low-freq resistant): {len(samples_with_other_low_resistant)} • "
                    f"Kept: {len(keep_samples)}"
                )

                # Apply to global filter set
                filtered_samples &= keep_samples
                
# ─── Sidebar: Gene + Frequency Filters ───────────────────────────────
with st.sidebar.expander("📊 Gene + Frequency Filters"):
    genes = sorted(variant_df["Gene"].dropna().unique())
    n = st.number_input("Number of Gene-Frequency Filters", 0, 10, step=1)
    for i in range(int(n)):
        gene = st.selectbox(f"Gene {i+1}", genes, key=f"g{i}")
        fmin, fmax = st.slider(f"Frequency for {gene} (%)", 0.0, 100.0, (20.0, 100.0), 0.5, key=f"f{i}")
        methods_g = sorted(variant_df.loc[variant_df["Gene"] == gene, "Method"].dropna().unique())
        sel_m_g = st.multiselect(f"Methods for {gene}", methods_g, key=f"mg{i}")
        prefs = sorted(variant_df.loc[variant_df["Gene"] == gene, "Comments"]
                       .dropna().apply(lambda x: x.split(" -",1)[0].strip()).unique())
        sel_p_g = st.multiselect(f"Prefixes for {gene}", prefs, key=f"pg{i}")

        df_g = variant_df[variant_df["Gene"] == gene].copy()
        df_g = df_g[(df_g["Numeric_Frequency"] >= fmin) & (df_g["Numeric_Frequency"] <= fmax)]
        if sel_m_g:
            df_g = df_g[df_g["Method"].isin(sel_m_g)]
        if sel_p_g:
            df_g = df_g[df_g["Comments"].apply(lambda x: isinstance(x, str) and any(x.startswith(p) for p in sel_p_g))]
        filtered_samples &= set(df_g["Sample"])

# ─── Output ──────────────────────────────────────────────────────────
final = sorted(filtered_samples)
st.markdown("### 🧾 Matching Samples")
st.write(final)

# CSV download
df_out = pd.DataFrame(final, columns=["Sample"])
st.download_button(
    "📄 Download Sample List (CSV)",
    df_out.to_csv(index=False),
    file_name="matching_samples.csv",
    mime="text/csv"
)

