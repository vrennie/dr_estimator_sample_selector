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

        # 👉 Added: per-drug frequency slider
        fmin, fmax = st.slider(
            f"{drug} — Variant frequency range (%)",
            0.0, 100.0, (0.0, 100.0), 0.5,
            key=f"{drug}_freq"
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

        # 👉 Added: apply per-drug frequency range
        freq_mask = (
            (variant_df["Drug"] == drug)
            & (variant_df["Numeric_Frequency"] >= fmin)
            & (variant_df["Numeric_Frequency"] <= fmax)
        )
        samples &= set(variant_df.loc[freq_mask, "Sample"])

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
    st.caption(
        "Search in the Variant column. Use * as a wildcard (e.g., embBp*60*), "
        "or a full regex (e.g., embB.*p\\.[A-Za-z]{3}60[A-Za-z]{3}). "
        "You can also filter by variant frequency."
    )

    patt = st.text_input("Variant contains (wildcard * or regex):", key="variant_regex_input")
    use_wildcards = st.checkbox("Treat * as wildcard", value=True, key="variant_use_wildcards")
    case_insensitive = st.checkbox("Case-insensitive", value=True, key="variant_case")
    exact_pos_numbers = st.checkbox("Match numbers as exact positions", value=True, key="variant_exact_positions")

    # 👉 Added: frequency filter
    fmin, fmax = st.slider(
        "Variant frequency range (%)",
        0.0, 100.0, (0.0, 100.0), 0.5,
        key="variant_freq_range"
    )

    def _enforce_number_boundaries(expr: str) -> str:
        """Wrap every digit-run with (?<!\\d) and (?!\\d) so numbers match whole positions only."""
        def _wrap(m: re.Match) -> str:
            num = m.group(0)
            return rf"(?<!\d){num}(?!\d)"
        return re.sub(r"\d+", _wrap, expr)

    if patt:
        regex = patt.replace("*", ".*") if use_wildcards else patt
        if exact_pos_numbers:
            regex = _enforce_number_boundaries(regex)

        try:
            flags = re.IGNORECASE if case_insensitive else 0
            # 👉 Updated: apply regex + frequency range together
            mask = (
                variant_df["Variant"].astype(str).str.contains(regex, regex=True, flags=flags, na=False)
                & (variant_df["Numeric_Frequency"] >= fmin)
                & (variant_df["Numeric_Frequency"] <= fmax)
            )
            samp = set(variant_df.loc[mask, "Sample"])
            filtered_samples &= samp
            st.write(f"Matched {len(samp)} sample(s) with variants matching regex and {fmin}–{fmax}% frequency.")
        except re.error as e:
            st.error(f"Invalid regex: {e}")

# ─── Sidebar: Low-Frequency Variant Elevation Filter ───────────────────────────
with st.sidebar.expander("📉 Low-Frequency Variant Elevation Filter"):
    enable = st.checkbox("Enable filter", value=False, key="lf_enable")
    st.caption(
        "Keep samples where removing low-frequency variants (15 – 45 %) would drop the "
        "drug conclusion from Resistant / High / Very High to a lower level."
    )

    drugs_list = sorted(variant_df["Drug"].dropna().unique())
    sel_drugs = st.multiselect("Drug(s) of interest", drugs_list, key="lf_drugs")

    if enable and sel_drugs:
        df = variant_df.copy()

        # Map textual conclusions to numeric ranks
        rank_map = {
            "Very high probability": 5,
            "High probability": 4,
            "Moderate probability": 3,
            "Low probability": 2,
            "Very low probability": 1,
            "S": 0,
            "Susceptible": 0,
            "R": 5,
            "Unknown": -1,
        }
        df["Rank"] = df["Conclusion_Clean"].map(rank_map).fillna(df.get("Conclusion_Rank", 0))

        # Define low-frequency band
        fmin, fmax = 15.0, 45.0

        # Only evaluate selected drugs
        df_sel = df[df["Drug"].isin(sel_drugs)]

        # Max rank with all variants
        full_max = (
            df_sel.groupby(["Sample", "Drug"])["Rank"].max()
            .rename("FullMaxRank")
            .reset_index()
        )

        # Max rank without low-frequency variants (outside 3–25 % band)
        df_no_low = df_sel[(df_sel["Numeric_Frequency"] < fmin) | (df_sel["Numeric_Frequency"] > fmax)]
        no_low_max = (
            df_no_low.groupby(["Sample", "Drug"])["Rank"].max()
            .rename("NoLowMaxRank")
            .reset_index()
        )

        # Merge and compare
        merged = full_max.merge(no_low_max, on=["Sample", "Drug"], how="left").fillna(0)

        # Identify cases where removing 3–25 % variants downgrades resistance
        merged["FullIsResistant"] = merged["FullMaxRank"] >= 4
        merged["NoLowIsResistant"] = merged["NoLowMaxRank"] >= 4
        merged["MidFreqDrivesResistance"] = merged["FullIsResistant"] & ~merged["NoLowIsResistant"]

        # Keep only samples meeting condition
        keep_samples = set(merged.loc[merged["MidFreqDrivesResistance"], "Sample"])

        filtered_samples &= keep_samples

        st.write(f"✅ {len(keep_samples)} sample(s) where 3–25 % variants elevate "
                 f"resistance for {', '.join(sel_drugs)}.")


# ─── Sidebar: Maximum Unique Variants per Gene ────────────────────────────────
with st.sidebar.expander("🧬 Maximum Unique Variants per Gene"):
    enable_maxvar = st.checkbox("Enable this filter", value=False, key="enable_maxvar_filter")

    if enable_maxvar:
        st.caption(
            "Keep samples with ≤ specified number of unique variants per selected gene, "
            "optionally filtered by frequency, module, drug, and interpreter source."
        )

    genes = sorted(variant_df["Gene"].dropna().unique())
    sel_genes = st.multiselect("Select gene(s)", genes, key="maxvar_genes")

    drugs = sorted(variant_df["Drug"].dropna().unique())
    sel_drugs = st.multiselect("Select drug(s)", drugs, key="maxvar_drugs")

    max_vars = st.number_input(
        "Maximum number of unique variants per gene",
        min_value=1, max_value=20, value=1, step=1, key="maxvar_limit"
    )

    fmin, fmax = st.slider(
        "Variant frequency range (%)",
        0.0, 100.0, (0.0, 100.0), 0.5,
        key="maxvar_freq_range"
    )

    # Module restriction (applied only to selected gene × drug variants)
    modules = sorted(
        variant_df["Comments"]
        .dropna()
        .apply(lambda x: x.split(" -", 1)[0].strip())
        .unique()
    )
    sel_modules = st.multiselect("Require interpretation by module(s)", modules, key="maxvar_modules")

    interp_source = st.selectbox(
        "Include variants interpreted by:",
        ["Both", "DR Estimator", "WHO catalogue"],
        key="maxvar_interp"
    )

    if sel_genes:
        # Base filter by gene and frequency
        df_sub = variant_df[
            (variant_df["Gene"].isin(sel_genes))
            & (variant_df["Numeric_Frequency"] >= fmin)
            & (variant_df["Numeric_Frequency"] <= fmax)
        ].copy()

        # Restrict to selected drugs
        if sel_drugs:
            df_sub = df_sub[df_sub["Drug"].isin(sel_drugs)]

        # Interpreter filter (DR Estimator vs WHO)
        if interp_source != "Both":
            df_sub["Interpreter"] = df_sub["Comments"].apply(
                lambda x: "DR Estimator" if isinstance(x, str) and x.strip() != "" else "WHO catalogue"
            )
            df_sub = df_sub[df_sub["Interpreter"] == interp_source]

        # ✅ Apply module restriction only to rows matching both gene and drug
        if sel_modules:
            df_sub = df_sub[
                df_sub.apply(
                    lambda r: any(
                        isinstance(r["Comments"], str)
                        and r["Gene"] in sel_genes
                        and r["Drug"] in sel_drugs
                        and r["Comments"]
                        .strip()
                        .lower()
                        .replace("\u00a0", " ")
                        .startswith(m.strip().lower() + " -")
                        for m in sel_modules
                    ),
                    axis=1,
                )
            ]

        # Count unique variants per sample per gene
        gene_variant_counts = (
            df_sub.groupby(["Sample", "Gene"])["Variant"]
            .nunique()
            .reset_index(name="UniqueVariantCount")
        )

        good_samples = (
            gene_variant_counts.groupby("Sample")["UniqueVariantCount"]
            .max()
            .loc[lambda x: x <= max_vars]
            .index
        )

        filtered_samples &= set(good_samples)

        st.write(
            f"✅ {len(good_samples)} sample(s) kept with ≤{max_vars} unique variant(s) "
            f"per selected gene in {fmin}–{fmax}% frequency range"
        )

import re, unicodedata

# ─── Sidebar: Test Filter for Gene + Drug + Module ─────────────────────────────
import re, unicodedata

with st.sidebar.expander("🧬 Test: Gene + Drug + Module (debug)"):
    enable_test = st.checkbox("Enable this filter", value=False, key="enable_gdm_filter")

    if enable_test:
        st.caption(
            "Show samples where a selected Gene–Drug combination is interpreted "
            "by a chosen DREstimator Module (from the Comments column)."
        )

        # Gene and drug selectors
        genes = sorted(variant_df["Gene"].dropna().unique())
        sel_gene = st.selectbox("Select Gene", genes, key="gdm_gene")

        drugs = sorted(variant_df["Drug"].dropna().unique())
        sel_drug = st.selectbox("Select Drug", drugs, key="gdm_drug")

        # Module list extracted from Comments
        modules = sorted(
            variant_df["Comments"]
            .dropna()
            .apply(lambda x: str(x).split(" -", 1)[0].strip())
            .unique()
        )
        sel_module = st.selectbox("Select Module", modules, key="gdm_module")

        show_debug = st.checkbox("Show preview table", value=True, key="gdm_debug")

        if sel_gene and sel_drug and sel_module:
            # Normalize Comments for robust matching
            def norm(text: str) -> str:
                if not isinstance(text, str):
                    return ""
                text = unicodedata.normalize("NFKC", text).replace("\u00a0", " ")
                return text.lower().strip()

            m_norm = norm(sel_module)
            module_re = re.compile(rf"^{re.escape(m_norm)}\b")

            # Filter variants matching the selected gene, drug, and module
            df_sub = variant_df[
                (variant_df["Gene"] == sel_gene)
                & (variant_df["Drug"] == sel_drug)
                & (
                    variant_df["Comments"].apply(
                        lambda c: isinstance(c, str) and module_re.match(norm(c))
                    )
                )
            ].copy()

            matched_samples = set(df_sub["Sample"])
            filtered_samples &= matched_samples

            st.write(
                f"✅ {len(matched_samples)} sample(s) found with "
                f"{sel_gene}–{sel_drug} interpreted by {sel_module}."
            )

            if show_debug and not df_sub.empty:
                st.dataframe(df_sub[["Sample", "Gene", "Drug", "Variant", "Comments"]])

                # 👉 Full table download
                csv_bytes = df_sub.to_csv(index=False).encode("utf-8")
                st.download_button(
                    label="📄 Download full results (CSV)",
                    data=csv_bytes,
                    file_name=f"{sel_gene}_{sel_drug}_{sel_module.replace(' ', '_')}_variants.csv",
                    mime="text/csv",
                )
            elif show_debug:
                st.info("No matching variants found for this combination.")
                
        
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

# ─── Sidebar: Combined Variant Search ─────────────────────────────────
with st.sidebar.expander("🧬 Combined Variant Search"):
    st.caption(
        "Find samples with multiple gene/variant conditions. Each condition "
        "can match a variant type or one or more specific variants. "
        "All conditions must occur in the same sample."
    )
    enable_combo = st.checkbox("Enable combination search", key="combo_enable")

    if enable_combo:
        n_conditions = st.number_input(
            "Number of conditions", min_value=2, max_value=8,
            value=2, step=1, key="combo_n"
        )
        available_genes = sorted(
            variant_df["Gene"].dropna().astype(str).unique(),
            key=str.casefold
        )
        combination_matches = []
        condition_details = []
        configured = True

        for i in range(int(n_conditions)):
            st.markdown(f"**Condition {i + 1}**")
            if not available_genes:
                configured = False
                st.warning("No genes are available in the variant dataset.")
                break
            gene_index = 0
            gene = st.selectbox(
                f"Gene {i + 1}", available_genes,
                index=gene_index, key=f"combo_gene_{i}"
            )
            match_mode = st.radio(
                f"Match by {i + 1}",
                ["Variant type", "Specific variant"],
                horizontal=True, key=f"combo_mode_{i}"
            )
            gene_rows = variant_df[
                variant_df["Gene"].astype("string").str.casefold()
                == gene.casefold()
            ]
            if match_mode == "Variant type":
                options = sorted(
                    gene_rows["Type"].dropna().astype(str).unique(),
                    key=str.casefold
                )
                selected = st.multiselect(
                    f"Type(s) in {gene}", options, key=f"combo_types_{i}"
                )
                matched_rows = gene_rows[
                    gene_rows["Type"].astype("string").isin(selected)
                ]
            else:
                options = sorted(
                    gene_rows["Variant"].dropna().astype(str).unique(),
                    key=str.casefold
                )
                selected = st.multiselect(
                    f"Variant(s) in {gene}",
                    options,
                    format_func=lambda value, g=gene:
                        value[len(g) + 1:]
                        if value.casefold().startswith(g.casefold() + "_")
                        else value,
                    key=f"combo_variants_{i}"
                )
                matched_rows = gene_rows[
                    gene_rows["Variant"].astype("string").isin(selected)
                ]

            if not selected:
                configured = False
            else:
                combination_matches.append(set(matched_rows["Sample"].dropna()))
                condition_details.append(matched_rows)

        if configured and len(combination_matches) == int(n_conditions):
            matched_samples = set.intersection(*combination_matches)
            filtered_samples &= matched_samples
            st.success(f"{len(matched_samples)} sample(s) meet all conditions.")
            with st.expander("View matching variants"):
                if matched_samples:
                    matched_variants = pd.concat(condition_details)
                    matched_variants = matched_variants[
                        matched_variants["Sample"].isin(matched_samples)
                    ].drop_duplicates()
                    display_columns = [
                        col for col in
                        ["Sample", "Gene", "Variant", "Type", "Numeric_Frequency"]
                        if col in matched_variants.columns
                    ]
                    st.dataframe(
                        matched_variants[display_columns]
                        .sort_values(["Sample", "Gene", "Variant"]),
                        use_container_width=True
                    )
                else:
                    st.info("No sample contains all requested conditions.")
        else:
            st.info("Select at least one type or variant for every condition to search.")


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
