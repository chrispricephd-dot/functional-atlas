import streamlit as st
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import yaml

st.title("General Table QC (stub)")

csv_file = st.file_uploader("Upload CSV", type=["csv"])
schema_file = st.file_uploader("Optional: Upload schema (YAML)", type=["yaml","yml"])

def infer_types(df):
    types = {}
    for c in df.columns:
        s = df[c]
        s_num = pd.to_numeric(s, errors="coerce")
        if s_num.isna().mean() <= 0.1:
            s_non_na = s_num.dropna()
            if len(s_non_na) and np.all(np.isfinite(s_non_na)) and np.all(np.equal(np.mod(s_non_na,1),0)):
                types[c] = "integer"
            else:
                types[c] = "number"
            continue
        s_dt = pd.to_datetime(s, errors="coerce", infer_datetime_format=True)
        if s_dt.notna().mean() >= 0.9:
            types[c] = "date"
            continue
        low = set(str(x).strip().lower() for x in s.dropna().unique())
        if low.issubset({"true","false","0","1","yes","no","y","n"}):
            types[c] = "boolean"
            continue
        if s.nunique(dropna=True) <= max(10, int(0.05*len(s))):
            types[c] = "category"
            continue
        types[c] = "string"
    return types

if csv_file is not None:
    df = pd.read_csv(csv_file)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.strip()
    st.write("Preview:", df.head())
    inferred = infer_types(df)
    st.subheader("Inferred types")
    st.write(inferred)

    miss = df.isna().mean().rename("missing_pct").reset_index().rename(columns={"index":"column"})
    st.subheader("Missingness")
    st.dataframe(miss)

    st.subheader("Distributions")
    for c, t in inferred.items():
        if t in {"number","integer"}:
            s = pd.to_numeric(df[c], errors="coerce").dropna()
            if len(s):
                fig = plt.figure()
                plt.hist(s, bins=20)
                plt.xlabel(c); plt.ylabel("count"); plt.title(f"Histogram: {c}")
                st.pyplot(fig)
        elif t in {"category","boolean","string"}:
            s = df[c].fillna("NA")
            counts = s.value_counts().head(30)
            fig = plt.figure()
            counts.plot(kind="bar")
            plt.xlabel(c); plt.ylabel("count"); plt.title(f"Top categories: {c}")
            st.pyplot(fig)

    if schema_file is not None:
        schema = yaml.safe_load(schema_file) or {}
        cols = schema.get("columns",{})
        st.subheader("Schema checks")
        for name, rules in cols.items():
            present = name in df.columns
            status = "OK" if present else "MISSING"
            notes = []
            if present and rules.get("required", False):
                na_pct = df[name].isna().mean()
                if na_pct > 0:
                    notes.append(f"{na_pct:.1%} missing (required)")
            if present and rules.get("unique", False):
                dups = df[name].duplicated().sum()
                if dups > 0:
                    notes.append(f"{dups} duplicates (unique)")
            st.write(name, status, "; ".join(notes))
else:
    st.info("Upload a CSV to begin.")
