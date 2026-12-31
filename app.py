"""ToBRFV Cluster Predictor - Streamlit app.

Run locally:   streamlit run app.py
Deploy:        Streamlit Community Cloud (main file: app.py)
Cohort:        520 sequence-verified complete genomes; clusters C1-C16 at
               99.5% genome identity. No deep-learning weights are needed.
"""
import csv
import io
import json
import os

import streamlit as st

from predictor import MODEL, predict_records

st.set_page_config(page_title="ToBRFV Cluster Predictor", page_icon="🍅", layout="wide")
st.title("ToBRFV Cluster Predictor")
st.markdown(
    "Cluster assignment for *Tomato brown rugose fruit virus* (ToBRFV) from a "
    "nucleotide sequence, for quarantine and epidemiological investigation. "
    "Paste a new genome and the tool reports its cluster (C1-C16, defined at "
    "99.5% genome identity in a 520-genome cohort), the five nearest reference "
    "genomes, a completeness check and similarity to country groups. "
    "Fragment calls are provisional."
)

with st.sidebar:
    st.header("About")
    st.markdown(
        "**How it works.** The query is compared with all 520 reference "
        "genomes. It takes the cluster of its nearest genome when identity "
        "over the overlapping interval is at least 99.5%, the same threshold "
        "used to define the clusters. Below that threshold the tool says so "
        "instead of forcing a call.\n\n"
        "**Country similarity** is a 6-mer profile comparison, not evidence "
        "of geographic origin or introduction route."
    )

EXAMPLES = {}
_example_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "examples", "example_sequences.fasta")
if os.path.exists(_example_path):
    _name, _seq = None, []
    with open(_example_path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if _name:
                    EXAMPLES[_name] = "".join(_seq)
                _name, _seq = line[1:], []
            elif line:
                _seq.append(line)
    if _name:
        EXAMPLES[_name] = "".join(_seq)

example = st.selectbox(
    "Load an example (cohort genome)", ["(none)"] + list(EXAMPLES),
)
default = ""
if example != "(none)":
    default = f">{example}\n{EXAMPLES[example]}"

uploaded = st.file_uploader("Upload a FASTA file", type=["fasta", "fa", "txt"])
text = st.text_area("Or paste FASTA sequence(s)", value=default, height=220,
                    placeholder=">new_isolate\nATG...")
if uploaded is not None:
    text = uploaded.read().decode("utf-8", "ignore")

if st.button("Predict") and text.strip():
    results = predict_records(text)
    for r in results:
        st.subheader(r["name"])
        st.metric("Cluster", r["cluster"])
        st.caption(r["cluster_note"])
        st.markdown("**Nearest reference genomes**")
        st.table(r["nearest_genomes"])
        c1, c2, c3 = st.columns(3)
        with c1:
            st.markdown("**Completeness**")
            st.json(r["completeness"])
        with c2:
            st.markdown("**Cluster centroid similarity**")
            st.table(r["cluster_centroid_top5"])
        with c3:
            st.markdown("**Country similarity** (not origin)")
            st.table(r["country_similarity_top5"])
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t")
    w.writerow(["name", "cluster", "nearest_accession", "nearest_identity",
                "length", "verdict"])
    for r in results:
        top = r["nearest_genomes"][0] if r["nearest_genomes"] else {}
        w.writerow([r["name"], r["cluster"], top.get("accession", ""),
                    top.get("identity", ""), r["completeness"]["length"],
                    r["completeness"]["verdict"]])
    st.download_button("Download TSV", buf.getvalue(), "tobrfv_prediction.tsv")
    st.download_button("Download JSON", json.dumps(results, indent=2),
                       "tobrfv_prediction.json")
