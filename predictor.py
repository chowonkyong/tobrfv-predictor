"""ToBRFV cluster predictor core. No dependencies beyond the standard library.

Cohort: 520 sequence-verified complete genomes. Clusters C1-C16 were defined
in the manuscript at 99.5% genome identity (C1 = 439 genomes). A query is
assigned to the cluster of its nearest reference genome when the best-offset
ungapped identity over the overlapping interval is at least 99.5%; otherwise
it is reported as no cluster at 99.5% identity, with the nearest genomes
shown. Canonical 6-mer centroid scores per cluster are auxiliary evidence.
"""
import csv, glob, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
MODEL = json.load(open(os.path.join(HERE, "model.json")))
IDX = {k: i for i, k in enumerate(MODEL["kmers"])}
COMP = str.maketrans("ACGTN", "TGCAN")


def clean(text):
    lines = [l for l in text.splitlines() if not l.startswith(">")]
    s = "".join(lines).upper().replace("U", "T").replace("-", "")
    return "".join(c if c in "ACGT" else "N" for c in s if c.isalpha())


def parse_fasta(text):
    records, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                records.append((name, clean("\n".join(buf))))
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if name is not None:
        records.append((name, clean("\n".join(buf))))
    if not records and text.strip():
        records = [("query", clean(text))]
    return [(n, s) for n, s in records if s]


def _canon(k):
    rc = k.translate(COMP)[::-1]
    return k if k < rc else rc


def feats(s):
    v = [0.0] * len(MODEL["kmers"])
    n = 0
    for i in range(len(s) - 5):
        k = s[i:i + 6]
        if "N" in k:
            continue
        j = IDX.get(_canon(k))
        if j is not None:
            v[j] += 1
            n += 1
    if n == 0:
        return v
    v = [math.sqrt(x / n) for x in v]
    norm = math.sqrt(sum(x * x for x in v)) or 1.0
    return [x / norm for x in v]


_REFS = None


def references():
    global _REFS
    if _REFS is not None:
        return _REFS
    meta = {}
    with open(os.path.join(HERE, "reference_metadata.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["accession"]] = r
    refs = []
    for path in sorted(glob.glob(os.path.join(HERE, "reference_genomes_*.fasta"))):
        for name, seq in parse_fasta(open(path).read()):
            m = meta.get(name, {})
            refs.append({"accession": name, "seq": seq, "feats": feats(seq),
                         "cluster": m.get("cluster", ""), "country": m.get("country", ""),
                         "host": m.get("host", ""), "year": m.get("year", "")})
    _REFS = refs
    return refs


def best_identity(query, ref):
    """Best-offset ungapped identity over the overlapping interval, both strands."""
    best = (0.0, 0)
    for q in (query, query.translate(COMP)[::-1]):
        # anchor offsets from shared 15-mers to avoid an O(n^2) scan
        anchors = {}
        for i in range(len(ref) - 14):
            anchors.setdefault(ref[i:i + 15], []).append(i)
        offsets = {0}
        for i in range(0, len(q) - 14, 7):
            for j in anchors.get(q[i:i + 15], []):
                offsets.add(j - i)
        for off in offsets:
            lo, hi = max(0, off), min(len(ref), off + len(q))
            if hi - lo < 100:
                continue
            matches = sum(1 for p in range(lo, hi)
                          if ref[p] == q[p - off] and ref[p] != "N")
            ident = matches / (hi - lo)
            if ident > best[0]:
                best = (ident, hi - lo)
    return best


def completeness(s):
    expected = MODEL["genome_length"]
    amb = s.count("N")
    frac = len(s) / expected
    if frac >= 0.95 and amb / max(len(s), 1) < 0.01:
        verdict = "complete genome"
    elif frac >= 0.5:
        verdict = "partial genome; cluster call is provisional"
    else:
        verdict = "fragment; cluster call is provisional"
    return {"length": len(s), "expected_length": expected,
            "length_fraction": round(frac, 4), "ambiguous_bases": amb,
            "verdict": verdict}


def predict(name, s):
    v = feats(s)
    refs = references()
    scored = sorted(refs, key=lambda r: -sum(a * b for a, b in zip(v, r["feats"])))[:20]
    nearest = []
    for r in scored:
        ident, overlap = best_identity(s, r["seq"])
        nearest.append({"accession": r["accession"], "cluster": r["cluster"],
                        "country": r["country"], "host": r["host"], "year": r["year"],
                        "identity": round(ident, 4), "overlap_nt": overlap})
    nearest.sort(key=lambda x: -x["identity"])
    nearest = nearest[:5]
    threshold = MODEL["cluster_identity_threshold"]
    top = nearest[0] if nearest else None
    if top and top["identity"] >= threshold:
        cluster, note = top["cluster"], (
            f"Nearest genome {top['accession']} is {top['identity']:.2%} identical "
            f"over {top['overlap_nt']} nt, at or above the 99.5% cluster threshold.")
    else:
        cluster, note = "no cluster at 99.5% identity", (
            "No reference genome reaches the 99.5% identity cluster threshold; "
            "the query may represent a cluster not present in the 520-genome cohort.")
    centroid = sorted(
        ((c, sum(a * b for a, b in zip(v, MODEL["cluster_centroids"][c])))
         for c in MODEL["clusters"]), key=lambda x: -x[1])[:5]
    country = sorted(
        ((c, sum(a * b for a, b in zip(v, MODEL["country_centroids"][c])))
         for c in MODEL["country_centroids"]), key=lambda x: -x[1])[:5]
    return {"name": name, "cluster": cluster, "cluster_note": note,
            "nearest_genomes": nearest,
            "cluster_centroid_top5": [{"cluster": c, "cosine": round(x, 4)} for c, x in centroid],
            "country_similarity_top5": [{"country": c, "cosine": round(x, 4)} for c, x in country],
            "completeness": completeness(s)}


def predict_records(text):
    return [predict(n, s) for n, s in parse_fasta(text)]


if __name__ == "__main__":
    import sys
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else sys.stdin.read()
    print(json.dumps(predict_records(text), indent=2))
