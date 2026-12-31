import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from predictor import parse_fasta, predict, predict_records

HERE = os.path.dirname(os.path.abspath(__file__))
text = open(os.path.join(HERE, "..", "examples", "example_sequences.fasta")).read()
results = predict_records(text)
assert len(results) == 2
assert results[0]["cluster"] == "C1", results[0]
assert results[1]["cluster"] == "C2", results[1]
for r in results:
    assert r["nearest_genomes"][0]["identity"] == 1.0
    assert len(r["nearest_genomes"]) == 5
    assert r["completeness"]["verdict"] == "complete genome"
    assert len(r["country_similarity_top5"]) == 5

name, seq = parse_fasta(text)[0]
# reverse complement gives the same call
comp = str.maketrans("ACGTN", "TGCAN")
assert predict("rc", seq.translate(comp)[::-1])["cluster"] == "C1"
# fragment is provisional
frag = predict("frag", seq[:800])
assert "provisional" in frag["completeness"]["verdict"]
# random sequence gets no cluster
import random
random.seed(1)
rand = "".join(random.choice("ACGT") for _ in range(6393))
assert predict("rand", rand)["cluster"] == "no cluster at 99.5% identity"
print("all tests passed")
