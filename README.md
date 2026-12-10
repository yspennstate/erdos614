# Erdős Problem 614 for fixed k: orders of growth, the case k=5, and small values

Paper (`erdos614.pdf`, source `erdos614.tex`) by Yitzchak Shmalo. Archived on Zenodo:
https://doi.org/10.5281/zenodo.25072443

## Code

The scripts in `code/` check the facts about small graphs used in the proofs. Each one also runs a control case
that must fail, and prints `ALL PASS` (or the equivalent) when every check holds. Python 3.9 or later.

    pip install -r requirements.txt
    cd code
    python verify_f4.py            # forbidden-family facts, W(2) polarity graph
    python k4_local_check.py       # facts (a)-(e) of the k=4 theorem
    python k4_count_check.py       # the counting in the k=4 theorem
    python k5_bip_lemma_check.py   # k=5 lemmas
    python k5_lemma_contra.py      # k=5 lemmas, contrapositive form
    python fnv_k24_check.py        # remark on the Füredi-Naor-Verstraëte construction

`code/exf.py` is the exhaustive search for the exact values of f(n,k) in the section on small values
(`python exf.py k n T` looks for an F_k-free graph on n vertices with at least T edges). Its outputs are in `data/`.

The checksum files list paths relative to their folders, so check them from inside each folder:

    cd code && shasum -a 256 -c ../SHA256SUMS_code.txt
    cd data && shasum -a 256 -c ../SHA256SUMS_data.txt
