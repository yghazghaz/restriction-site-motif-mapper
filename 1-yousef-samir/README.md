# Yousef Samir - Biology & Motif Lead

**Role:** Biology & Motif Lead.

**Files in this folder, uploaded by me:**

- `1-yousef-samir/src/motifs.py`
- `1-yousef-samir/src/__init__.py`
- `1-yousef-samir/data/enzymes.csv`
- `1-yousef-samir/data/enzymes.json`

**What this module does:** it defines the `Motif` type and loads the restriction-enzyme and promoter-motif reference table from CSV or JSON, or from a `NAME:SEQUENCE:CUT_OFFSET` string typed on the command line. It normalizes each sequence, rejects anything outside A/C/G/T, checks that every cut offset falls between 0 and the motif length, and reports whether a site is palindromic and where the enzyme cuts (`G^AATTC`). The table holds 13 entries: eleven cutters from 4 to 8 bp plus two asymmetric promoter motifs.

**Depends on:** `src/sequence_io.py` from the Sequence Developer for `normalize_sequence`, `reverse_complement` and `validate_dna`. `src/__init__.py` is the package entry point and re-exports the other modules, so it imports cleanly only once they are all present.
