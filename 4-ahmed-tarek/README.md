# Ahmed Tarek - Mapping Developer

**Role:** Mapping Developer.

**Files in this folder, uploaded by me:**

- `4-ahmed-tarek/src/mapping.py`
- `4-ahmed-tarek/src/cli.py`

**What this module does:** it turns cut positions into predicted fragment lengths for a single-enzyme digest, compares two enzymes as Enzyme A, Enzyme B and a double digest, and enforces that the fragments always sum to the sequence length. It formats the ASCII restriction map and comparison report, and the command-line layer parses the arguments and writes the TXT, CSV and JSON outputs.

**Depends on:** `src/search.py` for the hit search, `src/motifs.py` for enzyme definitions and cut offsets, and `src/sequence_io.py` for reading FASTA.
