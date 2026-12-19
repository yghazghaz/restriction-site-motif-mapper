# Anas - Sequence Developer

**Role:** Sequence Developer.

**Files in this folder, uploaded by me:**

- `2-anas/src/sequence_io.py`

**What this module does:** it reads single- and multi-record FASTA files, normalizes case and whitespace, and validates every base strictly against A/C/G/T instead of silently dropping anything that does not belong. It also provides the complement and reverse-complement helpers used everywhere else, and raises a clear error naming the offending record when a sequence is invalid.

**Depends on:** nothing from the other modules; this is the layer the rest of the package imports.
