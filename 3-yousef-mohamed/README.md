# Yousef Mohamed - Search Developer

**Role:** Search Developer.

**Files in this folder, uploaded by me:**

- `3-yousef-mohamed/src/search.py`

**What this module does:** it implements the naive exact-matching algorithm from scratch, sliding one base at a time so overlapping occurrences are never missed, and searches both the forward and reverse-complement strands. Every hit carries the motif, the strand, the 0-based half-open interval and the 1-based inclusive interval, and an independent verifier re-checks each reported hit against the sequence.

**Depends on:** `src/sequence_io.py` for reverse complement and normalization, and `src/motifs.py` for the `Motif` type.
