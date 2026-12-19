# Islam Walid - Testing & Integration Lead

**Role:** Testing & Integration Lead.

**Files in this folder, uploaded by me:**

- `5-islam-walid/tests/`
- `5-islam-walid/notebooks/`

**What this module does:** it builds the known-answer sequences worked out by hand, the automated unit tests, and the end-to-end command-line verification, then walks through the demo notebook and writes up the failure and limitation analysis: linear versus circular DNA, missing IUPAC ambiguity codes, enzymes that cut outside their recognition site, and wet-lab effects the string matching cannot model.

**Depends on:** every other module, since the tests import the motif loader, the sequence reader, the search functions and the digest mapping, and the integration check runs the full command line.
