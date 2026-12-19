# Restriction Site and Motif Mapping Tool

Introduction to Bioinformatics, Project 2 (Labs 1 and 4: sequence operations and exact matching).

A Python standard-library tool that reads DNA sequences from FASTA files, validates the bases, finds restriction-enzyme recognition sites and custom motifs on both strands (overlapping hits included), reports both 0-based and 1-based coordinates, and predicts single-enzyme and two-enzyme digest fragment maps.

## Team and roles

Each role has its own folder in this repository. A teammate's folder holds their brief, and their code lands there as they push it.

| # | Name | Role | Folder | Files |
| --- | --- | --- | --- | --- |
| 1 | Yousef Samir | Biology & Motif Lead | `1-yousef-samir/` | `src/motifs.py`, `src/__init__.py`, `data/enzymes.csv`, `data/enzymes.json` |
| 2 | Anas | Sequence Developer | `2-anas/` | `src/sequence_io.py` |
| 3 | Yousef Mohamed | Search Developer | `3-yousef-mohamed/` | `src/search.py` |
| 4 | Ahmed Tarek | Mapping Developer | `4-ahmed-tarek/` | `src/mapping.py`, `src/cli.py` |
| 5 | Islam Walid | Testing & Integration Lead | `5-islam-walid/` | `tests/`, `notebooks/` |

## Status

Only the Biology & Motif part is committed at this stage, under `1-yousef-samir/`. The other four folders hold their briefs only, and each module lands as its owner pushes it, so the package does not import end to end yet.

## Running and checking the motif module on its own

The motif module imports its sequence helpers from `src/sequence_io.py` (the Sequence Developer's module), and `src/__init__.py` re-exports every module, so these checks run once the other modules are in place.

Load the enzyme table and print the entries:

```bash
cd 1-yousef-samir
python3 -c "from src.motifs import load_motifs_csv; m = load_motifs_csv('data/enzymes.csv'); print(len(m), [x.name for x in m])"
```

Expected output:

```text
13 ['EcoRI', 'BamHI', 'HindIII', 'EcoRV', 'SmaI', 'PstI', 'AluI', 'HaeIII', 'Sau3AI', 'TaqI', 'NotI', 'Pribnow', 'CAAT_Box']
```

The same table is also available as JSON and loads identically:

```bash
cd 1-yousef-samir
python3 -c "from src.motifs import load_motifs_json; m = load_motifs_json('data/enzymes.json'); print(len(m))"
```

Expected output:

```text
13
```

Parse a custom motif and show its cut position:

```bash
cd 1-yousef-samir
python3 -c "from src.motifs import parse_custom_motif; print(parse_custom_motif('EcoRI:GAATTC:1').formatted_site)"
```

Expected output:

```text
G^AATTC
```

## Coordinates

- 0-based half-open `[start, end)`, as in Python slicing.
- 1-based inclusive `start..end`, as in biology and GenBank notation.
- Reverse-complement hits are mapped back to forward-strand coordinates.
- Predicted fragment lengths always sum to the sequence length.
