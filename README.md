# Restriction Site and Motif Mapping Tool

Introduction to Bioinformatics, Project 2 (Labs 1 and 4: sequence operations and exact matching).

A Python standard-library tool that reads DNA sequences from FASTA files, validates every base, finds restriction-enzyme recognition sites and custom motifs on both strands (overlapping hits included), reports both 0-based and 1-based coordinates, and predicts single-enzyme and two-enzyme digest fragment maps.

## Project structure

```text
.
├── README.md
├── src/
│   ├── __init__.py
│   └── motifs.py
└── data/
    ├── enzymes.csv
    └── enzymes.json
```

## Implemented so far

The biology and motif part: the 13-entry enzyme and motif reference table in both CSV and JSON, and `src/motifs.py`, which loads either format, normalizes and validates every sequence, checks that cut offsets fall inside the motif, and reports whether a site is palindromic and where the enzyme cuts (`G^AATTC`). The remaining modules (sequence reading, searching, digest mapping and the command line) are added by the other team members as they commit.

## Checking the motif module

The module imports its sequence helpers from `src/sequence_io.py` and `src/__init__.py` re-exports every module, so these checks run once the other modules are in place.

Load the enzyme table and print the entries:

```bash
python3 -c "from src.motifs import load_motifs_csv; m = load_motifs_csv('data/enzymes.csv'); print(len(m), [x.name for x in m])"
```

Expected output:

```text
13 ['EcoRI', 'BamHI', 'HindIII', 'EcoRV', 'SmaI', 'PstI', 'AluI', 'HaeIII', 'Sau3AI', 'TaqI', 'NotI', 'Pribnow', 'CAAT_Box']
```

The same table is also available as JSON and loads identically:

```bash
python3 -c "from src.motifs import load_motifs_json; m = load_motifs_json('data/enzymes.json'); print(len(m))"
```

Expected output:

```text
13
```

Parse a custom motif and show its cut position:

```bash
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
