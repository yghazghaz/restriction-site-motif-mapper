"""Command line interface + TXT / CSV / JSON export.

Owner: Ahmed Tarek (Mapping & Cutting).

Example:
    python3 main.py --fasta data/sample_genes.fasta --motifs data/enzymes.csv \
        --compare EcoRI BamHI --verify
"""
import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Dict, List

from .motifs import Motif, load_motifs, parse_custom_motif
from . import sequence_io
from .mapping import (
    DigestResult,
    compare_enzymes,
    digest,
    render_map,
    verify_digest,
)


def read_records(path: str):
    """Adapter to src/sequence_io.py (Anas). Returns [(name, sequence), ...].
    If his FASTA reader has another name, change only this function."""
    recs = sequence_io.read_fasta(path)
    out = []
    for r in recs:
        if isinstance(r, tuple):
            out.append((r[0], r[1]))
        else:
            out.append((r.name, r.sequence))
    return out


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="restriction-site-motif-mapper",
        description="Map restriction sites / motifs on DNA and compute digest fragments.",
    )
    p.add_argument("--fasta", required=True, help="FASTA file (one or more sequences)")
    p.add_argument("--motifs", required=True, help="Enzyme table (.csv or .json)")
    p.add_argument("--enzymes", nargs="+", metavar="NAME",
                   help="Only use these enzymes from the table (default: all)")
    p.add_argument("--custom", action="append", default=[], metavar="NAME:SEQ:CUT",
                   help="Custom motif, e.g. EcoRI:GAATTC:1 (can be repeated)")
    p.add_argument("--compare", nargs=2, metavar=("ENZ1", "ENZ2"),
                   help="Compare two enzymes: each alone and both together")
    p.add_argument("--out-dir", default="outputs", help="Output folder (default: outputs)")
    p.add_argument("--formats", nargs="+", choices=["txt", "csv", "json"],
                   default=["txt", "csv", "json"], help="Export formats")
    p.add_argument("--verify", action="store_true",
                   help="Run independent checks on every result")
    p.add_argument("--width", type=int, default=60, help="Width of the text map")
    return p


def _pick(motifs: List[Motif], name: str) -> Motif:
    for m in motifs:
        if m.name.lower() == name.lower():
            return m
    raise ValueError(f"Enzyme '{name}' not found. Available: {', '.join(m.name for m in motifs)}")


def run(args) -> Dict:
    motifs = load_motifs(args.motifs)
    motifs += [parse_custom_motif(s) for s in args.custom]
    if args.enzymes:
        motifs = [_pick(motifs, n) for n in args.enzymes]

    records = read_records(args.fasta)
    if not records:
        raise ValueError(f"No sequences found in {args.fasta}")

    results = []
    for idx, (name, seq) in enumerate(records, 1):
        entry = {"index": idx, "name": name, "length": len(seq), "digests": [], "map": ""}

        # one digest per enzyme (enzymes with no cut offset give no cuts)
        for mo in motifs:
            res = digest(seq, [mo], mo.name)
            if args.verify:
                verify_digest(seq, [mo], res)
            entry["digests"].append(("single", res))

        if args.compare:
            a, b = (_pick(motifs, n) for n in args.compare)
            for label, res in compare_enzymes(seq, a, b).items():
                if args.verify:
                    verify_digest(seq, [a, b], res)
                entry["digests"].append(("compare", res))
            both = entry["digests"][-1][1]
            entry["map"] = render_map(len(seq), both.cuts, args.width)
        else:
            full = digest(seq, motifs, "all")
            if args.verify:
                verify_digest(seq, motifs, full)
            entry["map"] = render_map(len(seq), full.cuts, args.width)
        results.append(entry)
    return {"results": results}


# ------------------------------- export ------------------------------------
def _rows(report):
    for e in report["results"]:
        for kind, d in e["digests"]:
            yield {
                "sequence_index": e["index"],
                "sequence_name": e["name"],
                "sequence_length": e["length"],
                "kind": kind,
                "enzymes": d.label,
                "n_cuts": len(d.cuts),
                "cut_positions": ";".join(str(c.position) for c in d.cuts),
                "n_fragments": len(d.fragments),
                "fragment_lengths": ";".join(map(str, d.fragments)),
            }


def write_txt(report, path: Path) -> None:
    lines = []
    for e in report["results"]:
        lines += [f"=== Sequence {e['index']}: {e['name']} (length {e['length']}) ===", "", e["map"], ""]
        for kind, d in e["digests"]:
            frags = ", ".join(map(str, d.fragments))
            lines.append(f"[{kind}] {d.label}: {len(d.cuts)} cut(s) -> fragments: {frags}")
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def write_csv(report, path: Path) -> None:
    rows = list(_rows(report))
    fields = ["sequence_index", "sequence_name", "sequence_length", "kind", "enzymes",
              "n_cuts", "cut_positions", "n_fragments", "fragment_lengths"]
    with path.open("w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def write_json(report, path: Path) -> None:
    data = []
    for e in report["results"]:
        data.append({
            "index": e["index"], "name": e["name"], "length": e["length"],
            "digests": [
                {
                    "kind": kind, "enzymes": d.label,
                    "cuts": [{"position": c.position, "enzyme": c.enzyme,
                              "site_start": c.site_start, "strand": c.strand} for c in d.cuts],
                    "fragments": d.fragments,
                }
                for kind, d in e["digests"]
            ],
        })
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


WRITERS = {"txt": write_txt, "csv": write_csv, "json": write_json}


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        report = run(args)
    except (ValueError, FileNotFoundError, AssertionError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for fmt in args.formats:
        target = out_dir / f"results.{fmt}"
        WRITERS[fmt](report, target)
        print(f"Wrote {target}")

    for e in report["results"]:
        print(f"\n--- {e['name']} (length {e['length']}) ---")
        print(e["map"])
        for kind, d in e["digests"]:
            if kind == "compare":
                print(f"  {d.label}: fragments {d.fragments}")
    if args.verify:
        print("\nVERIFY OK: fragment lengths sum to sequence length and every cut matches its site.")
    return 0
