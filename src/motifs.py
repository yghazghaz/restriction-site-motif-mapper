import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from .sequence_io import normalize_sequence, reverse_complement, validate_dna


@dataclass(frozen=True)
class Motif:
    name: str
    sequence: str
    cut_offset: Optional[int] = None
    overhang_type: str = "unspecified"
    notes: str = ""

    def __post_init__(self) -> None:
        seq = normalize_sequence(self.sequence)
        validation = validate_dna(seq)
        if not validation.is_valid:
            raise ValueError(f"Invalid motif '{self.name}': {validation.error_message}")
        object.__setattr__(self, "sequence", seq)
        if self.cut_offset is not None:
            if not (0 <= self.cut_offset <= len(seq)):
                raise ValueError(
                    f"Invalid cut_offset {self.cut_offset} for motif '{self.name}' "
                    f"(must be between 0 and {len(seq)})."
                )

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def is_palindromic(self) -> bool:
        return self.sequence == reverse_complement(self.sequence)

    @property
    def formatted_site(self) -> str:
        if self.cut_offset is None:
            return self.sequence
        return f"{self.sequence[:self.cut_offset]}^{self.sequence[self.cut_offset:]}"


def load_motifs_csv(filepath: str | Path) -> List[Motif]:
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Motif CSV file not found: {path}")

    motifs: List[Motif] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"name", "sequence"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError("Motif CSV must contain 'name' and 'sequence' columns.")

        for row in reader:
            raw_cut = (row.get("cut_offset") or "").strip()
            cut_offset = int(raw_cut) if raw_cut != "" else None
            motifs.append(
                Motif(
                    name=row["name"].strip(),
                    sequence=row["sequence"].strip(),
                    cut_offset=cut_offset,
                    overhang_type=(row.get("overhang_type") or "unspecified").strip(),
                    notes=(row.get("notes") or "").strip(),
                )
            )
    return motifs


def load_motifs_json(filepath: str | Path) -> List[Motif]:
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Motif JSON file not found: {path}")

    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise ValueError("Motif JSON must be a list of motif objects.")

    motifs: List[Motif] = []
    for entry in data:
        cut_val = entry.get("cut_offset")
        motifs.append(
            Motif(
                name=str(entry["name"]).strip(),
                sequence=str(entry["sequence"]).strip(),
                cut_offset=int(cut_val) if cut_val is not None else None,
                overhang_type=str(entry.get("overhang_type", "unspecified")).strip(),
                notes=str(entry.get("notes", "")).strip(),
            )
        )
    return motifs


def load_motifs(filepath: str | Path) -> List[Motif]:
    path = Path(filepath)
    suffix = path.suffix.lower()
    if suffix == ".csv":
        return load_motifs_csv(path)
    if suffix == ".json":
        return load_motifs_json(path)
    raise ValueError(f"Unsupported motif file format: {suffix} (use .csv or .json)")


def parse_custom_motif(spec: str) -> Motif:
    parts = [p.strip() for p in spec.split(":")]
    if len(parts) == 1:
        seq = normalize_sequence(parts[0])
        return Motif(name=f"CUSTOM_{seq}", sequence=seq, cut_offset=None, overhang_type="motif_only")
    if len(parts) == 2:
        name, seq = parts
        return Motif(name=name, sequence=seq, cut_offset=None, overhang_type="motif_only")
    if len(parts) == 3:
        name, seq, cut_str = parts
        cut_offset = int(cut_str) if cut_str != "" else None
        return Motif(name=name, sequence=seq, cut_offset=cut_offset, overhang_type="custom")
    raise ValueError(
        f"Invalid custom motif specification '{spec}'. "
        "Use SEQUENCE, NAME:SEQUENCE, or NAME:SEQUENCE:CUT_OFFSET."
    )
