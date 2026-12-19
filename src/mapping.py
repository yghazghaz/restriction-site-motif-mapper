"""Cut mapping: cut sites -> fragment lengths, text map, enzyme comparison.

Owner: Ahmed Tarek (Mapping & Cutting).
Depends on: src/motifs.py, src/sequence_io.py, src/search.py
"""
from dataclasses import dataclass
from typing import Dict, List, Sequence

from .motifs import Motif
from . import search


# ---------------------------------------------------------------------------
# Adapter to src/search.py (Yousef Mohamed).
# If his function has a different name / return type, change ONLY this function.
# It must return a list of (fwd_start, strand) with fwd_start in FORWARD coords
# (0-based) and strand '+' or '-'.
# ---------------------------------------------------------------------------
def find_sites(sequence: str, motif: Motif) -> List[tuple]:
    hits = search.find_occurrences(sequence, motif)
    result = []
    for h in hits:
        if isinstance(h, tuple):
            start, strand = h[0], h[1]
        else:
            start = getattr(h, "fwd_start", None)
            if start is None:
                start = h.start
            strand = getattr(h, "strand", "+")
        result.append((int(start), strand))
    return result


@dataclass(frozen=True)
class Cut:
    position: int      # forward-coordinate index where the cut happens (0-based)
    enzyme: str
    site_start: int    # forward start of the recognition site
    strand: str        # '+' or '-'


def find_cuts(sequence: str, motif: Motif) -> List[Cut]:
    """All cut positions for one enzyme. Motifs with no cut_offset give no cuts."""
    if motif.cut_offset is None:
        return []
    m = motif.length
    cuts = {}
    for start, strand in find_sites(sequence, motif):
        if strand == "-" and motif.is_palindromic:
            continue  # same site as the '+' hit: count it once
        if strand == "+":
            pos = start + motif.cut_offset
        else:
            # cut offset is counted from the 5' end of the reverse strand
            pos = start + (m - motif.cut_offset)
        cuts.setdefault(pos, Cut(pos, motif.name, start, strand))
    return [cuts[p] for p in sorted(cuts)]


def cuts_to_fragments(cut_positions: Sequence[int], seq_length: int) -> List[int]:
    """Each fragment runs from one cut to the next; the last runs to the end.

    The lengths must add up to the sequence length (checked here).
    """
    inner = sorted({p for p in cut_positions if 0 < p < seq_length})
    bounds = [0] + inner + [seq_length]
    lengths = [bounds[i + 1] - bounds[i] for i in range(len(bounds) - 1)]
    if sum(lengths) != seq_length:
        raise AssertionError(
            f"Fragment lengths sum to {sum(lengths)} but sequence length is {seq_length}."
        )
    return lengths


def render_map(seq_length: int, cuts: Sequence[Cut], width: int = 60) -> str:
    """Text map: a ruler, then the sequence line with a '|' at each cut,
    then a numbered legend."""
    inner = sorted(cuts, key=lambda c: (c.position, c.enzyme))
    scale = seq_length / width if seq_length > width else 1.0
    cols = min(width, seq_length) if seq_length else 1

    line = ["-"] * cols
    marks = []
    for i, c in enumerate(inner, 1):
        col = min(cols - 1, int(c.position / scale)) if scale else 0
        line[col] = "|"
        marks.append((i, c))

    ruler = [" "] * cols
    step = max(1, cols // 6)
    for col in range(0, cols, step):
        label = str(int(col * scale))
        if col + len(label) <= cols:
            ruler[col:col + len(label)] = list(label)

    out = [
        "".join(ruler).rstrip(),
        "".join(line),
        f"0{' ' * max(0, cols - len(str(seq_length)) - 1)}{seq_length}",
    ]
    if marks:
        out.append("")
        for i, c in marks:
            out.append(f"  {i:>2}. {c.enzyme:<10} cut @ {c.position} (site at {c.site_start}, {c.strand})")
    else:
        out.append("(no cut sites)")
    return "\n".join(out)


@dataclass
class DigestResult:
    label: str
    cuts: List[Cut]
    fragments: List[int]


def digest(sequence: str, motifs: Sequence[Motif], label: str = "") -> DigestResult:
    all_cuts: List[Cut] = []
    for mo in motifs:
        all_cuts.extend(find_cuts(sequence, mo))
    all_cuts.sort(key=lambda c: (c.position, c.enzyme))
    frags = cuts_to_fragments([c.position for c in all_cuts], len(sequence))
    return DigestResult(label or "+".join(m.name for m in motifs), all_cuts, frags)


def compare_enzymes(sequence: str, a: Motif, b: Motif) -> Dict[str, DigestResult]:
    """First alone, second alone, and both together."""
    return {
        a.name: digest(sequence, [a], a.name),
        b.name: digest(sequence, [b], b.name),
        f"{a.name}+{b.name}": digest(sequence, [a, b], f"{a.name}+{b.name}"),
    }


def verify_digest(sequence: str, motifs: Sequence[Motif], result: DigestResult) -> None:
    """Independent check: each cut really sits next to its recognition site,
    and fragments add up to the sequence length."""
    if sum(result.fragments) != len(sequence):
        raise AssertionError("Fragment lengths do not sum to sequence length.")
    by_name = {m.name: m for m in motifs}
    from .sequence_io import reverse_complement
    for c in result.cuts:
        mo = by_name[c.enzyme]
        window = sequence[c.site_start:c.site_start + mo.length]
        expected = mo.sequence if c.strand == "+" else reverse_complement(mo.sequence)
        if window != expected:
            raise AssertionError(
                f"{c.enzyme}: site at {c.site_start} ({c.strand}) does not match the sequence."
            )
