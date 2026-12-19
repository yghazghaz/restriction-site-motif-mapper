import tempfile
import unittest
from pathlib import Path

from src.mapping import compare_two_enzymes, predict_single_digest
from src.motifs import Motif, load_motifs_csv, load_motifs_json, parse_custom_motif
from src.search import naive_exact_search, search_both_strands, verify_search_results
from src.sequence_io import complement, read_fasta, reverse_complement, validate_dna

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


class TestSequenceIO(unittest.TestCase):
    def test_validate_dna_valid_and_invalid(self):
        self.assertTrue(validate_dna("ACGTACGT").is_valid)
        res_empty = validate_dna("")
        self.assertFalse(res_empty.is_valid)

        res_bad = validate_dna("ACGTNXZ")
        self.assertFalse(res_bad.is_valid)
        self.assertEqual(res_bad.invalid_positions, [(4, "N"), (5, "X"), (6, "Z")])

    def test_complement_and_reverse_complement(self):
        self.assertEqual(complement("ACGT"), "TGCA")
        self.assertEqual(reverse_complement("GAATTC"), "GAATTC")
        self.assertEqual(reverse_complement("TATAAT"), "ATTATA")
        self.assertEqual(reverse_complement("AAGCTT"), "AAGCTT")

    def test_read_fasta_known_answer(self):
        records = read_fasta(DATA_DIR / "known_answer.fasta", strict=True)
        self.assertEqual(len(records), 3)
        self.assertEqual(records[0].record_id, "KNOWN_SINGLE_ECORI")
        self.assertEqual(len(records[0].sequence), 30)

    def test_read_fasta_rejects_invalid_in_strict_mode(self):
        with self.assertRaises(ValueError):
            read_fasta(DATA_DIR / "edge_cases.fasta", strict=True)

    def test_read_fasta_normalizes_whitespace_and_case(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "mixed.fasta"
            p.write_text(">SEQ1 test\n  aaaccc gaattc \n gggttt \n", encoding="utf-8")
            recs = read_fasta(p, strict=True)
            self.assertEqual(recs[0].sequence, "AAACCCGAATTCGGGTTT")


class TestMotifs(unittest.TestCase):
    def test_load_csv_and_json_match(self):
        csv_motifs = load_motifs_csv(DATA_DIR / "enzymes.csv")
        json_motifs = load_motifs_json(DATA_DIR / "enzymes.json")
        self.assertEqual(len(csv_motifs), len(json_motifs))
        self.assertEqual([m.name for m in csv_motifs], [m.name for m in json_motifs])

    def test_palindrome_and_custom_parsing(self):
        ecori = parse_custom_motif("EcoRI:GAATTC:1")
        self.assertTrue(ecori.is_palindromic)
        self.assertEqual(ecori.formatted_site, "G^AATTC")

        pribnow = parse_custom_motif("Pribnow:TATAAT")
        self.assertFalse(pribnow.is_palindromic)
        self.assertIsNone(pribnow.cut_offset)

    def test_invalid_cut_offset_raises(self):
        with self.assertRaises(ValueError):
            Motif(name="BadEnzyme", sequence="GAATTC", cut_offset=9)


class TestExactSearchAndCoordinates(unittest.TestCase):
    def test_naive_overlapping_matches(self):
        self.assertEqual(naive_exact_search("AAAAA", "AAA"), [0, 1, 2])
        self.assertEqual(naive_exact_search("ATATAT", "ATAT"), [0, 2])
        self.assertEqual(naive_exact_search("ACGT", "TTTT"), [])

    def test_known_single_ecori_hand_worked(self):
        records = read_fasta(DATA_DIR / "known_answer.fasta", strict=True)
        seq = records[0].sequence
        ecori = Motif("EcoRI", "GAATTC", 1)

        matches = search_both_strands(seq, ecori)
        fwd = [m for m in matches if m.strand == "+"]
        rev = [m for m in matches if m.strand == "-"]

        self.assertEqual([(m.start_0, m.end_0) for m in fwd], [(6, 12), (18, 24)])
        self.assertEqual([(m.start_1, m.end_1) for m in fwd], [(7, 12), (19, 24)])
        self.assertEqual([(m.start_0, m.end_0) for m in rev], [(6, 12), (18, 24)])

        ok, _ = verify_search_results(seq, ecori)
        self.assertTrue(ok)

    def test_known_overlap_and_reverse_complement(self):
        records = read_fasta(DATA_DIR / "known_answer.fasta", strict=True)
        seq = records[2].sequence

        aaa = Motif("AAA_repeat", "AAA")
        aaa_hits = search_both_strands(seq, aaa)
        self.assertEqual([m.start_0 for m in aaa_hits if m.strand == "+"], [0, 1, 2, 3])

        sau3ai = Motif("Sau3AI", "GATC", 0)
        sau_fwd = [m for m in search_both_strands(seq, sau3ai) if m.strand == "+"]
        self.assertEqual([(m.start_0, m.end_0) for m in sau_fwd], [(6, 10), (11, 15)])

        pribnow = Motif("Pribnow", "TATAAT")
        pribnow_hits = search_both_strands(seq, pribnow)
        self.assertEqual(len(pribnow_hits), 1)
        self.assertEqual(pribnow_hits[0].strand, "-")
        self.assertEqual((pribnow_hits[0].start_0, pribnow_hits[0].end_0), (18, 24))
        self.assertEqual((pribnow_hits[0].start_1, pribnow_hits[0].end_1), (19, 24))

    def test_verify_all_sample_genes_against_reference(self):
        records = read_fasta(DATA_DIR / "sample_genes.fasta", strict=True)
        motifs = load_motifs_csv(DATA_DIR / "enzymes.csv")
        for rec in records:
            for motif in motifs:
                ok, msg = verify_search_results(rec.sequence, motif)
                self.assertTrue(ok, msg)


class TestRestrictionDigestAndComparison(unittest.TestCase):
    def test_known_single_ecori_fragments(self):
        records = read_fasta(DATA_DIR / "known_answer.fasta", strict=True)
        seq = records[0].sequence
        ecori = Motif("EcoRI", "GAATTC", 1)

        digest = predict_single_digest(seq, ecori)
        self.assertEqual(digest.cut_positions_0, [7, 19])
        self.assertEqual(digest.fragment_lengths_ordered, [7, 12, 11])
        self.assertEqual(digest.fragment_lengths_sorted_desc, [12, 11, 7])
        self.assertEqual(digest.total_fragment_length, len(seq))

    def test_known_two_enzymes_comparison(self):
        records = read_fasta(DATA_DIR / "known_answer.fasta", strict=True)
        seq = records[1].sequence
        ecori = Motif("EcoRI", "GAATTC", 1)
        bamhi = Motif("BamHI", "GGATCC", 1)

        comp = compare_two_enzymes(seq, ecori, bamhi)
        self.assertEqual(comp["enzyme_a"].fragment_lengths_ordered, [5, 35])
        self.assertEqual(comp["enzyme_b"].fragment_lengths_ordered, [15, 25])
        self.assertEqual(comp["double_digest"].fragment_lengths_ordered, [5, 10, 25])
        for key in ("enzyme_a", "enzyme_b", "double_digest"):
            self.assertEqual(comp[key].total_fragment_length, len(seq))

    def test_uncut_sequence_returns_single_full_length_fragment(self):
        records = read_fasta(DATA_DIR / "sample_genes.fasta", strict=True)
        seq_uncut = records[2].sequence
        ecori = Motif("EcoRI", "GAATTC", 1)

        digest = predict_single_digest(seq_uncut, ecori)
        self.assertEqual(digest.cut_positions_0, [])
        self.assertEqual(digest.fragment_lengths_ordered, [len(seq_uncut)])

    def test_fragment_sum_invariant_across_all_enzymes_and_genes(self):
        records = read_fasta(DATA_DIR / "sample_genes.fasta", strict=True)
        enzymes = [m for m in load_motifs_csv(DATA_DIR / "enzymes.csv") if m.cut_offset is not None]
        for rec in records:
            for enz in enzymes:
                res = predict_single_digest(rec.sequence, enz)
                self.assertEqual(res.total_fragment_length, len(rec.sequence))


if __name__ == "__main__":
    unittest.main()
