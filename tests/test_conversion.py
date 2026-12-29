"""Exercise both conversion paths with synthetic counts and annotations."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS.parent / "scripts"))
import convert_public_tpm as grch37
import convert_public_tpm_grch38 as grch38


def exon(transcript, start, end):
    return (
        f'1\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id "A"; gene_version "2"; '
        f'transcript_id "{transcript}"; transcript_version "1";\n'
    )


class ConversionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir=TESTS)
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def rows(self, name):
        with (self.out / name).open(newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_union_counts_inclusive_bases_once(self):
        intervals = [(5, 8), (1, 5), (3, 4), (5, 8), (10, 10)]
        self.assertEqual(grch37.union_bp(intervals), 9)
        for interval in [(0, 2), (3, 2)]:
            with self.assertRaises(ValueError):
                grch37.union_bp([interval])

    def test_grch37_requires_versioned_cdna_matches(self):
        gtf, cdna = self.out / "test.gtf", self.out / "test.fa"
        gtf.write_text(exon("T1", 1, 5) + exon("T2", 4, 9) + exon("T3", 10, 20))
        cdna.write_text(">T1.1 gene:A.2\nACGTA\n>T2.1 gene:A.2\nTACGTA\n")
        self.assertEqual(grch37.gene_lengths(gtf, cdna), ({"A": 9}, {"A": 2}))
        for header in ["T1.2 gene:A.2", "T1.1 gene:A.3"]:
            cdna.write_text(f">{header}\nACGTA\n")
            with self.assertRaises(ValueError):
                grch37.gene_lengths(gtf, cdna)

    def test_tpm_and_qc_preserve_fractional_counts_and_zeroes(self):
        counts = {"A": [2.5, 0.0], "B": [5.0, 1.0], "C": [0.0, 0.0]}
        lengths = {"B": 2000, "A": 1000, "C": 800}
        qc = grch37.convert(self.out, ["X", "Y"], counts, lengths, dict.fromkeys(counts, 1))
        matrix = self.rows(grch37.MATRIX)
        self.assertEqual([r["gene"] for r in matrix], ["A", "B", "C"])
        self.assertEqual([float(r["X"]) for r in matrix], [500000, 500000, 0])
        self.assertEqual([float(r["Y"]) for r in matrix], [0, 1000000, 0])
        self.assertEqual(qc["fractional_counts"], 1)
        self.assertEqual(qc["all_zero_genes"], 1)
        self.assertEqual({r["gene"]: int(r["exon_union_bp"])
                          for r in self.rows("gene_lengths.tsv")}, lengths)
        samples = self.rows("sample_qc.tsv")
        self.assertEqual([float(r["sum_counts_per_kb"]) for r in samples], [5, 0.5])
        self.assertEqual([float(r["tpm_sum"]) for r in samples], [1000000, 1000000])

    def test_grch38_excludes_unmatched_genes_from_denominator(self):
        gtf = self.out / "test.gtf"
        gtf.write_text("#!genome-build GRCh38.p7\n" + exon("T1", 1, 5) + exon("T2", 4, 9))
        counts = {"A": [3.0], "B": [1.0]}
        lengths, transcripts = grch38.annotation_lengths(gtf, counts)
        self.assertEqual((lengths, transcripts), ({"A": 9}, {"A": 2}))
        keep = {g: counts[g] for g in lengths}
        qc = grch37.convert(self.out, ["X"], keep, lengths, transcripts, matrix=grch38.MATRIX)
        grch38.add_coverage(self.out, qc, ["X"], counts, keep)
        self.assertEqual(float(self.rows(grch38.MATRIX)[0]["X"]), 1000000)
        self.assertEqual(self.rows("excluded_genes.tsv")[0]["gene"], "B")
        self.assertEqual(qc["total_retained_count_pct"], 75)

    def test_invalid_inputs_fail_before_writing(self):
        for value, lengths in [(1.0, {}), (1.0, {"A": 0}), (0.0, {"A": 10}),
                               (-1.0, {"A": 10}), (float("nan"), {"A": 10})]:
            with self.subTest(value=value, lengths=lengths), self.assertRaises(ValueError):
                grch37.convert(self.out, ["X"], {"A": [value]}, lengths, {"A": 1})
        self.assertEqual(list(self.out.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
