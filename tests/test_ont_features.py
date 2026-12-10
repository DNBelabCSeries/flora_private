import importlib.util
import sys
import sqlite3
import tempfile
import unittest
from array import array
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("ont_features", ROOT / "scripts/ont_features.py")


class OntSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.available = SPEC.origin and Path(SPEC.origin).is_file()
        if cls.available:
            cls.mod = importlib.util.module_from_spec(SPEC)
            sys.modules[SPEC.name] = cls.mod
            SPEC.loader.exec_module(cls.mod)

    def setUp(self):
        self.assertTrue(self.available, "ONT feature backend is not implemented")

    def hit(self, gene="G", transcript="T", score=100, qcov=0.9, tcov=0.9, mapq=60):
        return self.mod.Hit(gene, transcript, score, qcov, tcov, mapq)

    def test_unique_transcript_can_survive_low_genomic_mapq(self):
        result = self.mod.select_features([self.hit()], genome_mapq=1)
        self.assertEqual(result, ("-", "T"))

    def test_unique_transcript_mapq_zero_is_rejected(self):
        self.assertEqual(self.mod.select_features([self.hit(mapq=0)], 60), ("-", "-"))

    def test_gene_threshold_is_inclusive(self):
        self.assertEqual(self.mod.select_features([self.hit()], 30), ("G", "T"))

    def test_score_difference_with_coverage_resolves_transcript(self):
        hits = [self.hit(transcript="T1", qcov=0.4, tcov=0.4), self.hit(transcript="T2", score=99)]
        self.assertEqual(self.mod.select_features(hits, 60), ("G", "T1"))

    def test_score_difference_does_not_bypass_low_coverage(self):
        hits = [self.hit(transcript="T1", qcov=0.39), self.hit(transcript="T2", score=99)]
        self.assertEqual(self.mod.select_features(hits, 60), ("G", "-"))

    def test_identical_best_candidates_remain_transcript_ambiguous(self):
        self.assertEqual(self.mod.select_features([self.hit(transcript="T1"), self.hit(transcript="T2")], 60), ("G", "-"))

    def test_transcript_coverage_tiebreak_must_exceed_point_eight(self):
        for top, expected in [(0.8, "-"), (0.81, "T1")]:
            hits = [self.hit(transcript="T1", tcov=top), self.hit(transcript="T2", tcov=0.7)]
            self.assertEqual(self.mod.select_features(hits, 60), ("G", expected))

    def test_gene_follows_best_ranked_candidate_even_if_transcript_ambiguous(self):
        hits = [self.hit(gene="G1", transcript="T1"), self.hit(gene="G2", transcript="T2")]
        self.assertEqual(self.mod.select_features(hits, 60), ("G1", "-"))

    def test_unique_hit_has_no_multimap_coverage_filter(self):
        self.assertEqual(self.mod.select_features([self.hit(qcov=0.2, tcov=0.2)], 60), ("G", "T"))

    def test_no_reference_candidate_is_unassigned(self):
        self.assertEqual(self.mod.select_features([], 60), ("-", "-"))

    def test_excluded_class_top_hit_is_not_replaced_by_second_candidate(self):
        self.assertEqual(self.mod.select_features([self.hit(transcript="-"), self.hit(score=99)], 60), ("G", "-"))

    def test_reference_join_precedes_candidate_ranking_and_forbidden_class_stays(self):
        with tempfile.TemporaryDirectory() as temp:
            gtf = Path(temp) / "ref.gtf"
            gtf.write_text('chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "G"; transcript_id "T";\n')
            tmap = Path(temp) / "query.tmap"
            tmap.write_text("qry_id\tref_id\tclass_code\nnovel\t-\tu\nknown\tT\t=\nintron\tT\ti\n")
            result = self.mod.load_candidates(tmap, gtf)
            self.assertNotIn("novel", result)
            self.assertEqual(result["intron"], ("G", "-"))
            self.assertEqual(result["known"], ("G", "T"))

    def test_reference_gene_name_can_come_from_gene_or_exon_records(self):
        for feature in ("gene", "exon"):
            for name_first in (True, False):
                with self.subTest(feature=feature, name_first=name_first), tempfile.TemporaryDirectory() as temp:
                    gtf = Path(temp) / "ref.gtf"
                    transcript = 'chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T";\n'
                    named = f'chr1\tx\t{feature}\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "GENE_A";\n'
                    gtf.write_text(named + transcript if name_first else transcript + named)
                    self.assertEqual(self.mod.reference_transcripts(gtf), {"T": "GENE_A"})

    def test_reference_uses_gene_id_when_no_gene_name_is_available(self):
        for name in ('', 'gene_name "";', 'gene_name "-";', 'gene_name ".";'):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as temp:
                gtf = Path(temp) / "ref.gtf"
                gtf.write_text(f'chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T"; {name}\n')
                self.assertEqual(self.mod.reference_transcripts(gtf), {"T": "G1"})

    def test_reference_preserves_explicit_transcript_gene_name(self):
        with tempfile.TemporaryDirectory() as temp:
            gtf = Path(temp) / "ref.gtf"
            gtf.write_text('chr1\tx\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "OTHER";\n'
                           'chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "GENE_A"; transcript_id "T";\n')
            self.assertEqual(self.mod.reference_transcripts(gtf), {"T": "GENE_A"})

    def test_reference_fallback_prefers_gene_over_exon_and_other_transcript_names(self):
        alias = 'chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "ALIAS"; transcript_id "T1";\n'
        gene = 'chr1\tx\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "CANONICAL";\n'
        exon = 'chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "EXON_NAME"; transcript_id "T2";\n'
        unnamed = 'chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T2";\n'
        for lines in ((alias, exon, gene, unnamed), (gene, unnamed, exon, alias), (exon, unnamed, alias, gene)):
            with self.subTest(lines=lines), tempfile.TemporaryDirectory() as temp:
                gtf = Path(temp) / "ref.gtf"
                gtf.write_text("".join(lines))
                self.assertEqual(self.mod.reference_transcripts(gtf), {"T1": "ALIAS", "T2": "CANONICAL"})

    def test_reference_rejects_transcript_without_gene_identifiers(self):
        with tempfile.TemporaryDirectory() as temp:
            gtf = Path(temp) / "ref.gtf"
            gtf.write_text('chr1\tx\ttranscript\t1\t100\t.\t+\t.\ttranscript_id "T";\n')
            with self.assertRaisesRegex(ValueError, "T"):
                self.mod.reference_transcripts(gtf)

    def test_gene_id_only_candidate_is_written_as_assigned(self):
        import pysam
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            gtf, tmap = root / "ref.gtf", root / "query.tmap"
            gtf.write_text('chr1\tx\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T";\n')
            tmap.write_text("qry_id\tref_id\tclass_code\nassembled\tT\t=\n")
            gene, transcript = self.mod.load_candidates(tmap, gtf)["assembled"]
            selected = self.mod.select_features([self.hit(gene=gene, transcript=transcript)], 60)
            bam = root / "input.bam"
            header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
            with pysam.AlignmentFile(bam, "wb", header=header) as out:
                record = pysam.AlignedSegment(out.header)
                record.query_name, record.query_sequence = "read1", "A" * 50
                record.reference_id, record.reference_start = 0, 0
                record.cigarstring, record.mapping_quality = "50M", 60
                out.write(record)
            with sqlite3.connect(":memory:") as db:
                db.execute("CREATE TABLE features(chrom,read_id,gene,transcript,reason)")
                db.execute("INSERT INTO features VALUES (?,?,?,?,?)", ("chr1", "read1", *selected, "candidate"))
                genes, tx = root / "genes.tsv", root / "tx.tsv"
                self.mod.write_tagged_assignments(db, bam, root / "output.bam", genes, tx, 30, 1)
                self.assertEqual(genes.read_text(), "read1\tAssigned\t60\tG1\n")
                self.assertEqual(tx.read_text(), "read1\tAssigned\t60\tG1\tT\n")

    def test_tagging_uses_primary_chromosome_and_preserves_transcript_only_reads(self):
        import pysam
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            bam = root / "input.bam"
            header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}, {"SN": "chr2", "LN": 1000}]}
            with pysam.AlignmentFile(bam, "wb", header=header) as out:
                for tid, flag in [(0, 0), (1, 2048)]:
                    a = pysam.AlignedSegment(out.header)
                    a.query_name = "read1"
                    a.query_sequence = "A" * 50
                    a.flag, a.reference_id, a.reference_start = flag, tid, 0
                    a.cigarstring, a.mapping_quality = "50M", 1
                    a.set_tags([("CB", "cell1"), ("UR", "AAAA")])
                    out.write(a)
            db = sqlite3.connect(":memory:")
            db.execute("CREATE TABLE features(chrom,read_id,gene,transcript,reason)")
            db.executemany("INSERT INTO features VALUES (?,?,?,?,?)", [("chr1", "read1", "-", "T1", "candidate"), ("chr2", "read1", "G2", "T2", "candidate")])
            output = root / "output.bam"
            genes, tx = root / "genes.tsv", root / "tx.tsv"
            self.mod.write_tagged_assignments(db, bam, output, genes, tx, 30, 1)
            with pysam.AlignmentFile(output) as result:
                records = list(result)
            self.assertEqual(len(records), 1)
            self.assertEqual(records[0].get_tag("GN"), "NA")
            self.assertEqual(records[0].get_tag("TX"), "T1")
            self.assertIn("Unassigned_mapq", genes.read_text())
            self.assertIn("\tAssigned\t1\tNA\tT1", tx.read_text())
            db.close()

    def write_inline_test_bam(self, path, records, tags_by_name=None, *, assigned_only=False):
        import pysam

        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
        with pysam.AlignmentFile(path, "wb", header=header) as output:
            for position, (name, flag, mapq) in enumerate(records):
                if assigned_only and name not in tags_by_name:
                    continue
                record = pysam.AlignedSegment(output.header)
                record.query_name = name
                record.flag = flag
                record.query_sequence = "A" * 50
                record.query_qualities = pysam.qualitystring_to_array("I" * 50)
                if not record.is_unmapped:
                    record.reference_id, record.reference_start = 0, position
                    record.cigarstring, record.mapping_quality = "50M", mapq
                    record.set_tag("NM", 0)
                if tags_by_name is not None:
                    for tag in tags_by_name.get(name, ()):
                        record.set_tag(*tag)
                output.write(record)

    def inline_test_assignments(self, root, name, bam, features, **kwargs):
        bam_out = root / f"{name}.bam"
        genes, tx = root / f"{name}.genes.tsv", root / f"{name}.tx.tsv"
        with sqlite3.connect(":memory:") as db:
            db.execute("CREATE TABLE features(chrom,read_id,gene,transcript,reason)")
            db.executemany("INSERT INTO features VALUES (?,?,?,?,?)", features)
            stats = self.mod.write_tagged_assignments(db, bam, bam_out, genes, tx, 30, 1, **kwargs)
        return bam_out, genes.read_bytes(), tx.read_bytes(), stats

    def read_inline_test_bam(self, path):
        import pysam

        with pysam.AlignmentFile(path, "rb", require_index=True) as result:
            records = [(record.to_string(), record.get_tags(with_value_type=True))
                       for record in result.fetch(until_eof=True)]
            self.assertEqual([sam for sam, _ in records],
                             [record.to_string() for record in result.fetch("chr1")])
            return result.header.to_dict(), records

    def test_inline_cb_ur_matches_explicit_tags_and_filters_before_assignment(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source, tagged, read_tags = root / "aligned.bam", root / "tagged.bam", root / "read_tags.tsv"
            records = [
                ("paired", 0, 60),
                ("paired", 2048, 60),
                ("paired", 256, 60),
                ("single", 0, 1),
                ("no_match", 0, 60),
                ("no_match", 0, 60),
                ("no_umi", 0, 60),
                ("unmapped", 4, 0),
            ]
            self.write_inline_test_bam(source, records, {
                "paired": [("CB", "old"), ("MD", "50"), ("CR", "old_cr"), ("ML", array("B", [4, 25])), ("ZI", 4_000_000_000, "I"),
                           ("AS", 50)],
            })
            self.write_inline_test_bam(tagged, records, {
                "paired": [("CB", "cellA"), ("MD", "50"), ("CR", "AAC+GGT"), ("ML", array("B", [4, 25])), ("ZI", 4_000_000_000, "I"),
                           ("AS", 50), ("UR", "ACGT"), ("C5", "AAC"), ("C3", "GGT"),
                           ("U5", "ACGT"), ("U3", "TGCA")],
                "single": [("CB", "cellB"), ("UR", "CGTA"), ("CR", "+CCC"), ("C3", "CCC"),
                           ("U3", "CGTA")],
                "unmapped": [("CB", "cellC"), ("UR", "TGCA")],
            }, assigned_only=True)
            read_tags.write_text(
                "read_id\tcell_id\tbarcode_5p\tbarcode_3p\tbarcode_dual\tumi_primary\tumi_backup\tumi_for_clustering\n"
                "paired\t\tAAC\tGGT\tAAC+GGT\tACGT\tTGCA\tACGT\n"
                " paired \t cellA \t AAC \t GGT \t AAC+GGT \t ACGT \t TGCA \t ACGT \n"
                "paired\twrong_cell\tATT\tTTA\tATT+TTA\tAAAA\tTTTT\tAAAA\n"
                "single\tcellB\t\tCCC\t+CCC\t\tCGTA\tCGTA\n"
                "no_umi\tcellC\tAAC\tGGT\tAAC+GGT\t\t\t\n"
                "unmapped\tcellC\t\t\t\t\t\tTGCA\n"
            )
            features = [
                ("chr1", "paired", "G1", "T1", "candidate"),
                ("chr1", "single", "-", "T2", "candidate"),
                ("chr1", "no_match", "G3", "T3", "candidate"),
                ("chr1", "no_umi", "G4", "T4", "candidate"),
            ]
            expected_bam, expected_genes, expected_tx, expected_stats = self.inline_test_assignments(
                root, "explicit", tagged, features,
            )
            with self.mod.open_read_tag_index(read_tags, root / "read_tags.sqlite") as tags:
                actual_bam, actual_genes, actual_tx, actual_stats = self.inline_test_assignments(
                    root, "inline", source, features, read_tag_db=tags,
                )

            self.assertEqual(expected_genes, b"paired\tAssigned\t60\tG1\nsingle\tUnassigned_mapq\t1\tNA\n")
            self.assertEqual(actual_genes, expected_genes)
            self.assertEqual(actual_tx, expected_tx)
            self.assertEqual(actual_stats, expected_stats)
            self.assertEqual(self.read_inline_test_bam(actual_bam), self.read_inline_test_bam(expected_bam))

    def test_inline_cb_ur_rejects_duplicate_tagged_primary_read_name(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source, read_tags = root / "aligned.bam", root / "read_tags.tsv"
            self.write_inline_test_bam(source, [("duplicate", 0, 60), ("duplicate", 0, 60)])
            read_tags.write_text(
                "read_id\tcell_id\tbarcode_5p\tbarcode_3p\tbarcode_dual\tumi_primary\tumi_backup\tumi_for_clustering\n"
                "duplicate\tcellA\tAAC\t\tAAC+\tACGT\t\tACGT\n"
            )
            with self.mod.open_read_tag_index(read_tags, root / "read_tags.sqlite") as tags:
                with self.assertRaisesRegex(ValueError, "Duplicate primary read name: duplicate"):
                    self.inline_test_assignments(root, "inline", source, [], read_tag_db=tags)

    def test_inline_cb_ur_rejects_non_string_existing_barcode_tag(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source, read_tags = root / "aligned.bam", root / "read_tags.tsv"
            self.write_inline_test_bam(source, [("read1", 0, 60)], {"read1": [("CB", 42)]})
            read_tags.write_text(
                "read_id\tcell_id\tbarcode_5p\tbarcode_3p\tbarcode_dual\tumi_primary\tumi_backup\tumi_for_clustering\n"
                "read1\tcellA\tAAC\t\tAAC+\tACGT\t\tACGT\n"
            )
            with self.mod.open_read_tag_index(read_tags, root / "read_tags.sqlite") as tags:
                with self.assertRaisesRegex(ValueError, "CB"):
                    self.inline_test_assignments(root, "inline", source, [], read_tag_db=tags)


if __name__ == "__main__":
    unittest.main()
