#!/usr/bin/env python3
"""Unit tests and synthetic fixture checks for mc38-check Phase 1."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
DATA_DIR = REPO_ROOT / "data"
BIN_KMER = REPO_ROOT / "bin" / "kmer_index"

sys.path.insert(0, str(SRC_DIR))

import audit_spectra  # noqa: E402
import fetch_sra_meta  # noqa: E402


def revcomp(seq: str) -> str:
    tr = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(tr)[::-1]


class TestMetadataAndManifest(unittest.TestCase):
    def test_parse_sra_xml_attributes(self) -> None:
        xml_sample = """<?xml version="1.0" encoding="UTF-8"?>
        <EXPERIMENT_PACKAGE_SET>
          <EXPERIMENT_PACKAGE>
            <EXPERIMENT><TITLE>MC38 test exp</TITLE></EXPERIMENT>
            <STUDY><DESCRIPTOR><STUDY_TITLE>Test MC38 Study</STUDY_TITLE></DESCRIPTOR></STUDY>
            <SAMPLE>
              <TITLE>MC38_rep1</TITLE>
              <SAMPLE_ATTRIBUTES>
                <SAMPLE_ATTRIBUTE><TAG>tissue</TAG><VALUE>subcutaneous tumor</VALUE></SAMPLE_ATTRIBUTE>
                <SAMPLE_ATTRIBUTE><TAG>cell line</TAG><VALUE>MC38</VALUE></SAMPLE_ATTRIBUTE>
              </SAMPLE_ATTRIBUTES>
            </SAMPLE>
            <RUN_SET><RUN accession="SRR9999999"/></RUN_SET>
          </EXPERIMENT_PACKAGE>
        </EXPERIMENT_PACKAGE_SET>
        """
        parsed = fetch_sra_meta.parse_sra_xml_attributes(xml_sample)
        self.assertIn("SRR9999999", parsed)
        self.assertEqual(parsed["SRR9999999"]["tissue"], "subcutaneous tumor")
        self.assertEqual(parsed["SRR9999999"]["cell_line"], "MC38")

    def test_parse_geo_soft_text(self) -> None:
        soft = """^SERIES = GSE99999
!Series_title = Test Array
^SAMPLE = GSM11111
!Sample_title = Colon 38 stock
!Sample_characteristics_ch1 = cell line: Colon 38
"""
        parsed = fetch_sra_meta.parse_geo_soft_text(soft)
        self.assertEqual(parsed["accession"], "GSE99999")
        self.assertEqual(parsed["Series_title"], "Test Array")
        self.assertEqual(len(parsed["samples"]), 1)
        self.assertEqual(parsed["samples"][0]["accession"], "GSM11111")

    def test_anchor_manifest_populated(self) -> None:
        manifest_path = DATA_DIR / "anchor_manifest.csv"
        self.assertTrue(manifest_path.exists(), "data/anchor_manifest.csv missing")
        with manifest_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))

        bps = {r["bioproject"] for r in rows}
        runs = {r["run_accession"] for r in rows}
        cohort_bps = {r["bioproject"] for r in rows if r["cohort_role"] == "mc38_2024_2026_cohort"}

        self.assertIn("PRJNA698537", bps)
        self.assertIn("PRJNA1378553", bps)
        for srr in ("SRR23694011", "SRR23694012", "SRR23694013"):
            self.assertIn(srr, runs)
        self.assertGreaterEqual(len(cohort_bps), 50)
        self.assertLessEqual(len(cohort_bps), 100)

        refs = json.loads((DATA_DIR / "reference_records.json").read_text(encoding="utf-8"))
        self.assertEqual(refs["grcm39"]["accession"], "GCF_000001635.27")
        self.assertEqual(refs["cellosaurus_mc38"]["accession"], "CVCL_B288")

        geo = json.loads((DATA_DIR / "geo_comparators.json").read_text(encoding="utf-8"))
        for gse in ("GSE165889", "GSE203597", "GSE25192"):
            self.assertIn(gse, geo)
            self.assertGreater(geo[gse]["sample_count"], 0)


class TestCppKmerIndex(unittest.TestCase):
    def test_score_canonical_and_classifier(self) -> None:
        self.assertTrue(BIN_KMER.exists(), "bin/kmer_index not compiled")
        seq_a1 = "ACGTACGTACGTACGTACGTACGTAAA"  # 27 bp
        seq_a2 = "TGCATGCATGCATGCATGCATGCATTT"  # 27 bp
        seq_b1 = "GGGGAAAACCCCATTTTGGGGAAAACC"  # 27 bp
        seq_4th = "CCAATTGGCCAATTGGCCAATTGGCCA"  # 27 bp

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            markers = td_path / "markers.tsv"
            markers.write_text(
                "marker_id\tgroup\tsequence\n"
                f"Ptpn11_G503V\tTumor_A\t{seq_a1}\n"
                f"Adpgk_mut\tTumor_A\t{seq_a2}\n"
                f"Trp53_B\tTumor_B\t{seq_b1}\n"
                f"Apc_nonsense\tFourth_tumor\t{seq_4th}\n",
                encoding="utf-8",
            )
            reads = td_path / "reads.fastq"
            # Put reverse complement of seq_a1 and forward seq_a2 + an N-interrupted decoy
            decoy = seq_b1[:13] + "N" + seq_b1[14:]
            reads.write_text(
                f"@r1\nAAATTT{revcomp(seq_a1)}CCCCCC\n+\n" + "I" * (12 + len(seq_a1)) + "\n"
                f"@r2\n{seq_a2}\n+\n" + "I" * len(seq_a2) + "\n"
                f"@r3\n{decoy}\n+\n" + "I" * len(decoy) + "\n",
                encoding="utf-8",
            )
            proc = subprocess.run(
                [str(BIN_KMER), "score", "--markers", str(markers), "--reads", str(reads), "-k", "27"],
                check=True,
                capture_output=True,
                text=True,
            )
            res = json.loads(proc.stdout)
            self.assertEqual(res["top_group"], "Tumor_A")
            self.assertEqual(res["groups"]["Tumor_A"]["detected_markers"], 2)
            self.assertEqual(res["groups"]["Tumor_B"]["detected_markers"], 0)
            self.assertEqual(res["groups"]["Fourth_tumor"]["detected_markers"], 0)

    def test_jaccard_similarity(self) -> None:
        s1 = "ATGGCCGATTACAGCTAGCTTGGCCAATTGAC"  # 32 bp non-periodic
        s2 = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "a.fa"
            fb = td_path / "b.fa"
            fa.write_text(f">a1\n{s1}\n", encoding="utf-8")
            fb.write_text(f">b1\n{revcomp(s1)}\n>b2\n{s2}\n", encoding="utf-8")
            proc = subprocess.run(
                [str(BIN_KMER), "jaccard", "--a", str(fa), "--b", str(fb), "-k", "25"],
                check=True,
                capture_output=True,
                text=True,
            )
            res = json.loads(proc.stdout)
            self.assertEqual(res["a_unique_kmers"], 8)
            self.assertEqual(res["shared_kmers"], 8)
            self.assertAlmostEqual(res["containment_in_a"], 1.0, places=5)
            self.assertGreater(res["jaccard"], 0.4)


class TestAuditSpectra(unittest.TestCase):
    def test_sbs6_normalization(self) -> None:
        self.assertEqual(audit_spectra.normalize_sbs6("C", "A"), "C>A")
        self.assertEqual(audit_spectra.normalize_sbs6("G", "T"), "C>A")
        self.assertEqual(audit_spectra.normalize_sbs6("G", "A"), "C>T")
        self.assertEqual(audit_spectra.normalize_sbs6("A", "G"), "T>C")
        self.assertIsNone(audit_spectra.normalize_sbs6("A", "A"))

    def test_spectrum_cosine_and_ci(self) -> None:
        dmh_like = [{"ref": "C", "alt": "T"}] * 90 + [{"ref": "C", "alt": "A"}] * 10
        mca_like = [{"ref": "G", "alt": "T"}] * 55 + [{"ref": "C", "alt": "T"}] * 20 + [{"ref": "T", "alt": "A"}] * 25
        c_dmh = audit_spectra.compute_sbs6_counts(dmh_like)
        c_mca = audit_spectra.compute_sbs6_counts(mca_like)
        self.assertEqual(c_dmh["C>T"], 90)
        self.assertEqual(c_mca["C>A"], 55)

        self_cmp = audit_spectra.bootstrap_spectrum_ci(c_dmh, c_dmh, n_boot=300)
        cross_cmp = audit_spectra.bootstrap_spectrum_ci(c_dmh, c_mca, n_boot=300)
        self.assertGreater(self_cmp["cosine_similarity"], 0.99)
        self.assertLess(cross_cmp["cosine_similarity"], 0.5)
        lo, hi = cross_cmp["c_to_t_share_ci95"]
        self.assertLessEqual(lo, 0.9)
        self.assertGreaterEqual(hi, 0.9)

    def test_strand_bias_and_sharing(self) -> None:
        variants = (
            [{"ref": "G", "alt": "T", "tx_strand": "+", "expressed": "1"}] * 16
            + [{"ref": "C", "alt": "A", "tx_strand": "+", "expressed": "1"}] * 4
            + [{"ref": "C", "alt": "A", "tx_strand": "-", "expressed": "0"}] * 5  # minus strand C>A == coding G>T
            + [{"ref": "G", "alt": "T", "tx_strand": "-", "expressed": "0"}] * 5  # minus strand G>T == coding C>A
        )
        sb = audit_spectra.compute_strand_bias(variants)
        self.assertEqual(sb["expressed"]["coding_G>T"], 16)
        self.assertEqual(sb["expressed"]["coding_C>A"], 4)
        self.assertEqual(sb["silent"]["coding_G>T"], 5)
        self.assertEqual(sb["silent"]["coding_C>A"], 5)

        sharing = audit_spectra.audit_variant_sharing(
            {
                "A1": {"chr1:100:C>A", "Rpa1_edit"},
                "A2": {"chr1:100:C>A", "Rpa1_edit"},
                "B1": {"chr2:200:C>A", "Rpa1_edit"},
            },
            sample_groups={"A1": "A", "A2": "A", "B1": "B"},
        )
        self.assertEqual(sharing["cross_group_shared_count"], 1)
        self.assertEqual(sharing["cross_group_shared_variants"][0]["variant_id"], "Rpa1_edit")


if __name__ == "__main__":
    unittest.main(verbosity=2)
