#!/usr/bin/env python3
"""Unit tests for mc38-check CLI using synthetic FASTQ / FASTQ.gz / stdin fixtures."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
DATA_DIR = REPO_ROOT / "data"
CLI_BIN = REPO_ROOT / "mc38-check"

sys.path.insert(0, str(SRC_DIR))
import mc38_check  # noqa: E402


def write_fq(path: Path, seqs: list[str], gz: bool = False) -> None:
    lines: list[str] = []
    for idx, seq in enumerate(seqs):
        lines.append(f"@read_{idx}\n{seq}\n+\n{'I' * len(seq)}\n")
    payload = "".join(lines).encode("utf-8")
    if gz:
        with gzip.open(path, "wb") as fh:
            fh.write(payload)
    else:
        path.write_bytes(payload)


def load_expr_probes_by_gene() -> dict[str, list[str]]:
    probes: dict[str, list[str]] = {}
    tsv = DATA_DIR / "expression_panel_kmers.tsv"
    for line in tsv.read_text(encoding="utf-8").splitlines()[1:]:
        if not line.strip():
            continue
        _, grp, seq = line.split("\t")
        probes.setdefault(grp, []).append(seq)
    return probes


class TestMc38CheckCLI(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.marker_seqs = {
            "A_m1": "AAACCCTTTGGGAAACCCTTTGGGAAA",
            "A_m2": "CCCAAAGGGTTTCCCAAAGGGTTTCCC",
            "B_m1": "GGGTTTAAACCCGGGTTTAAACCCGGG",
            "B_m2": "TTTCCCGGGAAATTTCCCGGGAAATTT",
            "C_m1": "ACACACACGTGTGTACACACACGTGTG",
            "C_m2": "TGTGTGCACACACATGTGTGCACACAC",
            "F_m1": "ATCGATCGATCGATCGATCGATCGATC",
            "F_m2": "GCTAGCTAGCTAGCTAGCTAGCTAGCT",
            "Rpa1_edit": "TTAACCGGTTAACCGGTTAACCGGTTA",
        }
        cls.expr_probes = load_expr_probes_by_gene()

    def _write_test_markers(self, td: Path) -> Path:
        p = td / "markers.tsv"
        p.write_text(
            "marker_id\tgroup\tsequence\n"
            f"Ptpn11_G503V\tTumor_A\t{self.marker_seqs['A_m1']}\n"
            f"Adpgk_R304M\tTumor_A\t{self.marker_seqs['A_m2']}\n"
            f"B_snv1\tTumor_B\t{self.marker_seqs['B_m1']}\n"
            f"B_snv2\tTumor_B\t{self.marker_seqs['B_m2']}\n"
            f"Kras_G13R\tTumor_C\t{self.marker_seqs['C_m1']}\n"
            f"C_snv2\tTumor_C\t{self.marker_seqs['C_m2']}\n"
            f"Apc_nonsense\tFourth\t{self.marker_seqs['F_m1']}\n"
            f"Fourth_snv2\tFourth\t{self.marker_seqs['F_m2']}\n"
            f"Rpa1_editing\tShared_Editing\t{self.marker_seqs['Rpa1_edit']}\n",
            encoding="utf-8",
        )
        return p

    def _hk_reads(self, n: int = 30) -> list[str]:
        hk = (
            self.expr_probes["housekeeping:Actb"][:10]
            + self.expr_probes["housekeeping:Gapdh"][:10]
            + self.expr_probes["housekeeping:Rpl13a"][:10]
        )
        return (hk * ((n // len(hk)) + 1))[:n]

    def test_synthetic_groups_a_b_c_fourth_mixed_and_low_depth(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            markers = self._write_test_markers(td_path)
            hk = self._hk_reads(40)
            ep = self.expr_probes["intestinal_epithelial:Epcam"][:10]
            gp = self.expr_probes["intestinal_epithelial:Gpa33"][:10]
            vim = self.expr_probes["mesenchymal_sarcoma:Vim"][:10]

            # 1. Tumor A (.fastq.gz) with mesenchymal profile
            fq_a = td_path / "tumor_a.fastq.gz"
            write_fq(
                fq_a,
                hk + vim * 2 + [self.marker_seqs["A_m1"]] * 5 + [self.marker_seqs["A_m2"]] * 4 + [self.marker_seqs["Rpa1_edit"]] * 3,
                gz=True,
            )
            res_a = mc38_check.run_check(str(fq_a), markers_tsv=markers, min_depth_reads=10, min_hk_hits=10)
            self.assertEqual(res_a["classification"]["predicted_group"], "A")
            self.assertEqual(res_a["classification"]["confidence_flag"], "high_confidence")

            # 2. Tumor B
            fq_b = td_path / "tumor_b.fastq"
            write_fq(fq_b, hk + [self.marker_seqs["B_m1"]] * 5 + [self.marker_seqs["B_m2"]] * 4)
            res_b = mc38_check.run_check(str(fq_b), markers_tsv=markers, min_depth_reads=10, min_hk_hits=10)
            self.assertEqual(res_b["classification"]["predicted_group"], "B")

            # 3. Tumor C
            fq_c = td_path / "tumor_c.fastq"
            write_fq(fq_c, hk + [self.marker_seqs["C_m1"]] * 5 + [self.marker_seqs["C_m2"]] * 4)
            res_c = mc38_check.run_check(str(fq_c), markers_tsv=markers, min_depth_reads=10, min_hk_hits=10)
            self.assertEqual(res_c["classification"]["predicted_group"], "C")

            # 4. Fourth tumor with epithelial expression
            fq_f = td_path / "fourth.fastq"
            write_fq(fq_f, hk + ep * 3 + gp * 3 + [self.marker_seqs["F_m1"]] * 5 + [self.marker_seqs["F_m2"]] * 4)
            res_f = mc38_check.run_check(str(fq_f), markers_tsv=markers, min_depth_reads=10, min_hk_hits=10)
            self.assertEqual(res_f["classification"]["predicted_group"], "Fourth")
            self.assertGreater(
                res_f["expression"]["categories"]["intestinal_epithelial"]["mean_kpm"],
                res_f["expression"]["categories"]["mesenchymal_sarcoma"]["mean_kpm"],
            )

            # 5. Mixed / Contaminated (A + B)
            fq_mix = td_path / "mixed.fastq"
            write_fq(
                fq_mix,
                hk
                + [self.marker_seqs["A_m1"]] * 4
                + [self.marker_seqs["A_m2"]] * 4
                + [self.marker_seqs["B_m1"]] * 4
                + [self.marker_seqs["B_m2"]] * 4,
            )
            res_mix = mc38_check.run_check(str(fq_mix), markers_tsv=markers, min_depth_reads=10, min_hk_hits=10)
            self.assertEqual(res_mix["classification"]["predicted_group"], "Mixed/Contaminated")

            # 6. Low-depth / Unassigned (insufficient_depth)
            fq_low = td_path / "low_depth.fastq"
            write_fq(fq_low, ["ACGTACGTACGTACGTACGTACGTACG"] * 5)
            res_low = mc38_check.run_check(str(fq_low), markers_tsv=markers, min_depth_reads=100, min_hk_hits=20)
            self.assertEqual(res_low["classification"]["predicted_group"], "Unassigned")
            self.assertEqual(res_low["classification"]["confidence_flag"], "insufficient_depth")

            # 7. Adequate depth, non-MC38 -> Unassigned (low_marker_signal)
            fq_non = td_path / "non_mc38.fastq"
            write_fq(fq_non, hk * 3)
            res_non = mc38_check.run_check(str(fq_non), markers_tsv=markers, min_depth_reads=50, min_hk_hits=20)
            self.assertEqual(res_non["classification"]["predicted_group"], "Unassigned")
            self.assertEqual(res_non["classification"]["confidence_flag"], "low_marker_signal")

            # 8. CLI executable via stdin
            proc = subprocess.run(
                [
                    str(CLI_BIN),
                    "-",
                    "--markers",
                    str(markers),
                    "--min-depth-reads",
                    "10",
                    "--min-hk-hits",
                    "10",
                    "--json",
                ],
                input=fq_a.read_bytes() if not str(fq_a).endswith(".gz") else fq_b.read_bytes(),
                check=True,
                capture_output=True,
            )
            cli_json = json.loads(proc.stdout.decode("utf-8"))
            self.assertEqual(cli_json["classification"]["predicted_group"], "B")


if __name__ == "__main__":
    unittest.main(verbosity=2)
