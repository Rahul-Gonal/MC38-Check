"""Regression tests for marker-source training provenance and TAM experiment_title filtering."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import filter_manifest  # noqa: E402


def test_tam_experiment_title_is_excluded():
    """SRR39242170 (TAM_BCG_Rep2) must be excluded when experiment_title mentions macrophages."""
    titles = filter_manifest.load_experiment_titles()
    assert "SRR39242170" in titles
    assert "macrophage" in titles["SRR39242170"].lower()

    row = {
        "run_accession": "SRR39242170",
        "cohort_role": "mc38_2024_2026_cohort",
        "library_strategy": "RNA-Seq",
        "avg_length": "300",
        "tissue": "tumor",
        "cell_line": "MC38",
        "sample_title": "TAM_BCG_Rep2",
        "sample_name": "TAM_BCG_Rep2",
        "study_title": "MC38 model",
        "experiment_title": titles["SRR39242170"],
    }
    reason = filter_manifest.classify_exclusion(row)
    assert reason is not None and "macrophage" in reason


def test_audit_pilot_cohort_derives_training_runs_from_f_specs():
    """Ensure SRR13594948 (used to build Trp53_901_T) is included in training_runs."""
    src = (Path(__file__).resolve().parents[1] / "src" / "audit_pilot_cohort.py").read_text(encoding="utf-8")
    assert "training_runs = set(train_A + train_B + train_F) | {ref_acc for _, _, _, ref_acc in f_specs}" in src
    assert '"is_training_run": acc in training_runs' in src
