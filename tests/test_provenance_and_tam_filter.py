"""Regression tests for marker-source training provenance and TAM experiment_title filtering."""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
sys.path.insert(0, str(ROOT / "src"))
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


def test_audit_pilot_cohort_derives_training_runs_from_marker_specs():
    """Ensure training_runs is derived from train_* plus b_specs and f_specs (incl. SRR13594948)."""
    src = (ROOT / "src" / "audit_pilot_cohort.py").read_text(encoding="utf-8")
    assert "{ref_acc for _, _, _, ref_acc in b_specs}" in src
    assert "{ref_acc for _, _, _, ref_acc in f_specs}" in src
    assert '"is_training_run": acc in training_runs' in src
    assert "excluded_non_tumor_runs.csv" in src


def test_outputs_exclude_tam_and_mark_all_classifying_sources_training():
    """Verify regenerated manifests and pilot_classifications.csv stay consistent with PR #1 fixes."""
    with (DATA_DIR / "excluded_non_tumor_runs.csv").open("r", encoding="utf-8") as fh:
        excl = {r["run_accession"] for r in csv.DictReader(fh)}
    with (DATA_DIR / "pilot_eligible_manifest.csv").open("r", encoding="utf-8") as fh:
        elig = {r["run_accession"] for r in csv.DictReader(fh)}
    assert "SRR39242170" in excl
    assert "SRR39242170" not in elig

    with (DATA_DIR / "pilot_classifications.csv").open("r", encoding="utf-8") as fh:
        clf_rows = {r["run_accession"]: r for r in csv.DictReader(fh)}
    assert "SRR39242170" not in clf_rows

    markers = json.loads((DATA_DIR / "tumor_markers_27mer.json").read_text(encoding="utf-8"))
    for m in markers:
        if m["group"] not in ("Tumor_A", "Tumor_B", "Tumor_C", "Fourth"):
            continue
        src_text = m["source"]
        for acc, row in clf_rows.items():
            if acc in src_text:
                assert row["is_training_run"] == "True", f"{acc} used in {m['marker_id']} not marked training"

