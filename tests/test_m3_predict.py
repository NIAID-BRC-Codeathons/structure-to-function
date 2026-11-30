"""M3 structure prediction for proteins with no reusable PDB or AFDB model (#54)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from s2f.common.io import read_report
from s2f.common.schema import validate
from s2f.m3_fold.__main__ import main
from s2f.m3_fold.predict import (
    Prediction,
    PredictionError,
    available_backend,
    load_sequences,
    plan_predictions,
    predict_missing,
)
from s2f.m3_fold.quality import QualityThresholds, residue_plddt

SEQUENCE = "MKKLLLATSLLAVSALAFSANAQTVEVKGNVVSLSGNALTVKTDKGEQTVNLSDAKVLFNG"[:60]


def _pdb(plddt: list[float], start: int = 1) -> bytes:
    """A minimal CA-only PDB carrying one pLDDT per residue in the B-factor column."""
    lines = []
    for offset, value in enumerate(plddt):
        number = start + offset
        lines.append(
            f"ATOM  {number:5d}  CA  ALA A{number:4d}    "
            f"{1.5 * number:8.3f}{2.0:8.3f}{3.0:8.3f}  1.00{value:6.2f}           C"
        )
    lines += ["TER", "END", ""]
    return "\n".join(lines).encode("ascii")


def _gap(feature_id: str = "fig|1.1.peg.1") -> dict:
    """The placeholder record `collect.py` writes when it finds no existing structure."""
    return {
        "feature_id": feature_id,
        "source": "predicted",
        "accession": None,
        "path": None,
        "collection_status": "prediction_required",
        "usable_for_docking": None,
        "pockets": [],
    }


def _collected(feature_id: str = "fig|1.1.peg.2") -> dict:
    return {
        "feature_id": feature_id,
        "source": "pdb",
        "accession": "1ABC_1",
        "path": "structures/x.cif",
        "collection_status": "collected",
        "usable_for_docking": True,
        "pockets": [],
    }


def test_a_protein_that_already_has_a_structure_is_never_predicted() -> None:
    """The core guarantee of #54: prediction fills gaps, it does not redo existing work."""
    structures = [_collected("a"), _gap("b"), _collected("c")]

    assert plan_predictions(structures) == [1]


def test_prediction_stops_at_the_limit_it_was_given() -> None:
    structures = [_gap("a"), _gap("b"), _gap("c")]

    assert plan_predictions(structures, limit=2) == [0, 1]
    assert plan_predictions(structures, limit=0) == [0, 1, 2]


def test_a_predicted_model_records_everything_needed_to_reproduce_it(tmp_path: Path) -> None:
    structures = [_collected(), _gap()]
    calls: list[tuple[str, str]] = []

    def predictor(feature_id: str, sequence: str) -> Prediction:
        calls.append((feature_id, sequence))
        return Prediction(
            coordinates=_pdb([88.0] * 60),
            backend="esmfold",
            backend_version="1.0.3",
            params={"num_recycles": 4},
            seed=11,
            job_id="job-7",
        )

    summary = predict_missing(
        structures, tmp_path, predictor, {"fig|1.1.peg.1": SEQUENCE},
        backend_name="esmfold",
    )

    assert calls == [("fig|1.1.peg.1", SEQUENCE)]
    assert (summary.predicted, summary.failed, summary.attempted) == (1, 0, 1)

    record = structures[1]
    assert record["collection_status"] == "predicted"
    assert record["source"] == "predicted"
    assert record["usable_for_docking"] is True
    assert record["confidence_metric"] == "mean_plddt"
    assert record["confidence"] == pytest.approx(88.0)

    provenance = record["prediction"]
    assert provenance["backend"] == "esmfold"
    assert provenance["backend_version"] == "1.0.3"
    assert provenance["seed"] == 11
    assert provenance["job_id"] == "job-7"
    assert provenance["params"] == {"num_recycles": 4}
    assert provenance["elapsed_seconds"] >= 0
    assert provenance["attempted_utc"].endswith("+00:00")

    # The coordinates are on disk at the path the record advertises.
    assert (tmp_path / record["path"]).read_bytes().startswith(b"ATOM")

    # The collected record beside it is untouched.
    assert structures[0] == _collected()


def test_a_failed_prediction_is_recorded_as_a_failure_not_as_an_unusable_model(
    tmp_path: Path,
) -> None:
    """A model judged unusable and a prediction that never produced one are different
    claims, and `usable_for_docking` must not collapse them."""
    structures = [_gap()]

    def predictor(feature_id: str, sequence: str) -> Prediction:
        raise PredictionError("CUDA out of memory")

    summary = predict_missing(
        structures, tmp_path, predictor, {"fig|1.1.peg.1": SEQUENCE}, backend_name="esmfold"
    )

    assert (summary.predicted, summary.failed) == (0, 1)
    record = structures[0]
    assert record["collection_status"] == "prediction_failed"
    assert record["usable_for_docking"] is None
    assert "CUDA out of memory" in record["reason"]
    assert record["prediction"]["backend"] == "esmfold"
    assert record["path"] is None


def test_no_backend_means_not_attempted_rather_than_failed(tmp_path: Path) -> None:
    """A machine with nothing installed has not tried and failed; it has not tried."""
    structures = [_gap()]

    summary = predict_missing(structures, tmp_path, None, {"fig|1.1.peg.1": SEQUENCE})

    assert (summary.predicted, summary.failed) == (0, 0)
    record = structures[0]
    assert record["collection_status"] == "prediction_required"
    assert record["prediction"]["attempted"] is False
    assert "on PATH" in record["prediction"]["reason"]


def test_a_protein_with_no_sequence_fails_with_a_readable_reason(tmp_path: Path) -> None:
    structures = [_gap()]

    def predictor(feature_id: str, sequence: str) -> Prediction:  # pragma: no cover
        raise AssertionError("must not be called without a sequence")

    summary = predict_missing(structures, tmp_path, predictor, {}, backend_name="esmfold")

    assert summary.failed == 1
    assert "no sequence" in structures[0]["reason"]


def test_a_truncated_model_fails_the_coverage_gate(tmp_path: Path) -> None:
    """The coverage check exists for exactly this: a backend that returns half a protein
    at high confidence would otherwise look like a good model."""
    structures = [_gap()]

    def predictor(feature_id: str, sequence: str) -> Prediction:
        return Prediction(coordinates=_pdb([95.0] * 30), backend="esmfold")

    predict_missing(
        structures, tmp_path, predictor, {"fig|1.1.peg.1": SEQUENCE}, backend_name="esmfold"
    )

    record = structures[0]
    # Predicted, but not usable -- which is a verdict, unlike a failure.
    assert record["collection_status"] == "predicted"
    assert record["usable_for_docking"] is False
    assert "sequence_coverage" in record["reason"]
    assert record["quality"]["observed"]["coverage"] == pytest.approx(0.5)


def test_mean_plddt_is_computed_when_the_backend_reports_none(tmp_path: Path) -> None:
    structures = [_gap()]

    def predictor(feature_id: str, sequence: str) -> Prediction:
        return Prediction(coordinates=_pdb([80.0] * 60), backend="esmfold", mean_plddt=None)

    predict_missing(
        structures, tmp_path, predictor, {"fig|1.1.peg.1": SEQUENCE}, backend_name="esmfold"
    )

    observed = structures[0]["quality"]["observed"]
    assert observed["mean_plddt"] == pytest.approx(80.0)
    assert observed["mean_plddt_source"] == "coordinates"


def test_masked_regions_keep_the_models_own_residue_numbering(tmp_path: Path) -> None:
    """pitfalls: a mask that renumbers residues makes every downstream site wrong."""
    structures = [_gap()]
    plddt = [40.0, 40.0] + [90.0] * 56 + [30.0, 30.0]

    def predictor(feature_id: str, sequence: str) -> Prediction:
        # Numbering starts at 1 and the low-confidence residues sit at both termini.
        return Prediction(coordinates=_pdb(plddt), backend="esmfold")

    predict_missing(
        structures, tmp_path, predictor, {"fig|1.1.peg.1": SEQUENCE}, backend_name="esmfold"
    )

    regions = structures[0]["quality"]["masked_regions"]
    assert [(r["start"], r["end"]) for r in regions] == [(1, 2), (59, 60)]
    assert all(r["action"] == "exclude_from_pocket_search" for r in regions)
    # The coordinates themselves are never rewritten.
    assert structures[0]["quality"]["mask_policy"].endswith("coordinates are unchanged")


def test_plddt_is_read_from_pdb_columns_not_by_splitting_on_spaces() -> None:
    """PDB is a fixed-column format. A line whose coordinates run together breaks any
    whitespace-based reader, and such lines are routine, not pathological."""
    line = (
        b"ATOM      2  CA  ALA A   1    "
        b"-100.123-100.456-100.789  1.00 73.21           C\n"
    )

    assert residue_plddt(line) == [("A", 1, 73.21)]


def test_only_the_first_model_of_a_multi_model_file_is_measured() -> None:
    payload = _pdb([80.0] * 3) + b"ENDMDL\n" + _pdb([10.0] * 3)

    assert [value for _, _, value in residue_plddt(payload)] == [80.0, 80.0, 80.0]


def test_sequences_come_from_m1s_fasta_with_m2s_own_header_reader(tmp_path: Path) -> None:
    """A second header parser here would let a feature id mean two things across modules."""
    (tmp_path / "proteins.faa").write_text(
        f">fig|243273.25.peg.777 putative lipoprotein\n{SEQUENCE}\n"
        f">fig|243273.25.peg.778 another\nMKV\n"
    )

    sequences = load_sequences(tmp_path)

    assert sequences["fig|243273.25.peg.777"] == SEQUENCE
    assert sequences["fig|243273.25.peg.778"] == "MKV"


def test_a_missing_fasta_yields_no_sequences_rather_than_raising(tmp_path: Path) -> None:
    assert load_sequences(tmp_path / "absent") == {}


def test_backend_discovery_finds_nothing_when_nothing_is_installed() -> None:
    assert available_backend(tools=("definitely-not-a-real-command-54",)) is None


def test_the_dry_run_predicts_the_fixture_gap_without_network_or_gpu(tmp_path: Path) -> None:
    """#54's last acceptance check: the whole path runs with no credentials, no network
    and no GPU."""
    run_dir = tmp_path / "run"

    assert main(["--dry-run", "--predict", "--run", str(run_dir)]) == 0

    structures = read_report(run_dir)["structures"]
    validate("structures", structures)

    predicted = [r for r in structures if r["collection_status"] == "predicted"]
    assert len(predicted) == 1
    record = predicted[0]
    assert record["feature_id"] == "fig|243273.25.peg.777"
    assert record["source"] == "predicted"
    assert record["usable_for_docking"] is True
    assert record["sequence_length"] == 60
    assert (run_dir / record["path"]).exists()
    assert record["quality"]["observed"]["coverage"] == pytest.approx(1.0)
    assert record["prediction"]["seed"] == 7

    # Nothing that already had a structure was re-predicted.
    assert sum(1 for r in structures if r["source"] == "pdb") == 4
    assert not [r for r in structures if r["collection_status"] == "prediction_required"]

    manifest = json.loads((run_dir / "m3_fold" / "run.json").read_text())["prediction"]
    assert manifest["enabled"] is True
    assert (manifest["attempted"], manifest["predicted"], manifest["failed"]) == (1, 1, 0)
    assert manifest["still_without_structure"] == []
    assert manifest["skipped_existing_structure"] == 4


def test_prediction_is_off_unless_asked_for(tmp_path: Path) -> None:
    """M3 collecting structures must not start predicting them because a gap appeared."""
    run_dir = tmp_path / "run"

    assert main(["--dry-run", "--run", str(run_dir)]) == 0

    structures = read_report(run_dir)["structures"]
    gaps = [r for r in structures if r["collection_status"] == "prediction_required"]
    assert len(gaps) == 1
    assert "prediction" not in gaps[0]


def test_a_predicted_record_still_satisfies_the_structures_contract(tmp_path: Path) -> None:
    structures = [_gap()]

    def predictor(feature_id: str, sequence: str) -> Prediction:
        return Prediction(coordinates=_pdb([85.0] * 60), backend="esmfold")

    predict_missing(
        structures,
        tmp_path,
        predictor,
        {"fig|1.1.peg.1": SEQUENCE},
        quality_thresholds=QualityThresholds(),
        backend_name="esmfold",
    )

    validate("structures", structures)
