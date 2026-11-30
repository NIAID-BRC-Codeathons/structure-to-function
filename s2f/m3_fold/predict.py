"""Predict structures for selected proteins with no reusable PDB or AFDB model (#54).

`collect.py` ends with a `prediction_required` record for every selected protein it could
not find an existing structure for. That record is a placeholder: it names a gap and stops.
This module fills the gap, or records an explicit, readable failure for it.

Three rules shape the design.

**Nothing with an existing structure is ever predicted.** The only records touched are those
`collect.py` marked `prediction_required`. Prediction is expensive and a predicted model is
weaker evidence than an experimental one, so re-predicting a protein that already has a
structure would be both wasteful and a quiet downgrade. `plan_predictions` is the single
place that decides, and it is tested directly.

**A backend is discovered, never installed or assumed.** `available_backend` looks on PATH
and returns None when nothing is there, the same contract `receptor.available_tool` and M2's
annotation providers keep. A run with no backend reports that it predicted nothing and why;
it does not fail, and it does not pretend the proteins have no structure.

**A prediction carries its provenance or it does not count.** Backend, version, parameters,
seed, job id, runtime and output path are recorded for every attempt, successful or not.
A coordinate file whose origin cannot be reconstructed is not evidence.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable

from ..m2_triage.bvbrc_input import _feature_id_from_header, _read_fasta
from .quality import QualityDecision, QualityThresholds, assess_structure

#: Local prediction CLIs, in the order we would rather have them. Discovery only: nothing
#: here is installed by this project and no path is hard-coded.
ESMFOLD_TOOLS = ("esmfold", "esm-fold")

#: The status `collect.py` writes for a protein it found no existing structure for. This is
#: the only status this module will act on.
PREDICTION_REQUIRED = "prediction_required"

#: Written when a prediction was attempted and did not produce a usable coordinate file.
PREDICTION_FAILED = "prediction_failed"

#: Written when a prediction produced coordinates, whatever the quality gate then decided.
PREDICTED = "predicted"

DEFAULT_TIMEOUT = 1800


class PredictionError(RuntimeError):
    """A prediction attempt failed for a reason worth showing a human."""


@dataclass(frozen=True)
class Prediction:
    """One model returned by a backend, with everything needed to reproduce it."""

    coordinates: bytes
    backend: str
    backend_version: str = ""
    #: ``cif`` or ``pdb``; decides the extension the coordinates are written under.
    fmt: str = "pdb"
    params: dict[str, Any] = field(default_factory=dict)
    seed: int | None = None
    job_id: str | None = None
    #: The backend's own summary confidence, when it reports one. Left None otherwise, and
    #: the quality gate then computes the mean from the per-residue values instead.
    mean_plddt: float | None = None

    @property
    def suffix(self) -> str:
        return ".cif" if self.fmt.lower().lstrip(".") == "cif" else ".pdb"


@dataclass(frozen=True)
class PredictionSummary:
    """What one prediction pass did to the structures section."""

    structures: list[dict[str, Any]]
    attempted: int
    predicted: int
    failed: int
    #: Records left untouched because they already had a structure.
    skipped: int
    backend: str | None
    usable_for_docking: int


#: A callable that turns a sequence into a model. Injected rather than imported so the whole
#: path can be tested with no backend, no network, no credentials and no GPU.
Predictor = Callable[[str, str], Prediction]


def available_backend(tools: Iterable[str] = ESMFOLD_TOOLS) -> str | None:
    """The first local prediction CLI on PATH, or None when there is none."""
    for tool in tools:
        if shutil.which(tool):
            return tool
    return None


def load_sequences(m1_dir: Path) -> dict[str, str]:
    """Feature id to amino-acid sequence, read from M1's protein FASTA.

    `report.json` carries no sequences -- it is an evidence document, not a sequence store --
    so prediction has to go back to M1's FASTA. M2's reader is reused rather than copied so
    that a feature id means exactly the same thing in both modules; a second header parser
    here is precisely the drift the data contract exists to prevent.
    """
    fasta = _find_fasta(m1_dir)
    if fasta is None:
        return {}
    sequences: dict[str, str] = {}
    for header, sequence in _read_fasta(fasta):
        feature_id, _ = _feature_id_from_header(header)
        if feature_id and sequence:
            sequences.setdefault(feature_id, sequence)
    return sequences


def _find_fasta(m1_dir: Path) -> Path | None:
    named = m1_dir / "proteins.faa"
    if named.exists():
        return named
    # *.faa only: a genome directory also holds nucleotide *.fna, which is not our input.
    candidates = sorted(m1_dir.glob("*.faa"))
    return candidates[0] if candidates else None


def plan_predictions(structures: list[dict[str, Any]], limit: int = 0) -> list[int]:
    """Indices of the records that may be predicted, newest policy in one place.

    A record qualifies only when `collect.py` marked it `prediction_required`. Anything that
    already has a structure -- collected, failed-but-present, or previously predicted -- is
    left alone, which is the guarantee that an existing PDB or AFDB model is never
    resubmitted for prediction.
    """
    indices = [
        index
        for index, record in enumerate(structures)
        if record.get("collection_status") == PREDICTION_REQUIRED
    ]
    return indices[:limit] if limit and limit > 0 else indices


def predict_missing(
    structures: list[dict[str, Any]],
    run_dir: Path,
    predictor: Predictor | None,
    sequences: dict[str, str],
    *,
    quality_thresholds: QualityThresholds | None = None,
    backend_name: str | None = None,
    limit: int = 0,
    clock: Callable[[], float] = time.monotonic,
    now: Callable[[], datetime] = lambda: datetime.now(timezone.utc),
) -> PredictionSummary:
    """Fill every `prediction_required` record, or say in the record why it could not be.

    `structures` is modified in place and also returned, so the caller writes the section
    once. Nothing outside the `structures` section is touched.
    """
    thresholds = quality_thresholds or QualityThresholds()
    targets = plan_predictions(structures, limit)
    out_dir = run_dir / "structures"

    predicted = failed = 0
    for index in targets:
        record = structures[index]
        feature_id = str(record.get("feature_id") or "")
        started = clock()

        if predictor is None:
            structures[index] = _unattempted_record(
                record,
                "no prediction backend available: none of "
                f"({', '.join(ESMFOLD_TOOLS)}) is on PATH and no predictor was supplied",
            )
            continue

        sequence = sequences.get(feature_id, "")
        if not sequence:
            structures[index] = _failure_record(
                record,
                backend_name,
                f"no sequence for {feature_id} in M1's protein FASTA; nothing to predict",
                elapsed=clock() - started,
                now=now,
            )
            failed += 1
            continue

        try:
            prediction = predictor(feature_id, sequence)
        except (PredictionError, OSError, ValueError, subprocess.SubprocessError) as exc:
            structures[index] = _failure_record(
                record, backend_name, str(exc), elapsed=clock() - started, now=now
            )
            failed += 1
            continue

        if not prediction.coordinates:
            structures[index] = _failure_record(
                record,
                prediction.backend or backend_name,
                "prediction backend returned no coordinates",
                elapsed=clock() - started,
                now=now,
            )
            failed += 1
            continue

        out_dir.mkdir(parents=True, exist_ok=True)
        path = out_dir / f"{_safe_name(feature_id)}_predicted{prediction.suffix}"
        path.write_bytes(prediction.coordinates)

        decision = assess_structure(
            PREDICTED,
            {"mean_plddt": prediction.mean_plddt, "sequence_length": len(sequence)},
            prediction.coordinates,
            thresholds,
        )
        structures[index] = _success_record(
            record,
            prediction,
            path=path,
            run_dir=run_dir,
            sequence=sequence,
            decision=decision,
            elapsed=clock() - started,
            now=now,
        )
        predicted += 1

    usable = sum(record.get("usable_for_docking") is True for record in structures)
    return PredictionSummary(
        structures=structures,
        attempted=len(targets),
        predicted=predicted,
        failed=failed,
        skipped=len(structures) - len(targets),
        backend=backend_name,
        usable_for_docking=usable,
    )


def _provenance(
    prediction: Prediction | None,
    backend_name: str | None,
    *,
    elapsed: float,
    now: Callable[[], datetime],
) -> dict[str, Any]:
    """Everything needed to reconstruct one attempt, successful or not."""
    return {
        "backend": (prediction.backend if prediction else None) or backend_name,
        "backend_version": (prediction.backend_version if prediction else "") or None,
        "params": dict(prediction.params) if prediction else {},
        "seed": prediction.seed if prediction else None,
        "job_id": prediction.job_id if prediction else None,
        "attempted_utc": now().isoformat(),
        "elapsed_seconds": round(elapsed, 6),
    }


def _success_record(
    record: dict[str, Any],
    prediction: Prediction,
    *,
    path: Path,
    run_dir: Path,
    sequence: str,
    decision: QualityDecision,
    elapsed: float,
    now: Callable[[], datetime],
) -> dict[str, Any]:
    updated = dict(record)
    updated.update(
        {
            "source": PREDICTED,
            "accession": None,
            "path": _relative(path, run_dir),
            "confidence": decision.details.get("observed", {}).get("mean_plddt"),
            "confidence_metric": "mean_plddt",
            "source_version": prediction.backend_version or None,
            "release_date": None,
            "method": "predicted_structure",
            "params": {
                "backend": prediction.backend,
                "selection_policy": "predict_when_no_existing_structure",
                "confidence_gate_applied": True,
                **dict(prediction.params),
            },
            "collection_status": PREDICTED,
            "usable_for_docking": decision.usable_for_docking,
            "reason": decision.reason,
            "quality": decision.details,
            "prediction": _provenance(prediction, prediction.backend, elapsed=elapsed, now=now),
            "sequence_length": len(sequence),
            "elapsed_seconds": round(elapsed, 6),
        }
    )
    # The placeholder carried no pockets by construction. Pocket search for a predicted model
    # is a separate decision (#14 reads sites from a holo template, which a prediction has
    # none of), so the key is left as it was rather than invented here.
    updated.setdefault("pockets", [])
    return updated


def _failure_record(
    record: dict[str, Any],
    backend_name: str | None,
    reason: str,
    *,
    elapsed: float,
    now: Callable[[], datetime],
) -> dict[str, Any]:
    updated = dict(record)
    updated.update(
        {
            "source": PREDICTED,
            "path": None,
            "confidence": None,
            "confidence_metric": None,
            "method": "predicted_structure",
            "collection_status": PREDICTION_FAILED,
            # Not False: the gate never ran. A failed prediction is not a model judged
            # unusable, and the two must not read the same downstream (#90's discipline).
            "usable_for_docking": None,
            "reason": reason,
            "prediction": _provenance(None, backend_name, elapsed=elapsed, now=now),
            "elapsed_seconds": round(elapsed, 6),
        }
    )
    return updated


def _unattempted_record(record: dict[str, Any], reason: str) -> dict[str, Any]:
    """No backend ran, so the record keeps its gap status and gains an explanation.

    This is deliberately not a failure. "We could not try" and "we tried and it did not
    work" are different claims, and a run with no backend installed must not report the
    second.
    """
    updated = dict(record)
    updated["prediction"] = {"attempted": False, "reason": reason}
    return updated


def _relative(path: Path, run_dir: Path) -> str:
    try:
        return str(path.relative_to(run_dir))
    except ValueError:
        return str(path)


def _safe_name(feature_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", feature_id).strip("_") or "protein"


def local_esmfold_predictor(
    tool: str,
    *,
    workdir: Path,
    seed: int | None = None,
    timeout: int = DEFAULT_TIMEOUT,
    extra_args: tuple[str, ...] = (),
) -> Predictor:
    """A `Predictor` that shells out to a local ESMFold-style CLI.

    The contract assumed is the common one: the tool reads a FASTA and writes a PDB into an
    output directory. Nothing is installed here, and the tool's own version string is
    recorded so a model can be tied to the code that produced it.
    """

    def predict(feature_id: str, sequence: str) -> Prediction:
        job_dir = workdir / _safe_name(feature_id)
        job_dir.mkdir(parents=True, exist_ok=True)
        fasta = job_dir / "query.faa"
        fasta.write_text(f">{feature_id}\n{sequence}\n", encoding="ascii")

        command = [tool, "-i", str(fasta), "-o", str(job_dir), *extra_args]
        env = dict(os.environ)
        if seed is not None:
            env["PYTHONHASHSEED"] = str(seed)
        try:
            finished = subprocess.run(
                command, capture_output=True, text=True, timeout=timeout, env=env
            )
        except subprocess.TimeoutExpired as exc:
            raise PredictionError(f"{tool} timed out after {timeout}s") from exc
        except OSError as exc:
            raise PredictionError(f"{tool} could not be run: {exc}") from exc
        if finished.returncode != 0:
            detail = (finished.stderr or finished.stdout or "").strip().splitlines()
            tail = detail[-1] if detail else "no output"
            raise PredictionError(f"{tool} exited {finished.returncode}: {tail}")

        produced = sorted(job_dir.glob("*.pdb")) or sorted(job_dir.glob("*.cif"))
        if not produced:
            raise PredictionError(f"{tool} wrote no coordinate file into {job_dir}")
        model = produced[0]
        return Prediction(
            coordinates=model.read_bytes(),
            backend=tool,
            backend_version=_tool_version(tool),
            fmt=model.suffix.lstrip("."),
            params={"command": command, "timeout_seconds": timeout},
            seed=seed,
        )

    return predict


def _tool_version(tool: str) -> str:
    for flag in ("--version", "-V"):
        try:
            finished = subprocess.run(
                [tool, flag], capture_output=True, text=True, timeout=30, check=False
            )
        except (OSError, subprocess.SubprocessError):
            return ""
        text = (finished.stdout or finished.stderr or "").strip()
        if finished.returncode == 0 and text:
            return text.splitlines()[0][:120]
    return ""


def fixture_predictor(fixture_dir: Path) -> Predictor:
    """A `Predictor` backed by committed files, for `--dry-run` and tests.

    It makes the whole prediction path exercisable with no backend, no network, no
    credentials and no GPU, which is what issue #54's last acceptance check asks for. A
    missing fixture raises rather than returning something empty, so a dry run that is
    silently predicting nothing cannot pass unnoticed.
    """

    def predict(feature_id: str, sequence: str) -> Prediction:
        name = _safe_name(feature_id)
        for suffix in (".pdb", ".cif"):
            path = fixture_dir / f"{name}_predicted{suffix}"
            if path.exists():
                meta_path = path.with_suffix(".json")
                meta = (
                    json.loads(meta_path.read_text(encoding="utf-8"))
                    if meta_path.exists()
                    else {}
                )
                return Prediction(
                    coordinates=path.read_bytes(),
                    backend=str(meta.get("backend") or "fixture"),
                    backend_version=str(meta.get("backend_version") or "dry-run"),
                    fmt=suffix.lstrip("."),
                    params=dict(meta.get("params") or {"fixture": path.name}),
                    seed=meta.get("seed"),
                    job_id=meta.get("job_id"),
                    mean_plddt=meta.get("mean_plddt"),
                )
        raise PredictionError(
            f"no prediction fixture for {feature_id} in {fixture_dir} "
            f"(expected {name}_predicted.pdb or .cif)"
        )

    return predict
