"""Collect existing structures for proteins selected by M2.

    python -m s2f.m3_fold --run runs/<run_id> [--offline] [--dry-run]

This issue-13 slice collects PDB/AlphaFold DB structures and applies a provisional,
configurable quality gate. Prediction is intentionally not part of this command yet.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from ..common.http import CachedJsonClient, DownloadedFile
from ..common.io import read_report, report_path, update_section
from .collect import StructureCandidate, collect_existing
from .predict import (
    ESMFOLD_TOOLS,
    available_backend,
    fixture_predictor,
    load_sequences,
    local_esmfold_predictor,
    predict_missing,
)
from .quality import POLICY_VERSION, QualityThresholds

REPO_ROOT = Path(__file__).resolve().parents[2]
REPORT_FIXTURE = REPO_ROOT / "fixtures" / "report.fixture.json"
STRUCTURE_FIXTURES = REPO_ROOT / "fixtures" / "m3"
PREDICTION_FIXTURES = STRUCTURE_FIXTURES / "predictions"


def _seed_dry_run(run_dir: Path) -> None:
    if report_path(run_dir).exists():
        return
    fixture = json.loads(REPORT_FIXTURE.read_text(encoding="utf-8"))
    for key, value in fixture.items():
        if key != "schema_version":
            update_section(run_dir, key, value)


def _fixture_fetch(candidate: StructureCandidate) -> DownloadedFile:
    name = candidate.accession.split("_", 1)[0] if candidate.source == "pdb" else candidate.accession
    path = STRUCTURE_FIXTURES / f"{name}.cif"
    if not path.exists():
        raise OSError(f"no offline structure fixture for {candidate.accession}")
    retrieved_at = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc)
    return DownloadedFile(path.read_bytes(), retrieved_at, from_cache=False)


def run(args: argparse.Namespace) -> int:
    started = datetime.now(timezone.utc)
    clock = time.monotonic()
    run_dir = Path(args.run)
    if args.dry_run:
        _seed_dry_run(run_dir)

    input_report = report_path(run_dir)
    report = read_report(run_dir)
    if "proteins" not in report:
        raise ValueError(f"{input_report} has no proteins section")
    input_report_sha256 = hashlib.sha256(input_report.read_bytes()).hexdigest()

    cache_dir: Path | None = None
    if args.dry_run:
        fetch = _fixture_fetch
    else:
        client = CachedJsonClient(offline=args.offline)
        cache_dir = Path(args.cache) if args.cache else run_dir / "cache" / "files"

        def fetch(candidate: StructureCandidate) -> DownloadedFile:
            assert cache_dir is not None
            return client.get_file("m3_structure", candidate.url, cache_dir=cache_dir)

    quality_thresholds = QualityThresholds(
        min_pdb_identity=args.min_pdb_identity,
        min_pdb_coverage=args.min_pdb_coverage,
        max_pdb_resolution=args.max_pdb_resolution,
        min_mean_plddt=args.min_mean_plddt,
        min_afdb_coverage=args.min_afdb_coverage,
        min_local_plddt=args.min_local_plddt,
        min_predicted_coverage=args.min_predicted_coverage,
    )
    summary = collect_existing(
        report,
        run_dir,
        fetch,
        limit=args.limit,
        quality_thresholds=quality_thresholds,
        receptors=args.receptors,
        pdbqt_fallback=args.pdbqt_fallback,
    )
    prediction = None
    if args.predict:
        prediction = _predict(args, run_dir, summary.structures, quality_thresholds)

    update_section(run_dir, "structures", summary.structures)
    _write_manifest(
        run_dir,
        args,
        summary,
        started=started,
        elapsed_seconds=time.monotonic() - clock,
        input_report_sha256=input_report_sha256,
        cache_dir=cache_dir,
        quality_thresholds=quality_thresholds,
        prediction=prediction,
    )

    print(
        f"{summary.selected} selected proteins: {summary.collected} existing structures collected, "
        f"{summary.prediction_required} require prediction, {summary.failed} failed; "
        f"{sum(record.get('usable_for_docking') is True for record in summary.structures)} "
        "passed the provisional quality gate."
    )
    if prediction is not None:
        if prediction.backend is None:
            # Not a failure. No backend installed means we could not try, which is a
            # different claim from trying and failing, and the line must not blur them.
            print(
                f"Prediction: no backend on PATH ({', '.join(ESMFOLD_TOOLS)}); "
                f"{prediction.attempted} proteins still have no structure."
            )
        else:
            print(
                f"Prediction ({prediction.backend}): {prediction.predicted} of "
                f"{prediction.attempted} predicted, {prediction.failed} failed."
            )
    return 0 if summary.failed == 0 else 1


def _predict(
    args: argparse.Namespace,
    run_dir: Path,
    structures: list[dict],
    quality_thresholds: QualityThresholds,
):
    """Fill the structural gaps `collect_existing` left, in place."""
    if args.dry_run:
        backend, predictor = "fixture", fixture_predictor(PREDICTION_FIXTURES)
        sequences = load_sequences(STRUCTURE_FIXTURES / "sequences")
    else:
        backend = args.prediction_backend or available_backend()
        sequences = load_sequences(Path(args.m1) if args.m1 else run_dir / "m1")
        predictor = (
            local_esmfold_predictor(
                backend,
                workdir=run_dir / "m3_fold" / "predictions",
                seed=args.prediction_seed,
                timeout=args.prediction_timeout,
            )
            if backend
            else None
        )
    return predict_missing(
        structures,
        run_dir,
        predictor,
        sequences,
        quality_thresholds=quality_thresholds,
        backend_name=backend,
        limit=args.prediction_limit,
    )


def _write_manifest(
    run_dir: Path,
    args: argparse.Namespace,
    summary,
    *,
    started: datetime,
    elapsed_seconds: float,
    input_report_sha256: str,
    cache_dir: Path | None,
    quality_thresholds: QualityThresholds,
    prediction=None,
) -> None:
    finished = datetime.now(timezone.utc)
    source_counts = Counter(record["source"] for record in summary.structures)
    manifest = {
        "module": "m3_fold",
        "docs": "docs/03-m3-fold.md",
        "issue": 13,
        "started_utc": started.isoformat(),
        "finished_utc": finished.isoformat(),
        "elapsed_seconds": round(elapsed_seconds, 6),
        "command": getattr(args, "command", None),
        "input_report": str(report_path(run_dir)),
        "input_report_sha256": input_report_sha256,
        "output_report_sha256": hashlib.sha256(report_path(run_dir).read_bytes()).hexdigest(),
        "output_dir": str(run_dir / "structures"),
        "cache_dir": str(cache_dir) if cache_dir is not None else None,
        "offline": args.offline,
        "dry_run": args.dry_run,
        "parameters": {
            "limit": args.limit,
            "selection_policy": "experimental_homolog_then_afdb",
            "confidence_gate_applied": True,
            "quality_gate": {
                "policy_version": POLICY_VERSION,
                "thresholds": quality_thresholds.as_dict(),
            },
        },
        "environment": {
            "python": platform.python_version(),
            "python_executable": sys.executable,
            "platform": platform.platform(),
        },
        "git": _git_state(),
        "counts": {
            "selected": summary.selected,
            "collected": summary.collected,
            "prediction_required": summary.prediction_required,
            "failed": summary.failed,
            "cache_hits": sum(record.get("cache_hit") is True for record in summary.structures),
            "sources": dict(sorted(source_counts.items())),
            "usable_for_docking": sum(
                record.get("usable_for_docking") is True for record in summary.structures
            ),
            "not_usable_for_docking": sum(
                record.get("usable_for_docking") is False for record in summary.structures
            ),
            "quality_pending": sum(
                record.get("usable_for_docking") is None for record in summary.structures
            ),
            # #14: how many selected proteins M3 could define a site for, and how many it
            # could not. A protein with no pocket is uncovered, not pocket-free.
            "with_pocket": sum(1 for record in summary.structures if record.get("pockets")),
            "pockets": sum(len(record.get("pockets") or []) for record in summary.structures),
            "usable_pockets": sum(
                1
                for record in summary.structures
                for pocket in record.get("pockets") or []
                if pocket.get("usable")
            ),
            "cofactor_required_pockets": sum(
                1
                for record in summary.structures
                for pocket in record.get("pockets") or []
                if pocket.get("cofactor_required")
            ),
            # A site whose occupant is ADP, FAD, heme and the like. Real, but a hit there is
            # cofactor-competitive and the host has the same site, so M4 should not read
            # these as interchangeable with the rest.
            "cofactor_sites": sum(
                1
                for record in summary.structures
                for pocket in record.get("pockets") or []
                if pocket.get("component_kind") == "cofactor"
            ),
            "no_pocket": dict(
                sorted(
                    Counter(
                        (record.get("pocket_search") or {}).get("reason", "")
                        for record in summary.structures
                        if not record.get("pockets")
                    ).items()
                )
            ),
            "holo_template_preferred": sum(
                1 for record in summary.structures if record.get("template_preference")
            ),
            "receptors_prepared": sum(
                1
                for record in summary.structures
                if (record.get("receptor") or {}).get("pdb_path")
            ),
            "receptors_docking_ready": sum(
                1
                for record in summary.structures
                if (record.get("receptor") or {}).get("fidelity") == "full"
            ),
            "search_boxes": sum(
                1
                for record in summary.structures
                for pocket in record.get("pockets") or []
                if pocket.get("box")
            ),
        },
        "failures": [
            {"feature_id": record["feature_id"], "reason": record.get("reason")}
            for record in summary.structures
            if record.get("collection_status") == "failed"
        ],
    }
    # #54. Absent when --predict was not passed, so "prediction was not run" and "prediction
    # ran and predicted nothing" are distinguishable in the manifest, not just in the log.
    if prediction is not None:
        manifest["prediction"] = {
            "enabled": True,
            "backend": prediction.backend,
            "backend_discovered_from": sorted(ESMFOLD_TOOLS),
            "attempted": prediction.attempted,
            "predicted": prediction.predicted,
            "failed": prediction.failed,
            "skipped_existing_structure": prediction.skipped,
            "usable_for_docking": prediction.usable_for_docking,
            "limit": args.prediction_limit,
            "seed": args.prediction_seed,
            "timeout_seconds": args.prediction_timeout,
            "failures": [
                {"feature_id": record["feature_id"], "reason": record.get("reason")}
                for record in summary.structures
                if record.get("collection_status") == "prediction_failed"
            ],
            "still_without_structure": [
                record["feature_id"]
                for record in summary.structures
                if record.get("collection_status") == "prediction_required"
            ],
        }
    else:
        manifest["prediction"] = {"enabled": False, "reason": "--predict was not passed"}
    out = run_dir / "m3_fold" / "run.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def _git_state() -> dict[str, object]:
    commit = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    status = subprocess.run(
        ["git", "status", "--porcelain", "--untracked-files=no"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    return {
        "commit": commit.stdout.strip() or None,
        "dirty": bool(status.stdout.strip()),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m s2f.m3_fold", description=__doc__)
    parser.add_argument("--run", default="runs/dev", help="run directory containing report.json")
    parser.add_argument("--limit", type=int, default=0, help="process only the first N selected proteins")
    parser.add_argument("--cache", default="", help="override the downloaded-file cache directory")
    parser.add_argument("--offline", action="store_true", help="use cached files; never call the network")
    parser.add_argument("--dry-run", action="store_true", help="use committed report and structure fixtures")
    gate = parser.add_argument_group("provisional quality gate")
    gate.add_argument(
        "--min-pdb-identity",
        type=float,
        default=0.25,
        help="minimum PDB-homolog sequence identity (default: 0.25)",
    )
    gate.add_argument(
        "--min-pdb-coverage",
        type=float,
        default=0.50,
        help="minimum PDB-homolog query coverage (default: 0.50)",
    )
    gate.add_argument(
        "--max-pdb-resolution",
        type=float,
        default=3.50,
        help="maximum X-ray/EM resolution in angstroms (default: 3.50)",
    )
    gate.add_argument(
        "--min-mean-plddt",
        type=float,
        default=70.0,
        help="minimum AFDB mean pLDDT (default: 70)",
    )
    gate.add_argument(
        "--min-afdb-coverage",
        type=float,
        default=0.80,
        help="minimum AFDB sequence coverage (default: 0.80)",
    )
    gate.add_argument(
        "--min-local-plddt",
        type=float,
        default=70.0,
        help="mask AFDB residues below this pLDDT (default: 70)",
    )
    gate.add_argument(
        "--min-predicted-coverage",
        type=float,
        default=0.90,
        help="minimum fraction of the query sequence a predicted model must cover "
             "(default: 0.90); catches a truncated model, not weak homology",
    )

    predict_group = parser.add_argument_group("structure prediction (#54)")
    predict_group.add_argument(
        "--predict",
        action="store_true",
        help="predict a structure for every selected protein with no PDB or AFDB model; "
             f"needs one of ({', '.join(ESMFOLD_TOOLS)}) on PATH, and reports that it "
             "predicted nothing when there is none",
    )
    predict_group.add_argument(
        "--prediction-backend",
        default="",
        help="force a prediction command instead of discovering one on PATH",
    )
    predict_group.add_argument(
        "--prediction-limit",
        type=int,
        default=0,
        help="predict at most N proteins (default: no limit)",
    )
    predict_group.add_argument(
        "--prediction-seed",
        type=int,
        default=None,
        help="seed recorded with every prediction and passed to the backend where it honours one",
    )
    predict_group.add_argument(
        "--prediction-timeout",
        type=int,
        default=1800,
        help="per-protein prediction timeout in seconds (default: 1800)",
    )
    parser.add_argument("--m1", default="", help="override the M1 directory holding proteins.faa")

    docking = parser.add_argument_group("receptor preparation (#14)")
    docking.add_argument(
        "--no-receptors",
        dest="receptors",
        action="store_false",
        help="skip receptor and search-box preparation for M4",
    )
    docking.add_argument(
        "--pdbqt-fallback",
        action="store_true",
        help="write a PDBQT with the built-in converter when no preparation tool is on "
             "PATH: AutoDock types but no added hydrogens and zero charges, so the result "
             "is recorded as reduced fidelity and is a smoke test, not a docking result",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(raw_argv)
    args.command = [sys.executable, "-m", "s2f.m3_fold", *raw_argv]
    if args.dry_run and args.run == "runs/dev":
        args.run = "runs/dry-run"
    try:
        return run(args)
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
