"""Offline end-to-end test for the M3 existing-structure collector."""

from __future__ import annotations

import json
from pathlib import Path

from s2f.common.io import read_report
from s2f.common.schema import validate
from s2f.m3_fold.__main__ import main


def test_dry_run_collects_fixture_structures_without_network(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"

    assert main(["--dry-run", "--run", str(run_dir)]) == 0

    report = read_report(run_dir)
    structures = report["structures"]
    assert len(structures) == 5
    # Four of the five have a reusable structure. The fifth has none, and without
    # --predict this command leaves it as a declared gap rather than quietly dropping it.
    collected = [r for r in structures if r["collection_status"] == "collected"]
    gaps = [r for r in structures if r["collection_status"] == "prediction_required"]
    assert len(collected) == 4 and len(gaps) == 1
    assert {record["source"] for record in collected} == {"pdb"}
    assert all(record["usable_for_docking"] is True for record in collected)
    assert all(record["quality_gate"]["provisional"] is True for record in collected)
    assert all((run_dir / record["path"]).exists() for record in collected)
    assert all("elapsed_seconds" in record for record in structures)
    assert all(record["method"] == "download_existing_structure" for record in collected)
    assert all("params" in record for record in structures)
    # A gap is not a judgement: the quality gate never ran on it.
    assert gaps[0]["usable_for_docking"] is None
    validate("structures", structures)

    manifest = json.loads((run_dir / "m3_fold" / "run.json").read_text())
    assert manifest["module"] == "m3_fold"
    assert manifest["command"][-2:] == ["--run", str(run_dir)]
    assert manifest["counts"]["selected"] == 5
    assert manifest["counts"]["collected"] == 4
    assert manifest["counts"]["prediction_required"] == 1
    assert manifest["counts"]["usable_for_docking"] == 4
    assert manifest["prediction"] == {"enabled": False,
                                      "reason": "--predict was not passed"}
    assert manifest["counts"]["not_usable_for_docking"] == 0
    # The one gap: no coordinates, so no verdict. Counted apart from a model the
    # gate judged unusable, which is what not_usable_for_docking means.
    assert manifest["counts"]["quality_pending"] == 1
    assert manifest["parameters"]["confidence_gate_applied"] is True
    assert manifest["counts"]["failed"] == 0
    assert len(manifest["input_report_sha256"]) == 64
    assert len(manifest["output_report_sha256"]) == 64
    assert manifest["input_report_sha256"] != manifest["output_report_sha256"]
    assert manifest["environment"]["python"]
    assert "commit" in manifest["git"]

    # M3 replaces only its own section; the fixture's other module sections survive.
    assert "proteins" in report
    assert "kg" in report
    assert "ligands" in report


def test_the_dry_run_defines_a_site_from_the_holo_fixture(tmp_path: Path) -> None:
    """#14, offline: 6MU0 binds ribose-5-phosphate, and its site reaches report.json."""
    run_dir = tmp_path / "run"
    assert main(["--dry-run", "--run", str(run_dir)]) == 0

    structures = read_report(run_dir)["structures"]
    holo = [record for record in structures if record["accession"] == "6MU0_1"]
    assert len(holo) == 1
    pockets = holo[0]["pockets"]
    assert len(pockets) == 1
    assert pockets[0]["component"] == "5RP"
    assert pockets[0]["aligned_to_known_site"] is True
    assert len(pockets[0]["residues"]) >= 5
    validate("structures", structures)

    # The three apo proteins get no pocket, and each says why rather than looking unexamined.
    # The unstructured protein is excluded: it has no coordinates to search at all,
    # which is a different thing from having been searched and found pocket-free.
    apo = [record for record in structures
           if not record["pockets"] and record.get("pocket_search")]
    assert len(apo) == 3
    assert all(record["pocket_search"]["status"] == "no_pocket" for record in apo)
    assert all("P2Rank" in record["pocket_search"]["reason"] for record in apo)

    counts = json.loads((run_dir / "m3_fold" / "run.json").read_text())["counts"]
    assert counts["with_pocket"] == 1
    assert counts["usable_pockets"] == 1
    assert counts["cofactor_required_pockets"] == 0
    # 5RP is this enzyme's own substrate, not a cofactor every organism carries.
    assert counts["cofactor_sites"] == 0
    assert pockets[0]["component_kind"] == "ligand"


def test_the_dry_run_prepares_a_receptor_and_a_box(tmp_path: Path) -> None:
    """#14 part B, offline and with no preparation tool required."""
    run_dir = tmp_path / "run"
    assert main(["--dry-run", "--run", str(run_dir), "--no-receptors"]) == 0
    assert not (run_dir / "receptors").exists()

    run_dir = tmp_path / "with"
    assert main(["--dry-run", "--run", str(run_dir)]) == 0

    holo = [r for r in read_report(run_dir)["structures"] if r["accession"] == "6MU0_1"][0]
    receptor = holo["receptor"]
    assert receptor["chains"] == ["A"]
    assert receptor["atoms"] > 100
    # The feature id ends in a number, which must survive the filename.
    assert receptor["pdb_path"].endswith("peg.463.pdb")
    assert (run_dir / receptor["pdb_path"]).exists()
    # Fidelity depends on what is installed, so assert the honesty rule, not the tool.
    assert receptor["fidelity"] in {"full", "pdb_only", "reduced"}
    if receptor["fidelity"] == "pdb_only":
        assert receptor["pdbqt_path"] is None

    box = holo["pockets"][0]["box"]
    assert {"center_x", "size_x", "atoms"} <= set(box)

    counts = json.loads((run_dir / "m3_fold" / "run.json").read_text())["counts"]
    assert counts["receptors_prepared"] == 1
    assert counts["search_boxes"] == 1
