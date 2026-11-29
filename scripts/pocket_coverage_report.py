#!/usr/bin/env python3
"""Report how far holo site transfer reaches on a genome, before M3 downloads anything.

    python scripts/pocket_coverage_report.py runs/hs11286 [runs/mgen_G37 ...]

M3 can only read a binding site out of an entry that binds something, so the ceiling on
pocket yield is fixed by M2's hits, not by anything M3 does. This asks that question
directly: of the selected proteins, how many have a holo template, what kind of component
defines the site, and how far the template is from the query.

The point of the kind split is that a site occupied by ADP or FAD is a real site but not
the same claim as a site shown to bind something drug-like -- see `component_kind` in
`s2f/m3_fold/pockets.py`, whose vocabulary this reuses rather than redefining.

Reads `m2_pdb/hits.tsv` and `m2_pdb/top50.tsv` only. No network, nothing downloaded.
Produces markdown, to paste into an issue.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from s2f.m2_triage.pdb_evidence import SequenceHit  # noqa: E402
from s2f.m2_triage.score import best_holo_hit, hit_qualifies  # noqa: E402
from s2f.m3_fold.pockets import component_kind  # noqa: E402

#: hits.tsv stores coverage directly; reconstruct a span that reproduces it, because
#: `SequenceHit.query_coverage` is derived rather than stored.
QUERY_LEN = 1000


def _float(value: str | None) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _components(value: str | None) -> list[str]:
    return [part.strip() for part in (value or "").replace(";", ",").split(",") if part.strip()]


def load_hits(path: Path) -> dict[str, list[SequenceHit]]:
    """Every PDB hit per feature, rebuilt as the objects the scoring code expects."""
    by_protein: dict[str, list[SequenceHit]] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            coverage = _float(row.get("query_coverage")) or 0.0
            evalue = _float(row.get("evalue"))
            hit = SequenceHit(
                entity_id=row["entity_id"],
                identity=_float(row.get("identity")) or 0.0,
                evalue=evalue if evalue is not None else 1.0,
                bitscore=_float(row.get("bitscore")) or 0.0,
                query_beg=1,
                query_end=max(1, round(coverage * QUERY_LEN)),
                query_length=QUERY_LEN,
                subject_length=QUERY_LEN,
                experimental_method=row.get("experimental_method", ""),
                resolution=_float(row.get("resolution")),
                organism=row.get("organism", ""),
                ligands=_components(row.get("ligands")),
                metals=_components(row.get("metals")),
            )
            by_protein.setdefault(row["feature_id"], []).append(hit)
    return by_protein


def selected_features(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t")
                if (row.get("selected") or "").strip().lower() in {"true", "1", "yes"}]


def report(run_dir: Path, organism: str = "") -> str:
    hits = load_hits(run_dir / "m2_pdb" / "hits.tsv")
    selected = selected_features(run_dir / "m2_pdb" / "top50.tsv")
    if not selected:
        return f"### {run_dir.name}\n\nNo selected proteins in `top50.tsv`.\n"

    kinds: Counter[str] = Counter()
    identities: list[float] = []
    cross_genus: list[float] = []
    organisms: Counter[str] = Counter()
    uncovered_with_apo = 0
    holo = 0

    for row in selected:
        protein_hits = hits.get(row["feature_id"], [])
        best = best_holo_hit(protein_hits)
        if best is None:
            if any(hit_qualifies(hit) for hit in protein_hits):
                uncovered_with_apo += 1
            continue
        holo += 1
        identities.append(best.identity * 100)
        genus = (best.organism or "").split()[0] if best.organism else "?"
        organisms[genus] += 1
        # The kind of the *strongest* site this template would yield. `find_holo_sites`
        # writes one pocket per bound component and ranks ligand > cofactor > metal, so an
        # entry holding both ADP and an inhibitor is counted by the inhibitor.
        names = {name.upper() for name in best.ligands}
        kinds[min((component_kind(name, names) for name in names),
                  key=lambda value: ("ligand", "cofactor", "metal").index(value),
                  default="metal")] += 1

    total = len(selected)
    lines = [f"### {run_dir.name}", "",
             f"{total} selected proteins; {len(hits)} of the genome's proteins have any PDB hit.",
             "",
             "| | n | share |", "| --- | ---: | ---: |",
             f"| Holo template found | {holo} | {holo / total:.0%} |"]
    for kind, label in (("ligand", "…site of a non-cofactor ligand"),
                        ("cofactor", "…site of a ubiquitous cofactor"),
                        ("metal", "…metal only")):
        if kinds[kind]:
            lines.append(f"| {label} | {kinds[kind]} | {kinds[kind] / total:.0%} |")
    lines.append(f"| No holo template | {total - holo} | {(total - holo) / total:.0%} |")
    if uncovered_with_apo:
        lines.append(f"| …but has a qualifying apo hit | {uncovered_with_apo} | "
                     f"{uncovered_with_apo / total:.0%} |")

    if identities:
        lines += ["", f"Template identity: median **{statistics.median(identities):.0f}%**, "
                      f"min {min(identities):.0f}%, "
                      f"{sum(1 for value in identities if value >= 90)} of {holo} at ≥ 90%."]
    if organisms:
        top = ", ".join(f"{name} ({count})" for name, count in organisms.most_common(5))
        lines += ["", f"Template organisms: {top}."]
        genus = organism.split()[0] if organism else ""
        borrowed = sum(count for name, count in organisms.items() if name != genus)
        if genus and borrowed:
            lines.append(f"{borrowed} of {holo} templates come from outside *{genus}* — "
                         "coverage here is borrowed from how well-studied the clade is, "
                         "not from this genome having been solved.")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run_dirs", nargs="+", type=Path,
                        help="run directories holding m2_pdb/hits.tsv and m2_pdb/top50.tsv")
    parser.add_argument("--organism", default="",
                        help="query organism, e.g. 'Klebsiella pneumoniae'. Only its genus is "
                             "used, to say how many templates are borrowed from elsewhere; "
                             "the run files do not record it.")
    args = parser.parse_args(argv)

    for run_dir in args.run_dirs:
        missing = [name for name in ("hits.tsv", "top50.tsv")
                   if not (run_dir / "m2_pdb" / name).exists()]
        if missing:
            print(f"### {run_dir.name}\n\nSkipped: no "
                  f"{', '.join(f'`m2_pdb/{name}`' for name in missing)}.\n")
            continue
        print(report(run_dir, args.organism))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
