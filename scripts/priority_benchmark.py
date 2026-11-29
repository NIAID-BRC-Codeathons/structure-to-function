#!/usr/bin/env python3
"""Measure `m1_priority`'s top band against the curated benchmark (issue #49).

    python scripts/priority_benchmark.py runs/hs11286 [--top 50]

Issue #49's whole point is the order of operations: measure first, record the number, and
only then change a weight. Tuning after seeing results and reporting the improved number is
pitfall #12 (triage bias), so this script exists to produce the *before* figure as much as
the after.

It recomputes `m1_priority` from `m1/genes_proteins.csv` and `m1/specialty_genes_all.csv`,
so it needs no network and does not depend on a run having written `report.json`.

Reports precision over the labelled features in the top band, recall of the positive set,
and -- more usefully than either -- which negative classes are polluting the top, since
that is what points at the rule to fix.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from s2f.m1_genome.priority import rank_proteins  # noqa: E402

DEFAULT_BENCHMARK = (Path(__file__).resolve().parents[1]
                     / "data/benchmarks/klebsiella_hs11286_priority.tsv")


def load_benchmark(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        return {row["patric_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def load_run(run_dir: Path) -> tuple[list[dict], list[dict]]:
    features = list(csv.DictReader((run_dir / "m1/genes_proteins.csv").open()))
    specialty_path = run_dir / "m1/specialty_genes_all.csv"
    specialty = (list(csv.DictReader(specialty_path.open()))
                 if specialty_path.exists() else [])
    return features, specialty


def measure(run_dir: Path, benchmark: dict[str, dict[str, str]], top_n: int) -> dict:
    features, specialty = load_run(run_dir)
    ranked = rank_proteins(features, specialty)
    products = {f.get("patric_id"): (f.get("product") or "") for f in features}

    ordered = sorted(ranked.items(), key=lambda kv: kv[1]["rank"])
    top = ordered[:top_n]
    top_ids = {fid for fid, _ in top}

    labelled_in_top = [(fid, benchmark[fid]) for fid in top_ids if fid in benchmark]
    hits = [row for _, row in labelled_in_top if row["label"] == "positive"]
    false_positives = [(fid, row) for fid, row in labelled_in_top
                       if row["label"] == "negative"]
    positives = [fid for fid, row in benchmark.items() if row["label"] == "positive"]

    unlabelled = len(top_ids) - len(labelled_in_top)
    precision = (len(hits) / len(labelled_in_top)) if labelled_in_top else None
    recall = (len(hits) / len(positives)) if positives else None

    return {
        "top_n": top_n,
        "total_features": len(ranked),
        "labelled_in_top": len(labelled_in_top),
        "unlabelled_in_top": unlabelled,
        "true_positives": len(hits),
        "false_positives": len(false_positives),
        "precision_over_labelled": precision,
        "recall_of_positive_set": recall,
        "positive_set_size": len(positives),
        "fp_by_class": Counter(row["class"] for _, row in false_positives),
        "missed_by_class": Counter(
            benchmark[fid]["class"] for fid in positives if fid not in top_ids),
        "fp_detail": [(ranked[fid]["rank"], ranked[fid]["score"], row["class"],
                       products.get(fid, "")[:58]) for fid, row in false_positives],
        "score_histogram": Counter(entry["score"] for entry in ranked.values()),
        "ceiling_ties": sum(1 for entry in ranked.values()
                            if entry["score"] == max(e["score"] for e in ranked.values())),
    }


def render(run_dir: Path, result: dict) -> str:
    lines = [f"## `m1_priority` vs benchmark — {run_dir.name}", "",
             f"Top {result['top_n']} of {result['total_features']} features. "
             f"{result['labelled_in_top']} are in the benchmark "
             f"({result['unlabelled_in_top']} unlabelled, neither credited nor penalised).",
             ""]

    precision = result["precision_over_labelled"]
    recall = result["recall_of_positive_set"]
    lines += ["| | |", "| --- | ---: |",
              f"| Precision over labelled top-{result['top_n']} | "
              + (f"**{precision:.0%}** ({result['true_positives']}/"
                 f"{result['labelled_in_top']})" if precision is not None else "n/a") + " |",
              f"| Recall of the positive set | "
              + (f"**{recall:.0%}** ({result['true_positives']}/"
                 f"{result['positive_set_size']})" if recall is not None else "n/a") + " |",
              f"| Tied at the score ceiling | {result['ceiling_ties']} |"]

    if result["fp_by_class"]:
        lines += ["", "**Negatives in the top band** — what is polluting the ranking:", "",
                  "| rank | score | class | product |", "| ---: | ---: | --- | --- |"]
        for rank, score, klass, product in sorted(result["fp_detail"]):
            lines.append(f"| {rank} | {score} | `{klass}` | {product} |")

    if result["missed_by_class"]:
        lines += ["", "**Positives missed**, by class:", ""]
        for klass, count in result["missed_by_class"].most_common():
            lines.append(f"- `{klass}`: {count}")

    histogram = result["score_histogram"]
    lines += ["", "**Score distribution** (a dip means a weight sum is near-unreachable):",
              "", "| score | n |", "| ---: | ---: |"]
    for score in sorted(histogram, reverse=True):
        lines.append(f"| {score} | {histogram[score]} |")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--top", type=int, default=50)
    parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    args = parser.parse_args(argv)

    if not (args.run_dir / "m1/genes_proteins.csv").exists():
        print(f"{args.run_dir}: no m1/genes_proteins.csv", file=sys.stderr)
        return 2
    print(render(args.run_dir, measure(args.run_dir, load_benchmark(args.benchmark),
                                       args.top)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
