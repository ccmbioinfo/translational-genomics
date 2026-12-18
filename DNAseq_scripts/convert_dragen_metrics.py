#!/usr/bin/env python3
"""Convert DRAGEN mapping and WGS coverage metric CSVs to one-row TSV."""

from __future__ import annotations

import argparse
import csv
from collections import OrderedDict
from pathlib import Path
from typing import Iterable


MAPPING_SUFFIX = ".mapping_metrics.csv"
COVERAGE_SUFFIX = ".wgs_coverage_metrics.csv"

REQUIRED_COLUMNS = (
    "Total input reads",
    "Mapped reads",
    "Properly paired reads",
    "Number of duplicate marked reads",
    "Number of unique reads (excl. duplicate marked reads)",
    "Mapped bases",
    "Reads with MAPQ [40:inf) %",
    "Reads with MAPQ [30:40) %",
    "Reads with MAPQ [10:20) %",
    "Reads with MAPQ [ 0:10) %",
    "Reads with MAPQ NA (Unmapped reads) %",
    "Q30 bases %",
    "Insert length: mean",
    "PCT of genome with coverage [  20x: inf)",
    "Estimated sample contamination",
    "Average autosomal coverage over genome",
    "Median autosomal coverage over genome",
)


def sample_name(path: Path, suffix: str) -> str:
    """Return the sample prefix after validating the expected DRAGEN suffix."""
    if not path.name.endswith(suffix):
        raise ValueError(f"Expected filename ending in {suffix!r}: {path}")
    return path.name[: -len(suffix)]


def add_metric(metrics: OrderedDict[str, str], name: str, value: str) -> None:
    """Add a metric while rejecting conflicting duplicate values."""
    if name in metrics and metrics[name] != value:
        raise ValueError(
            f"Metric {name!r} has conflicting values: "
            f"{metrics[name]!r} and {value!r}"
        )
    metrics[name] = value


def read_summary_metrics(
    path: Path, section: str, metrics: OrderedDict[str, str]
) -> None:
    """Read one DRAGEN long-form CSV section into an ordered metric mapping."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for line_number, row in enumerate(csv.reader(handle), start=1):
            if not row or row[0].strip() != section:
                continue
            if len(row) < 4:
                raise ValueError(
                    f"Expected at least four fields in {path}:{line_number}: {row!r}"
                )

            # Summary records have a blank read-group/subsection field. This also
            # prevents per-read-group values from replacing the sample summary.
            if row[1].strip():
                continue

            name = row[2].strip()
            value = row[3].strip()
            if not name or not value:
                continue
            add_metric(metrics, name, value)

            # In DRAGEN mapping CSVs, column five is the percentage associated
            # with the count in column four. The annotation pipeline expects it
            # under the same metric name with " %" appended.
            if len(row) >= 5 and row[4].strip():
                percentage_name = name if name.endswith("%") else f"{name} %"
                add_metric(metrics, percentage_name, row[4].strip())


def convert(mapping_csv: Path, coverage_csv: Path, output_tsv: Path) -> None:
    """Convert the two DRAGEN CSVs and validate the annotation QC columns."""
    mapping_sample = sample_name(mapping_csv, MAPPING_SUFFIX)
    coverage_sample = sample_name(coverage_csv, COVERAGE_SUFFIX)
    if mapping_sample != coverage_sample:
        raise ValueError(
            "Input sample names do not match: "
            f"{mapping_sample!r} versus {coverage_sample!r}"
        )

    metrics: OrderedDict[str, str] = OrderedDict()
    read_summary_metrics(mapping_csv, "MAPPING/ALIGNING SUMMARY", metrics)
    read_summary_metrics(coverage_csv, "COVERAGE SUMMARY", metrics)

    missing = [column for column in REQUIRED_COLUMNS if column not in metrics]
    if missing:
        formatted = "\n  - ".join(missing)
        raise ValueError(f"Required pipeline metrics are missing:\n  - {formatted}")

    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(metrics),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow(metrics)


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Convert a sample's DRAGEN mapping_metrics.csv and "
            "wgs_coverage_metrics.csv into the one-row metrics TSV expected by "
            "CPHI-DRAGEN-anno."
        )
    )
    parser.add_argument("mapping_csv", type=Path)
    parser.add_argument("coverage_csv", type=Path)
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help=(
            "Output TSV path (default: <sample>.metrics.tsv in the current directory)"
        ),
    )
    return parser.parse_args(argv)


def main() -> None:
    args = parse_args()
    mapping_sample = sample_name(args.mapping_csv, MAPPING_SUFFIX)
    output = args.output or Path.cwd() / f"{mapping_sample}.metrics.tsv"
    convert(args.mapping_csv, args.coverage_csv, output)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
