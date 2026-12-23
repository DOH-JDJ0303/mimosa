#!/usr/bin/env python3
"""
summary.py

Post-selection reporting for the reference-selection pipeline.

This module joins two things the rest of the pipeline keeps deliberately
separate:

* the query-side nucleotide accounting from ``choose.assign_contigs`` (which
  contig is explained by which selected reference), and
* the taxonomy carried on each reference's metadata, exposed by
  ``References.taxonomy``.

From that join it writes two user-facing tables to ``outdir``:

``coverage-summary.csv``
    How much of the input assembly (by total nucleotide content) is explained,
    broken down at both the ``taxon`` and ``species`` level. Each contig is
    attributed *whole* to the taxonomy of its assigned reference, and its full
    length counts toward that bucket. Two reserved labels can appear:

    * ``no reference`` - the contig was not assigned to any selected reference;
    * ``no taxonomy``  - the contig's reference carries no value at that level.

``reference-summary.csv``
    The number of selected references in each (taxon, segment) and
    (species, segment) combination. A missing field is reported as
    ``no taxonomy``.

Nothing here changes selection; it only reports on a completed run. These are
final deliverables, so callers should point ``outdir`` at the run's output
directory, not the (optionally discarded) working directory.
"""

from __future__ import annotations

import csv
import logging
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

LOGGER = logging.getLogger(__name__)

# Reserved bucket labels.
NO_REFERENCE = "no reference"   # contig not assigned to any selected reference
NO_TAXONOMY = "no taxonomy"     # reference (or field) carries no taxonomy value

# Taxonomy levels reported for nucleotide coverage and reference counts.
LEVELS = ("taxon", "species")


# ---------------------------------------------------------------------- #
# computation
# ---------------------------------------------------------------------- #

def _coverage_by_level(
    refs,
    assignments: dict[str, dict[str, Any]],
    query_contigs: dict[str, int],
    level: str,
) -> dict[str, dict[str, int]]:
    """
    Bucket total query nucleotides by the taxonomy of each contig's reference.

    Every contig is attributed as a whole to a single bucket using its full
    length from ``query_contigs`` (falling back to the length recorded in the
    assignment). Unassigned contigs land in ``no reference``; assigned contigs
    whose reference has no value at ``level`` land in ``no taxonomy``.
    """
    buckets: dict[str, dict[str, int]] = defaultdict(
        lambda: {"nucleotides": 0, "contigs": 0}
    )

    for contig in set(query_contigs) | set(assignments):
        entry = assignments.get(contig)
        length = query_contigs.get(
            contig, entry["contig_length"] if entry else 0
        )

        if entry is None or entry.get("reference") is None:
            label = NO_REFERENCE
        else:
            value = refs.taxonomy(entry["reference"]).get(level)
            label = value if value else NO_TAXONOMY

        buckets[label]["nucleotides"] += length
        buckets[label]["contigs"] += 1

    return buckets


def _reference_counts(
    refs, names: Iterable[str], level: str
) -> dict[tuple[str, str], int]:
    """Count references per (level value, segment); missing fields -> no taxonomy."""
    counts: dict[tuple[str, str], int] = defaultdict(int)
    for name in names:
        tax = refs.taxonomy(name)
        value = tax.get(level) or NO_TAXONOMY
        segment = tax.get("segment")
        segment = str(segment) if segment not in (None, "") else NO_TAXONOMY
        counts[(value, segment)] += 1
    return counts


def _sorted_buckets(buckets: dict[str, dict[str, int]]):
    """Real categories first (largest nucleotide share first), reserved labels last."""
    def key(item):
        label, stats = item
        reserved = label in (NO_REFERENCE, NO_TAXONOMY)
        return (reserved, -stats["nucleotides"], label)
    return sorted(buckets.items(), key=key)


# ---------------------------------------------------------------------- #
# writers
# ---------------------------------------------------------------------- #

def _write_coverage_summary(
    refs, assignments, query_contigs, path: Path
) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    total_nt = sum(query_contigs.values())

    per_level = {
        level: _coverage_by_level(refs, assignments, query_contigs, level)
        for level in LEVELS
    }

    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["level", "category", "contigs", "nucleotides", "percent"])
        for level in LEVELS:
            for label, stats in _sorted_buckets(per_level[level]):
                pct = 100.0 * stats["nucleotides"] / total_nt if total_nt else 0.0
                writer.writerow([
                    level, label, stats["contigs"], stats["nucleotides"],
                    f"{pct:.4f}",
                ])

    # "no reference" is level-independent, so either pass gives the covered total.
    no_ref_nt = per_level["taxon"].get(NO_REFERENCE, {}).get("nucleotides", 0)
    covered_nt = total_nt - no_ref_nt
    pct_covered = 100.0 * covered_nt / total_nt if total_nt else 0.0
    LOGGER.info(
        f"Input covered by a reference: {covered_nt:,}/{total_nt:,} bp "
        f"({pct_covered:.1f}%)"
    )
    LOGGER.info(f"Wrote coverage summary to {path}")
    return path


def _write_reference_summary(refs, names: Iterable[str], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(names)

    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["level", "category", "segment", "num_references"])
        for level in LEVELS:
            counts = _reference_counts(refs, names, level)

            def key(item):
                (value, segment), _ = item
                return (value == NO_TAXONOMY, value, segment)

            for (value, segment), n in sorted(counts.items(), key=key):
                writer.writerow([level, value, segment, n])

    LOGGER.info(
        f"Wrote reference summary to {path} (references={len(names)})"
    )
    return path


# ---------------------------------------------------------------------- #
# entry point
# ---------------------------------------------------------------------- #

def write_summary(
    refs,
    assignments: dict[str, dict[str, Any]],
    query_contigs: dict[str, int],
    outdir: str | Path,
    names: Iterable[str] | None = None,
    coverage_file: str = "coverage-summary.csv",
    reference_file: str = "reference-summary.csv",
) -> tuple[Path, Path]:
    """
    Write the coverage and reference summaries to ``outdir``.

    Parameters
    ----------
    refs:
        The ``References`` instance (provides ``taxonomy`` and ``selected``).
    assignments:
        Contig -> assignment mapping from ``choose.assign_contigs``.
    query_contigs:
        ``{contig: length}`` for the whole query assembly; the coverage
        denominator and the source of full contig lengths.
    outdir:
        Directory for the two CSVs. These are final outputs, so pass the run's
        output directory, not the working directory.
    names:
        References to break down in the reference summary. Defaults to the
        current selection (``refs.selected``).
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if names is None:
        names = sorted(refs.selected)

    coverage_path = _write_coverage_summary(
        refs, assignments, query_contigs, outdir / coverage_file
    )
    reference_path = _write_reference_summary(
        refs, names, outdir / reference_file
    )
    return coverage_path, reference_path