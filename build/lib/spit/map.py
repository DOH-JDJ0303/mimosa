#!/usr/bin/env python3
"""
mapping.py

Alignment helpers for VAPER, backed by the minimap2 binary.

``map_query`` runs minimap2, parses the PAF it writes, and returns alignment
rows as dictionaries. Writing the PAF somewhere durable is optional - pass
``output`` for provenance and debugging, or omit it and a temporary file is used
and discarded.

Base-level alignment (``-c``) is on by default. This matters for anything that
consumes the ``matches`` column: without ``-c`` minimap2 reports approximate
mappings, where column 10 is the number of bases covered by chained minimizer
anchors rather than a residue match count, and column 11 is the larger of the
two spans rather than an alignment block length. Those two numbers agree with
the real ones only for near-identical sequence; across divergent references they
under-count matches near substitutions and over-count across small indels.

Chaining options (``-g``, ``-r``, ``-p``, ``-N``) default to ``None``, meaning
"whatever the preset sets". minimap2 applies flags in parse order, so passing
them unconditionally after ``-x`` silently overrides the preset - which is an
easy way to fragment chains that would otherwise extend cleanly.

minimap2 is an external binary, so it cannot be declared in
``[project.dependencies]``; install it with
``conda install -c bioconda minimap2``. :func:`have_minimap2` and the preflight
check in :func:`map_query` turn a missing binary into a clear error rather than
an obscure OSError.

``read_paf`` is kept for consuming PAF files produced elsewhere.
"""

from __future__ import annotations

import csv
import os
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    from vaper_utils import logging_config

    LOGGER = logging_config()
except ImportError:
    import logging

    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
    )
    LOGGER = logging.getLogger("mapping")


# Keys present on every row returned by map_query() and read_paf().
PAF_FIELDS = (
    "query", "qlen", "qstart", "qend", "strand",
    "target", "tlen", "tstart", "tend",
    "matches", "align", "qual",
    "tp", "primary", "base_level", "divergence", "nm", "cigar", "tags",
)


def have_minimap2() -> bool:
    """True if the minimap2 binary is on PATH."""
    return shutil.which("minimap2") is not None


def minimap2_version() -> str | None:
    """Return the installed minimap2 version, or None if it is unavailable."""
    if not have_minimap2():
        return None
    try:
        proc = subprocess.run(
            ["minimap2", "--version"],
            capture_output=True, text=True, check=True,
        )
    except (subprocess.CalledProcessError, OSError):
        return None
    return proc.stdout.strip() or None


def map_query(
    reference: str | Path,
    query: str | Path,
    output: str | Path | None = None,
    preset: str = "asm20",
    base_level: bool = True,
    eqx: bool = False,
    secondary: bool = True,
    best_n: int | None = None,
    min_secondary_ratio: float | None = None,
    bw: int | None = None,
    bw_long: int | None = None,
    max_gap: int | None = None,
    end_bonus: int | None = None,
    threads: int | None = None,
    extra_args: list[str] | None = None,
) -> list[dict[str, Any]]:
    """
    Align ``query`` against ``reference`` with minimap2 and return PAF rows.

    Parameters
    ----------
    reference, query:
        FASTA/FASTQ paths, optionally gzipped.
    output:
        Where to write the PAF. When omitted, a temporary file is used and
        removed afterwards; the parsed rows are returned either way. A matching
        ``.log`` file beside it captures minimap2's stderr.
    preset:
        minimap2 preset, ``-x`` (``asm5``, ``asm10``, ``asm20``, ``map-ont``,
        ...). Default ``asm20``. Use ``asm5`` for near-identical sequence: its
        harsher mismatch and gap-open penalties make it much less willing to
        jump off the true diagonal onto another copy of a repeat.
    base_level:
        Run base-level alignment, ``-c``. Default True. With it, ``matches`` is
        a real residue match count, ``align`` is the alignment block length, and
        rows carry ``cg:Z:``/``NM:i:``/``de:f:``. Without it minimap2 stops
        after chaining and the coordinates are anchor bounds, so alignments
        appear clipped at sequence ends by roughly the minimizer k-mer size.
    eqx:
        Emit ``=``/``X`` CIGAR operators instead of ``M``. Requires
        ``base_level``.
    secondary:
        Keep secondary alignments (``--secondary=yes``). ``False`` returns
        primary alignments only, both by flag and by post-filter.
    best_n:
        Maximum alignments retained per query, ``-N``. None leaves the preset
        value. Note that ``-p`` usually does more filtering than ``-N``.
    min_secondary_ratio:
        ``-p``; a secondary is kept only if it scores at least this fraction of
        the best chain. None leaves the preset value (0.8 for most presets).
    bw, bw_long:
        Chaining bandwidths, ``-r <bw>,<bw_long>``. None leaves the preset
        value (``asm*`` presets use ``1k,100k``). Setting these below the
        largest expected indel is a reliable way to split one alignment into
        several.
    max_gap:
        Maximum gap before a chain is broken, ``-g``. None leaves the preset
        value (``asm*`` presets use 10k).
    end_bonus:
        ``--end-bonus``; score bonus for reaching the end of a sequence. Raising
        it (e.g. 100) helps alignments run to the last base instead of stopping
        a few bases short. Only meaningful with ``base_level``.
    threads:
        ``-t``; defaults to ``os.cpu_count()``.
    extra_args:
        Additional raw minimap2 flags appended verbatim. Appended last, so they
        win over everything above.
    """
    if not have_minimap2():
        raise RuntimeError(
            "minimap2 not found on PATH (conda install -c bioconda minimap2)"
        )

    reference, query = str(reference), str(query)
    for label, path in (("reference", reference), ("query", query)):
        if not Path(path).is_file():
            raise FileNotFoundError(f"{label} file not found: {path}")

    if eqx and not base_level:
        raise ValueError("eqx=True requires base_level=True (--eqx needs -c)")
    if not base_level:
        LOGGER.warning(
            "base_level=False: minimap2 will report approximate mappings. "
            "'matches' counts anchor-covered bases, not residue matches, and "
            "alignments will stop short of sequence ends."
        )

    threads = threads or os.cpu_count() or 1

    tmpdir = None
    if output is None:
        tmpdir = tempfile.TemporaryDirectory(prefix="doppel_")
        paf_path = Path(tmpdir.name) / "map.paf"
    else:
        paf_path = Path(output)
        paf_path.parent.mkdir(parents=True, exist_ok=True)
    log_path = paf_path.with_suffix(".log")

    # -x first: every later flag overrides the preset, so only emit the ones
    # the caller actually asked for.
    cmd = ["minimap2", "-x", preset, "-t", str(threads)]
    if base_level:
        cmd.append("-c")
    if eqx:
        cmd.append("--eqx")
    if max_gap is not None:
        cmd += ["-g", str(max_gap)]
    if bw is not None or bw_long is not None:
        if bw is None or bw_long is None:
            raise ValueError("bw and bw_long must be given together")
        cmd += ["-r", f"{bw},{bw_long}"]
    if best_n is not None:
        cmd += ["-N", str(best_n)]
    if min_secondary_ratio is not None:
        cmd += ["-p", str(min_secondary_ratio)]
    if end_bonus is not None:
        cmd += ["--end-bonus", str(end_bonus)]
    cmd.append(f"--secondary={'yes' if secondary else 'no'}")
    cmd += list(extra_args or [])
    cmd += [reference, query]

    LOGGER.debug(f"Running: {' '.join(cmd)}")

    try:
        with open(paf_path, "w") as out_fh, open(log_path, "w") as err_fh:
            subprocess.run(cmd, stdout=out_fh, stderr=err_fh, check=True)
        LOGGER.info(
            f"minimap2 finished successfully "
            f"(PAF: {paf_path}, LOG: {log_path})"
        )
        rows = read_paf(paf_path)
    except subprocess.CalledProcessError as exc:
        detail = ""
        if log_path.is_file():
            lines = log_path.read_text().strip().splitlines()
            if lines:
                detail = " - " + " | ".join(lines[-3:])
        # The log lives in the temp dir when output is None, so it will not
        # survive this call; inline the tail rather than pointing at a path
        # that is about to disappear.
        where = f"; see {log_path}" if tmpdir is None else ""
        raise RuntimeError(
            f"minimap2 exited {exc.returncode}{detail}{where}"
        ) from exc
    finally:
        if tmpdir is not None:
            tmpdir.cleanup()

    if not secondary:
        rows = [r for r in rows if r["primary"]]
    return rows


def read_lengths(path: str | Path) -> dict[str, int]:
    """
    Return ``{contig: length}`` for every record in a FASTA/FASTQ file.

    Used as the denominator when reporting query coverage: contigs that fail to
    align anywhere never appear in the PAF, so counting only PAF contigs would
    overstate how much of the assembly the selected references explain.
    """
    import screed

    lengths = {}
    with screed.open(str(path)) as handle:
        for record in handle:
            header = (record.get("name") or "").strip()
            name = header.split(None, 1)[0] if header else ""
            if name:
                lengths[name] = len(record.get("sequence") or "")

    LOGGER.info(
        f"Read {len(lengths)} query contig(s) totalling "
        f"{sum(lengths.values()):,} bp from {Path(path).name}"
    )
    return lengths


def _parse_tags(fields: list[str]) -> dict[str, Any]:
    """Parse SAM-style ``TAG:TYPE:VALUE`` fields into ``{tag: value}``."""
    tags: dict[str, Any] = {}
    for field in fields:
        parts = field.split(":", 2)
        if len(parts) != 3:
            continue
        tag, typ, val = parts
        if typ == "i":
            try:
                tags[tag] = int(val)
            except ValueError:
                tags[tag] = val
        elif typ == "f":
            try:
                tags[tag] = float(val)
            except ValueError:
                tags[tag] = val
        else:
            tags[tag] = val
    return tags


def read_paf(path: str | Path) -> list[dict[str, Any]]:
    """
    Read a PAF file and return alignment rows.

    PAF columns used (0-based): 0 qname, 1 qlen, 2 qstart, 3 qend, 4 strand,
    5 tname, 6 tlen, 7 tstart, 8 tend, 9 matches, 10 alnlen, 11 mapq.

    Trailing tags are parsed into ``tags`` and a few are surfaced directly:

    ``tp``
        Alignment type, one of ``P`` (primary), ``S`` (secondary), ``I``
        (inversion in an inverted repeat). ``primary`` is True only for ``P``;
        ``tp:A:I`` records are neither primary nor ordinary secondaries.
    ``base_level``
        True when a ``cg:Z:`` CIGAR is present, i.e. minimap2 was run with
        ``-c``. When False, ``matches``/``align`` are anchor-derived estimates.
    ``divergence``
        ``de:f:`` (gap-compressed, base-level) if present, else ``dv:f:``
        (approximate). ``None`` if neither.
    """
    LOGGER.debug(f"Reading PAF: {path}")
    rows: list[dict[str, Any]] = []

    with open(path, "r", newline="") as fh:
        # QUOTE_NONE: PAF is raw TSV, a leading '"' must not swallow the tab
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        for cols in reader:
            if len(cols) < 12:
                continue
            tags = _parse_tags(cols[12:])
            tp = tags.get("tp")
            rows.append({
                "query": cols[0],
                "qlen": int(cols[1]),
                "qstart": int(cols[2]),
                "qend": int(cols[3]),
                "strand": cols[4],
                "target": cols[5],
                "tlen": int(cols[6]),
                "tstart": int(cols[7]),
                "tend": int(cols[8]),
                "matches": int(cols[9]),
                "align": int(cols[10]),
                "qual": int(cols[11]),
                "tp": tp,
                "primary": tp == "P",
                "base_level": "cg" in tags,
                "divergence": tags.get("de", tags.get("dv")),
                "nm": tags.get("NM"),
                "cigar": tags.get("cg"),
                "tags": tags,
            })

    if rows:
        uniq_targets = len({r["target"] for r in rows})
        approx = sum(1 for r in rows if not r["base_level"])
        LOGGER.info(
            f"PAF parsed: records={len(rows)}, unique_targets={uniq_targets}, "
            f"file={Path(path).name}"
        )
        if approx:
            LOGGER.warning(
                f"{approx}/{len(rows)} record(s) lack a CIGAR (minimap2 run "
                "without -c): 'matches' is an anchor-coverage estimate, not a "
                "residue match count."
            )
    else:
        LOGGER.warning(f"PAF appears empty: {path}")
    return rows


def filter_primary(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Keep only ``tp:A:P`` records."""
    return [r for r in rows if r["primary"]]


def group_by_target(
    rows: list[dict[str, Any]],
    primary_only: bool = True,
) -> dict[str, list[dict[str, Any]]]:
    """
    Return ``{target: [record, ...]}``.

    Deliberately a list per target, not a dict keyed by query name. One query
    can produce several records against one target - split chains, secondary
    placements, inverted repeats - and collapsing them into ``{query: record}``
    keeps whichever happened to be parsed last, which is a secondary whenever
    secondaries are enabled (minimap2 emits the primary first).
    """
    if primary_only:
        rows = filter_primary(rows)
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        grouped[r["target"]].append(r)
    return dict(grouped)