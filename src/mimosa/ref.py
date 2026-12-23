#!/usr/bin/env python3
"""
references.py

Reference input handling for VAPER.

The ``References`` class takes a list of file paths, works out what each one is
(JSONL or FASTA, gzipped or not), and normalizes every record into a single
internal shape that the rest of ``vaper_refs.py`` can consume:

    {
        "name":     "<unique reference name>",
        "sequence": "<ACGT...>",
        "metadata": {...},          # JSONL only; always {} for FASTA
        "source":   "<file the record came from>",
        "format":   "jsonl" | "fasta",
    }

Naming follows VAPER's convention. JSONL records are named from their taxon,
segment, and variant fields joined with ``-``, so
``{"taxon": "Influenza A", "segment": "4", "variant": "H3"}`` becomes
``Influenza_A-4-H3``. An existing ``name`` takes precedence. If some of the
three fields are absent, ``basename`` is used, then whichever fields are present,
so an unsegmented virus still gets a meaningful name. When
``vaper_utils.get_ref_name`` is importable it is used instead.

FASTA inputs carry no structured metadata, so species, segment, and everything
else in the defline is ignored: only the first whitespace-delimited token of the
header is kept, and that token is the reference name. FASTA references are
therefore reachable by ``name=`` include/exclude patterns but never by
``key=value`` metadata patterns.

JSONL and FASTA files can be mixed freely in one call, or either used alone.
FASTA parsing is delegated to ``screed``; JSONL-only runs work without it.

Selection state lives on the instance. ``included`` and ``excluded`` hold the
resolved ``--include`` / ``--exclude`` names, and ``selected`` holds the current
working set - every reference minus the exclusions until :meth:`References.select`
narrows it to a mapping result. The export methods read that state by default,
so callers do not have to thread name sets through the pipeline:

    refs = References(paths, include=args.include, exclude=args.exclude)
    refs.to_fasta("work/ref.fa")        # everything except the exclusions
    refs.select(best_reference_set)     # forced includes are re-added here
    refs.write_subset()                 # final selection

Downstream selection (minimap2, PAF parsing, group cover) is unchanged - it just
consumes ``refs.id_map`` and ``refs.meta_map``.

Author: adapted for NW-PaGe/vaper
"""

from __future__ import annotations

import gzip
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Iterator

try:  # only needed when a FASTA input is actually present
    import screed
except ImportError:  # pragma: no cover
    screed = None

try:  # normal in-pipeline import
    from vaper_utils import logging_config, get_ref_name as _vaper_ref_name

    LOGGER = logging_config()
except ImportError:  # standalone / testing
    import logging

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    LOGGER = logging.getLogger("references")
    _vaper_ref_name = None


GZIP_MAGIC = b"\x1f\x8b"

LEGAL_BASES = {
    "-", "A", "T", "C", "G", "R", "Y", "S", "W",
    "K", "M", "B", "D", "H", "V", "N",
}

# Metadata fields joined with "-" to name a JSONL reference. Records with only
# some of them are still named from those, unless they carry a basename.
NAME_FIELDS = ("taxon", "segment", "variant")

# Runs of these collapse to "_", per vaper_utils.safe_filename.
UNSAFE_CHARS = re.compile(r"[^A-Za-z0-9._-]+")

# Name given to a record that matches none of the naming rules.
GENERIC_NAME = "Reference"


@dataclass(frozen=True)
class RefFile:
    """A classified input file."""

    path: Path
    format: str  # "jsonl" or "fasta"
    gzipped: bool

    def open_text(self):
        """
        Open the file as text, decompressing if needed.

        Used for JSONL only; FASTA goes through screed, which does its own
        decompression.
        """
        if self.gzipped:
            return gzip.open(self.path, "rt", encoding="utf-8")
        return open(self.path, "r", encoding="utf-8")

    def __str__(self) -> str:
        return f"{self.path.name} [{self.format}{'.gz' if self.gzipped else ''}]"


class ReferenceFormatError(ValueError):
    """Raised when an input file is not usable as a reference source."""


class References:
    """
    Load, normalize, select, and export VAPER reference sequences.

    Parameters
    ----------
    paths:
        One path or an iterable of paths. Each may be JSONL, JSONL.GZ, FASTA, or
        FASTA.GZ; format is detected from content, not the file extension.
    validate:
        Run :meth:`validate` after loading (required fields, legal bases).
    include, exclude:
        Optional comma-separated ``key=value`` pattern strings, resolved at
        construction and stored on the instance. Equivalent to calling
        :meth:`resolve` afterwards.
    on_duplicate:
        What to do when two records resolve to the same name: ``"suffix"``
        (default, appends ``_2``, ``_3``, ...), ``"skip"``, or ``"error"``.
    name_fields:
        Metadata fields joined to name a JSONL reference, in order. Defaults to
        ``("taxon", "segment", "variant")``. Ignored when
        ``vaper_utils.get_ref_name`` is importable, and always ignored for
        FASTA, which is named from the contig header.

    Attributes
    ----------
    files:
        List of :class:`RefFile` describing each input.
    records:
        Normalized records, in input order.
    id_map:
        ``name -> record``.
    meta_map:
        ``metadata key (lowercased) -> value -> [names]``. Empty for FASTA-only
        runs.
    included:
        Names forced into the output by ``--include``. These survive both
        exclusion and selection.
    excluded:
        Names removed by ``--exclude``, with anything in ``included`` already
        subtracted, so an explicit include always wins.
    selected:
        The current working set of names. Starts as every reference minus
        ``excluded`` and is narrowed by :meth:`select`. This is what the export
        methods write when no explicit names are passed.
    """

    def __init__(
        self,
        paths: str | Path | Iterable[str | Path],
        validate: bool = False,
        include: str | None = None,
        exclude: str | None = None,
        on_duplicate: str = "suffix",
        name_fields: tuple[str, ...] = NAME_FIELDS,
    ) -> None:
        if isinstance(paths, (str, Path)):
            paths = [paths]
        paths = list(paths)
        if not paths:
            raise ReferenceFormatError("No reference files supplied.")

        if on_duplicate not in {"suffix", "skip", "error"}:
            raise ValueError(f"Unknown on_duplicate policy: {on_duplicate}")
        self.on_duplicate = on_duplicate
        self.name_fields = tuple(name_fields)

        self.files: list[RefFile] = [self.classify(p) for p in paths]
        self.records: list[dict[str, Any]] = []
        self.id_map: dict[str, dict[str, Any]] = {}
        self.meta_map: dict[str, dict[str, list[str]]] = {}

        # selection state
        self.included: set[str] = set()
        self.excluded: set[str] = set()
        self.selected: set[str] = set()

        self._load()
        self._build_maps()

        if validate:
            self.validate()

        self.resolve(include, exclude)

    # ------------------------------------------------------------------ #
    # classification
    # ------------------------------------------------------------------ #

    @staticmethod
    def _is_gzipped(path: Path) -> bool:
        """True if the file starts with the gzip magic bytes."""
        with open(path, "rb") as fh:
            return fh.read(2) == GZIP_MAGIC

    @classmethod
    def classify(cls, path: str | Path) -> RefFile:
        """
        Determine whether a file is FASTA or JSONL, and whether it is gzipped.

        Detection is by content (gzip magic bytes, then the first non-blank
        line), so misleading or missing extensions are tolerated. The extension
        is only used to improve the error message.
        """
        p = Path(path)
        if not p.is_file():
            raise FileNotFoundError(f"Reference file not found: {p}")
        if p.stat().st_size == 0:
            raise ReferenceFormatError(f"Reference file is empty: {p}")

        gzipped = cls._is_gzipped(p)
        opener = gzip.open if gzipped else open

        fmt = None
        try:
            with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    stripped = line.strip()
                    if not stripped:
                        continue
                    if stripped.startswith(">"):
                        fmt = "fasta"
                    elif stripped.startswith("{"):
                        fmt = "jsonl"
                    break
        except (OSError, EOFError) as exc:
            raise ReferenceFormatError(f"Could not read {p}: {exc}") from exc

        if fmt is None:
            raise ReferenceFormatError(
                f"{p.name} is not FASTA or JSONL: the first content line begins "
                f"with neither '>' nor '{{'. Inputs must be FASTA or JSONL "
                f"(optionally gzipped)."
            )

        LOGGER.debug(
            f"Classified {p.name} as {fmt.upper()}"
            f"{' (gzipped)' if gzipped else ''}"
        )
        return RefFile(path=p, format=fmt, gzipped=gzipped)

    # ------------------------------------------------------------------ #
    # loading
    # ------------------------------------------------------------------ #

    def _load(self) -> None:
        """Read every input file into normalized records."""
        name_cache: dict[str, Any] = {}
        seen: dict[str, int] = {}

        for ref_file in self.files:
            if ref_file.format == "jsonl":
                raw = list(self._read_jsonl(ref_file))
            else:
                raw = list(self._read_fasta(ref_file))

            kept = 0
            for rec in raw:
                name = self._resolve_name(rec, name_cache, seen)
                if name is None:
                    continue
                rec["name"] = name
                self.records.append(rec)
                kept += 1

            LOGGER.info(
                f"Loaded {kept} reference(s) from {ref_file.path.name} "
                f"({ref_file.format})"
            )

        if not self.records:
            raise ReferenceFormatError(
                "No usable reference records were loaded from the supplied files."
            )

        n_fasta = sum(1 for r in self.records if r["format"] == "fasta")
        n_jsonl = len(self.records) - n_fasta
        LOGGER.info(
            f"Reference set ready: {len(self.records)} record(s) "
            f"(JSONL={n_jsonl}, FASTA={n_fasta})"
        )

    def _read_jsonl(self, ref_file: RefFile) -> Iterator[dict[str, Any]]:
        """Yield normalized records from a JSON Lines file."""
        with ref_file.open_text() as fh:
            for i, line in enumerate(fh, start=1):
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError as exc:
                    raise ReferenceFormatError(
                        f"{ref_file.path.name} line {i}: invalid JSON ({exc.msg})"
                    ) from exc

                if not isinstance(rec, dict):
                    LOGGER.warning(
                        f"{ref_file.path.name} line {i}: expected an object, "
                        f"got {type(rec).__name__} - skipping"
                    )
                    continue

                seq = rec.get("sequence")
                if seq is None:
                    LOGGER.warning(
                        f"{ref_file.path.name} line {i}: no 'sequence' field - "
                        f"skipping"
                    )
                    continue

                metadata = rec.get("metadata")
                if not isinstance(metadata, dict):
                    metadata = {}

                out = dict(rec)
                out["sequence"] = "".join(str(seq).split())
                out["metadata"] = metadata
                out["source"] = str(ref_file.path)
                out["format"] = "jsonl"
                yield out

    def _read_fasta(self, ref_file: RefFile) -> Iterator[dict[str, Any]]:
        """
        Yield normalized records from a FASTA file, parsed with screed.

        screed joins multi-line sequences and decompresses gzip/bz2 itself, so
        the only work left here is trimming the header. ``record.name`` is the
        full defline, and only its first whitespace-delimited token is kept as
        the reference name - species, segment, and any other descriptive text is
        discarded. ``metadata`` is always empty for FASTA input.
        """
        if screed is None:
            raise ReferenceFormatError(
                f"Reading {ref_file.path.name} requires the 'screed' package "
                f"(conda install -c bioconda screed, or pip install screed)."
            )

        try:
            with screed.open(ref_file.path) as handle:
                for i, record in enumerate(handle, start=1):
                    header = (record.get("name") or "").strip()
                    name = header.split(None, 1)[0] if header else ""
                    seq = "".join((record.get("sequence") or "").split())

                    if not name:
                        LOGGER.warning(
                            f"{ref_file.path.name} record {i}: empty header - "
                            f"skipping"
                        )
                        continue
                    if not seq:
                        LOGGER.warning(
                            f"{ref_file.path.name} record {i}: '{name}' has no "
                            f"sequence - skipping"
                        )
                        continue

                    yield {
                        "name": name,
                        "sequence": seq,
                        "metadata": {},  # FASTA metadata is ignored by design
                        "source": str(ref_file.path),
                        "format": "fasta",
                    }
        except ValueError as exc:  # screed's parse / format errors
            raise ReferenceFormatError(
                f"screed could not parse {ref_file.path.name}: {exc}"
            ) from exc

    # ------------------------------------------------------------------ #
    # naming
    # ------------------------------------------------------------------ #

    def _resolve_name(
        self,
        rec: dict[str, Any],
        name_cache: dict[str, Any],
        seen: dict[str, int],
    ) -> str | None:
        """Derive a unique reference name, applying the duplicate policy."""
        if rec["format"] == "fasta":
            # FASTA carries no taxon / segment / variant, so the contig header
            # token is the name, passed through safe_filename like every other.
            name = self.safe_filename(rec["name"])
        elif _vaper_ref_name is not None:
            name = str(_vaper_ref_name(rec, name_cache))
        else:
            name = self._default_name(rec, name_cache, self.name_fields)

        if name not in seen:
            seen[name] = 0
            return name

        seen[name] += 1
        if self.on_duplicate == "error":
            raise ReferenceFormatError(
                f"Duplicate reference name '{name}' "
                f"(from {rec.get('source')})"
            )
        if self.on_duplicate == "skip":
            LOGGER.warning(
                f"Duplicate reference name '{name}' from "
                f"{Path(rec['source']).name} - skipping"
            )
            return None

        new_name = f"{name}_{seen[name]}"
        while new_name in seen:
            seen[name] += 1
            new_name = f"{name}_{seen[name]}"
        seen[new_name] = 0
        LOGGER.warning(
            f"Duplicate reference name '{name}' from "
            f"{Path(rec['source']).name} - renamed to '{new_name}'"
        )
        return new_name

    @staticmethod
    def safe_filename(value: Any) -> str:
        """Collapse runs of filename-unsafe characters to ``_``."""
        return UNSAFE_CHARS.sub("_", str(value))

    @staticmethod
    def _field(rec: dict[str, Any], key: str) -> Any:
        """Read ``key`` from the record, falling back to its metadata."""
        return rec.get(key) or (rec.get("metadata") or {}).get(key)

    @staticmethod
    def _meta_field(rec: dict[str, Any], key: str) -> Any:
        """
        Read ``key`` from a record, preferring the top level then metadata.

        Always returns a scalar string or ``None``: missing/empty values become
        ``None``, and list/tuple/set-valued metadata is collapsed to a single
        hashable label (the lone value, or unique values joined with "; "), so the
        result is safe to use as a dict key. Metadata keys are matched
        case-insensitively.
        """
        val = rec.get(key)
        if val in (None, ""):
            meta = rec.get("metadata") or {}
            val = meta.get(key)
            if val in (None, ""):
                lk = key.lower()
                val = next(
                    (v for k, v in meta.items()
                    if k.lower() == lk and v not in (None, "")),
                    None,
                )

        if isinstance(val, (list, tuple, set)):
            parts = [str(v).strip() for v in val if v not in (None, "")]
            if not parts:
                val = None
            elif len(parts) == 1:
                val = parts[0]
            else:
                val = "; ".join(sorted(set(parts)))

        if val in (None, ""):
            return None
        return str(val).strip() or None

    @classmethod
    def _default_name(
        cls,
        rec: dict[str, Any],
        name_cache: dict[str, Any],
        name_fields: tuple[str, ...] = NAME_FIELDS,
    ) -> str:
        """
        Name a JSONL reference from its metadata.

        Used only when ``vaper_utils`` cannot be imported; its ``get_ref_name``
        takes precedence whenever it is available. Rules 1-3 and 5 follow that
        function; rule 4 is an addition here. The rules, in order:

        1. an existing ``name``, on the record or in its metadata;
        2. ``taxon``-``segment``-``variant``, but only when all three are
           present, so ``{"taxon": "Influenza A", "segment": "4",
           "variant": "H3"}`` becomes ``Influenza_A-4-H3``;
        3. ``basename``, on the record only;
        4. whichever of ``taxon``, ``segment``, and ``variant`` are present, so
           ``{"taxon": "SARS-CoV-2", "variant": "XBB.1.5"}`` becomes
           ``SARS-CoV-2-XBB.1.5``;
        5. the generic ``Reference``.

        Every result passes through :meth:`safe_filename`, which turns runs of
        unsafe characters (spaces included) into ``_`` while preserving ``-``,
        ``.``, and ``_``. Duplicates are suffixed by the caller.
        """
        # 1 - existing name
        name = cls._field(rec, "name")
        if name:
            return cls.safe_filename(name)

        # 2 - taxon, segment, and variant; all three required
        parts = [cls._field(rec, key) for key in name_fields]
        if all(parts):
            return cls.safe_filename("-".join(str(p) for p in parts))

        # 3 - basename, top level only
        basename = rec.get("basename")
        if basename:
            return cls.safe_filename(basename)

        # 4 - whichever name fields are present (e.g. unsegmented viruses)
        present = [p for p in (cls._meta_field(rec, k) for k in name_fields) if p]
        if present:
            return cls.safe_filename("-".join(present))

        # 5 - generic
        return GENERIC_NAME

    # ------------------------------------------------------------------ #
    # maps
    # ------------------------------------------------------------------ #

    def _build_maps(self) -> None:
        """Build the name and metadata lookup maps."""
        LOGGER.info("Creating reference map for quick look ups")
        self.id_map = {rec["name"]: rec for rec in self.records}
        self.meta_map = {}

        for rec in self.records:
            name = rec["name"]
            for key, value in (rec.get("metadata") or {}).items():
                if value is None:
                    continue
                if isinstance(value, str):
                    values = [value]
                elif isinstance(value, (list, tuple, set)):
                    values = [str(v) for v in value if v is not None]
                else:
                    values = [str(value)]

                bucket = self.meta_map.setdefault(key.lower(), {})
                for val in values:
                    val = val.strip()
                    if val:
                        bucket.setdefault(val, []).append(name)

        if self.meta_map:
            LOGGER.debug(
                f"Metadata keys available: {sorted(self.meta_map)}"
            )
        else:
            LOGGER.info(
                "No metadata available (FASTA-only input); references can only "
                "be selected by name."
            )

    # ------------------------------------------------------------------ #
    # validation
    # ------------------------------------------------------------------ #

    def validate(self) -> None:
        """Check required fields, legal bases, and name uniqueness."""
        LOGGER.debug(f"Validating {len(self.records)} reference records")

        for i, rec in enumerate(self.records, start=1):
            seq = rec.get("sequence")
            if not seq:
                raise ValueError(
                    f"Record {i} ({rec.get('name')}) has no sequence "
                    f"[{rec.get('source')}]"
                )
            for pos, base in enumerate(seq):
                if base.upper() not in LEGAL_BASES:
                    raise ValueError(
                        f"Illegal base ({base}) at position {pos} in reference "
                        f"'{rec.get('name')}' [{rec.get('source')}]"
                    )

        if len(self.id_map) != len(self.records):
            raise ValueError("Reference names are not unique after loading")

        LOGGER.info("Input passed validation")

    # ------------------------------------------------------------------ #
    # selection
    # ------------------------------------------------------------------ #

    def taxonomy(self, name: str) -> dict[str, Any]:
        """
        Resolve the taxonomy of a single reference.

        Returns ``taxon``, ``species``, and ``segment`` for ``name``, read from the
        record's top-level fields and falling back to its ``metadata`` (species
        typically lives only in metadata, and is absent for FASTA input). Missing or
        empty values come back as ``None``; the caller decides how to label them.
        """
        rec = self.id_map.get(name)
        if rec is None:
            return {"taxon": None, "species": None, "segment": None}
        return {
            "taxon": self._meta_field(rec, "taxon"),
            "species": self._meta_field(rec, "species"),
            "segment": self._meta_field(rec, "segment"),
        }

    def get_exceptions(self, pattern_str: str | None) -> set[str]:
        """
        Parse a comma-separated include/exclude string into reference names.

        Patterns are ``name=<reference>`` or ``<metadata key>=<value>``; ``*``
        matches everything. Names that do not exist in the loaded references are
        warned about and dropped, so the returned set is always a subset of
        :attr:`names`.
        """
        matched: set[str] = set()

        if not pattern_str:
            return matched

        if pattern_str.strip() == "*":
            return set(self.id_map)

        for part in pattern_str.split(","):
            part = part.strip()
            if not part:
                continue
            if part.count("=") != 1:
                LOGGER.warning(f"Malformed include / exclude pattern: {part}")
                continue

            key, value = (x.strip() for x in part.split("=", 1))
            if key == "name":
                if value in self.id_map:
                    matched.add(value)
                else:
                    LOGGER.warning(f"No reference named '{value}' - ignoring")
            else:
                if key not in self.meta_map:
                    LOGGER.warning(
                        f"No metadata key '{key}' in the loaded references "
                        f"(FASTA inputs carry no metadata)"
                    )
                    continue
                hits = self.meta_map.get(key, {}).get(value, [])
                if not hits:
                    LOGGER.warning(f"No references with {key}={value}")
                matched.update(hits)

        return matched

    def resolve(
        self, include: str | None = None, exclude: str | None = None
    ) -> tuple[set[str], set[str]]:
        """
        Resolve ``--include`` / ``--exclude`` strings and store them.

        Sets :attr:`included` and :attr:`excluded`, and resets :attr:`selected`
        to every reference that survives the exclusions. An explicit include
        always beats an exclusion.
        """
        self.included = self.get_exceptions(include)
        self.excluded = self.get_exceptions(exclude) - self.included
        self.selected = self.active

        if self.included or self.excluded:
            LOGGER.info(
                f"Manual changes to references: including={len(self.included)}, "
                f"excluding={len(self.excluded)}"
            )
        return self.included, self.excluded

    @property
    def active(self) -> set[str]:
        """Every reference that has not been excluded."""
        return set(self.id_map) - self.excluded

    def select(self, names: Iterable[str]) -> set[str]:
        """
        Store ``names`` as the current selection.

        Forced includes are added back in and exclusions are dropped, so the
        result is always consistent with :attr:`included` / :attr:`excluded`.
        Unknown names are warned about and ignored.
        """
        requested = set(names)
        unknown = sorted(requested - set(self.id_map))
        if unknown:
            LOGGER.warning(
                f"{len(unknown)} selected name(s) not in the reference set: "
                f"{unknown[:5]}{' ...' if len(unknown) > 5 else ''}"
            )

        self.selected = ((requested & set(self.id_map)) | self.included) - self.excluded
        LOGGER.info(f"Selection stored: {len(self.selected)} reference(s)")
        return self.selected

    def clear_selection(self) -> set[str]:
        """Reset :attr:`selected` back to every non-excluded reference."""
        self.selected = self.active
        return self.selected

    @property
    def selected_records(self) -> list[dict[str, Any]]:
        """Records for :attr:`selected`, in input order."""
        return [r for r in self.records if r["name"] in self.selected]

    def subset(self, names: Iterable[str]) -> dict[str, dict[str, Any]]:
        """Return ``{name: record}`` for the given names, warning on misses."""
        names = list(names)
        found = {n: self.id_map[n] for n in names if n in self.id_map}
        missing = sorted(set(names) - set(found))
        if missing:
            LOGGER.warning(
                f"{len(missing)} requested name(s) not found: {missing[:5]}"
                f"{' ...' if len(missing) > 5 else ''}"
            )
        return found

    def _pool(
        self, names: Iterable[str] | None, exclude: Iterable[str] | None
    ) -> list[str]:
        """
        Resolve an export request to an ordered list of names.

        ``names=None`` uses the stored :attr:`selected` set. ``exclude=None``
        uses the stored :attr:`excluded` set; pass an explicit iterable to
        override it for a single call.
        """
        wanted = self.selected if names is None else self.subset(names).keys()
        drop = self.excluded if exclude is None else (set(exclude) - self.included)
        wanted = set(wanted) - drop
        return [n for n in self.id_map if n in wanted]  # deterministic order

    # ------------------------------------------------------------------ #
    # export
    # ------------------------------------------------------------------ #

    def to_fasta(
        self,
        filename: str | Path,
        names: Iterable[str] | None = None,
        exclude: Iterable[str] | None = None,
    ) -> str:
        """
        Write references to FASTA (gzipped if ``filename`` ends in ``.gz``).

        Writes :attr:`selected` unless ``names`` is given; exclusions come from
        :attr:`excluded` unless ``exclude`` is given.
        """
        filename = str(filename)
        Path(filename).parent.mkdir(parents=True, exist_ok=True)
        pool = self._pool(names, exclude)

        opener = gzip.open if filename.endswith(".gz") else open
        with opener(filename, "wt", encoding="utf-8") as fh:
            chunk: list[str] = []
            for name in pool:
                chunk.append(f">{name}\n{self.id_map[name]['sequence']}\n")
                if len(chunk) >= 1000:
                    fh.write("".join(chunk))
                    chunk = []
            if chunk:
                fh.write("".join(chunk))

        LOGGER.info(f"FASTA exported to {filename} (records={len(pool)})")
        return filename

    def to_jsonl(
        self,
        filename: str | Path,
        names: Iterable[str] | None = None,
        exclude: Iterable[str] | None = None,
        with_sequence: bool = False,
    ) -> str:
        """
        Write reference metadata to JSONL (gzipped if ``filename`` ends ``.gz``).

        Sequences are omitted by default, matching the original
        ``_create_subset`` behaviour. Internal provenance fields (``source``,
        ``format``) are dropped.
        """
        filename = str(filename)
        Path(filename).parent.mkdir(parents=True, exist_ok=True)
        pool = self._pool(names, exclude)

        drop = {"source", "format"} | (set() if with_sequence else {"sequence"})
        opener = gzip.open if filename.endswith(".gz") else open
        with opener(filename, "wt", encoding="utf-8") as fh:
            for name in pool:
                row = {
                    k: v for k, v in self.id_map[name].items() if k not in drop
                }
                fh.write(json.dumps(row) + "\n")

        LOGGER.info(f"JSONL exported to {filename} (records={len(pool)})")
        return filename

    def write_subset(
        self, names: Iterable[str] | None = None, prefix: str = "subset"
    ) -> tuple[str, str]:
        """
        Write references as ``<prefix>.jsonl.gz`` and ``<prefix>.fa.gz``.

        Uses :attr:`selected` when ``names`` is omitted. Passing ``names`` also
        stores them via :meth:`select`, so the instance stays in sync with what
        was written.
        """
        if names is not None:
            self.select(names)

        LOGGER.info(f"Exporting references: {sorted(self.selected)}")
        jsonl_path = self.to_jsonl(f"{prefix}.jsonl.gz")
        fasta_path = self.to_fasta(f"{prefix}.fa.gz")
        LOGGER.info(
            f"Subset exports complete: JSONL={jsonl_path}, FASTA={fasta_path}"
        )
        return jsonl_path, fasta_path

    # ------------------------------------------------------------------ #
    # container protocol
    # ------------------------------------------------------------------ #

    @property
    def names(self) -> list[str]:
        return list(self.id_map)

    @property
    def has_metadata(self) -> bool:
        """False when every reference came from FASTA."""
        return bool(self.meta_map)

    def __len__(self) -> int:
        return len(self.records)

    def __iter__(self) -> Iterator[dict[str, Any]]:
        return iter(self.records)

    def __contains__(self, name: object) -> bool:
        return name in self.id_map

    def __getitem__(self, name: str) -> dict[str, Any]:
        return self.id_map[name]

    def __repr__(self) -> str:
        srcs = ", ".join(str(f) for f in self.files)
        return (
            f"<References n={len(self.records)} selected={len(self.selected)} "
            f"included={len(self.included)} excluded={len(self.excluded)} "
            f"files=[{srcs}]>"
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Load and inspect VAPER reference files (JSONL and/or FASTA)."
    )
    parser.add_argument("refs", nargs="+", help="Reference files (JSONL/FASTA, .gz ok)")
    parser.add_argument("--validate", action="store_true", help="Validate records")
    parser.add_argument("--include", help="Force-include patterns, e.g. name=NC_045512.2")
    parser.add_argument("--exclude", help="Exclude patterns, e.g. species=Influenza A")
    parser.add_argument("--fasta", help="Write the current selection to this path")
    args = parser.parse_args()

    refs = References(
        args.refs,
        validate=args.validate,
        include=args.include,
        exclude=args.exclude,
    )
    print(refs)
    for f in refs.files:
        print(f"  {f}")
    if refs.has_metadata:
        print(f"  metadata keys: {sorted(refs.meta_map)}")
    if refs.included:
        print(f"  included: {sorted(refs.included)}")
    if refs.excluded:
        print(f"  excluded: {sorted(refs.excluded)}")
    if args.fasta:
        refs.to_fasta(args.fasta)