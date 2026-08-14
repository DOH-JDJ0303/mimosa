import sys
import time
import argparse
import logging
import shutil
from pathlib import Path

from .utils import set_up_logging
from .ref import References
from .map import map_query, read_lengths
from .choose import best, assign_contigs
from .summary import write_summary

__version__ = "1.0.0"


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Doppel - Reference selection for viral (meta)genome assembly"
    )
    p.add_argument("refs", nargs="+", help="Reference sequences (JSONL and/or FASTA, optionally gzipped)")
    p.add_argument("query", help="Query sequences")
    p.add_argument("--min-query-cov", type=float, default=0.10, help="Minimum query (contig) coverage for an alignment to be considered.")
    p.add_argument("--min-ref-cov", type=float, default=0.50, help="Minimum reference coverage (explained fraction) for a reference to be selected.")
    p.add_argument("--include", help="Comma separated list of references to include (name=value or key=value).")
    p.add_argument("--exclude", help="Comma separated list of references to exclude (name=value or key=value).")
    p.add_argument("--outdir", type=Path, default=Path("."), help="Output directory. All files are written here; intermediate files go in the <outdir>/work subdirectory.")
    p.add_argument("--prefix", default="selected", help="Basename for the output subset files.")
    p.add_argument("--keep-work", action="store_true",
                   help="Retain the working subdirectory (<outdir>/work) after a successful run. "
                        "By default it is deleted once the run completes.")
    p.add_argument("--validate", action="store_true", help="Validate the JSONL file.")
    p.add_argument("--version", action="version", version=__version__)
    return p


def remove_work_dir(work_dir: Path) -> None:
    """
    Delete the working subdirectory, refusing anything that looks unsafe.

    The working directory is always ``<outdir>/work``, but we still guard
    against deleting a symlink or a filesystem root / home directory in case
    ``outdir`` points somewhere unexpected.
    """
    logger = logging.getLogger(__name__)

    if not work_dir.is_dir():
        return

    resolved = work_dir.resolve()

    if resolved == Path(resolved.anchor) or resolved == Path.home():
        logger.warning("Refusing to delete %s", resolved)
        return
    if work_dir.is_symlink():
        logger.warning("Refusing to delete %s: it is a symlink", resolved)
        return

    shutil.rmtree(resolved)
    logger.info("Removed working directory %s", resolved)


def main(argv=None) -> None:
    argv = sys.argv[1:] if argv is None else argv

    set_up_logging()
    logger = logging.getLogger(__name__)

    args = build_parser().parse_args(argv)
    start = time.time()

    logger.info("mimosa v%s starting", __version__)

    # Resolve directories once. Everything is written under outdir; intermediate
    # files live in the "work" subdirectory, which is removed unless kept.
    outdir = args.outdir
    work_dir = outdir / "work"

    outdir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    logger.info("Output directory: %s", outdir)
    logger.info("Working directory: %s", work_dir)

    try:
        # ---- Load references -----------------------------------------------
        t0 = time.time()
        logger.info("Loading references...")
        refs = References(args.refs, validate=args.validate,
                          include=args.include, exclude=args.exclude)
        logger.info("Loaded %d reference(s) in %.2fs", len(refs), time.time() - t0)

        if args.validate:
            logger.info("Validation only; completed successfully in %.1fs", time.time() - start)
            return

        # ---- Export mapping reference --------------------------------------
        t0 = time.time()
        logger.info("Writing mapping reference...")
        ref = refs.to_fasta(work_dir / "ref.fa")
        logger.info("Mapping reference ready in %.2fs", time.time() - t0)

        # ---- Align ----------------------------------------------------------
        t0 = time.time()
        logger.info("Aligning query to references...")
        rows = map_query(ref, args.query, output=work_dir / "map.paf")
        query_contigs = read_lengths(args.query)
        logger.info("Aligned %d record(s) in %.2fs", len(rows), time.time() - t0)

        # ---- Select ---------------------------------------------------------
        t0 = time.time()
        logger.info("Selecting references (min_query_cov=%.3f, min_ref_cov=%.3f)...",
                    args.min_query_cov, args.min_ref_cov)
        ranked = best(rows,
                      min_query_cov=args.min_query_cov,
                      min_ref_cov=args.min_ref_cov,
                      outdir=work_dir,
                      query_contigs=query_contigs)
        refs.select(ranked[0][1] if ranked else [])
        logger.info("Selection computed in %.2fs", time.time() - t0)

        # ---- Outputs --------------------------------------------------------
        if refs.selected:
            logger.info("Writing outputs...")
            refs.write_subset(prefix=outdir / args.prefix)
        else:
            logger.warning("No references met selection criteria; nothing written.")

        # ---- Summary (final outputs -> outdir, not work_dir) ----------------
        logger.info("Writing summary...")
        assignments = assign_contigs(rows, refs.selected,
                                     min_query_cov=args.min_query_cov)
        write_summary(refs, assignments, query_contigs, outdir)

        if not args.keep_work:
            remove_work_dir(work_dir)

        logger.info("Completed successfully in %.1fs", time.time() - start)

    except Exception:
        logger.exception("Failed after %.1fs", time.time() - start)
        logger.warning("Keeping %s for debugging", work_dir)
        sys.exit(1)

if __name__ == "__main__":
    main()