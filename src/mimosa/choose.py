from __future__ import annotations

import csv
import logging
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_array

LOGGER = logging.getLogger(__name__)


def _match_rate(rec):
    """Matches per aligned base for a single alignment record."""
    aln = rec.get("align", 0)
    return rec.get("matches", 0) / aln if aln else 0.0


def estimate_target_matches(recs):
    """
    Estimate total matches for one reference while removing duplicated
    contributions from overlapping contigs.
    """
    queries = list(recs.values())
    total = sum(r.get("matches", 0) for r in queries)

    rates = {id(r): _match_rate(r) for r in queries}

    bounds = sorted(
        {r["tstart"] for r in queries} |
        {r["tend"] for r in queries}
    )

    for a, b in zip(bounds, bounds[1:]):
        seg = b - a
        if seg <= 0:
            continue

        covering = [
            r for r in queries
            if r["tstart"] <= a and r["tend"] >= b
        ]

        if len(covering) < 2:
            continue

        for r in covering:
            total -= rates[id(r)] * seg

        total += max(rates[id(r)] for r in covering) * seg

    return total


def build_maps(paf, min_qcov=0.10):
    """
    Build contig->references and reference->contigs maps.

    Alignments whose query coverage (matches / query length) is below
    ``min_qcov`` are discarded before the maps are built.
    """

    contig_to_refs = defaultdict(set)
    ref_to_contigs = defaultdict(set)
    ref_records = defaultdict(dict)

    kept = 0
    dropped = 0

    for rec in paf:

        q = rec["query"]
        t = rec["target"]

        qlen = rec.get("qlen", 0)
        qcov = rec["matches"] / qlen if qlen else 0.0

        if qcov < min_qcov:
            dropped += 1
            LOGGER.debug(
                f"Dropped alignment {q} -> {t}: query coverage "
                f"{qcov:.3f} < min_qcov={min_qcov}"
            )
            continue

        kept += 1
        contig_to_refs[q].add(t)
        ref_to_contigs[t].add(q)

        ref_records[t][q] = rec

    LOGGER.info(
        f"Query-coverage filter (min_qcov={min_qcov}): kept {kept} / {len(paf)} "
        f"alignments (dropped {dropped}); "
        f"contigs={len(contig_to_refs)}, references={len(ref_to_contigs)}"
    )

    return contig_to_refs, ref_to_contigs, ref_records


def collapse_reference_groups(ref_to_contigs):
    """
    Collapse references that explain identical sets of contigs.

    Returns

    group_members:
        group_id -> set(reference)

    group_cover:
        group_id -> set(contigs)
    """

    coverage_map = defaultdict(set)

    for ref, contigs in ref_to_contigs.items():
        coverage_map[frozenset(contigs)].add(ref)

    group_members = {}
    group_cover = {}

    for i, (cover, refs) in enumerate(coverage_map.items()):
        gid = f"group{i+1}"
        group_members[gid] = refs
        group_cover[gid] = set(cover)

    return group_members, group_cover


# ---------------------------------------------------------------------------
# Minimum set cover via MILP (scipy.optimize.milp / HiGHS)
# ---------------------------------------------------------------------------

def _cover_matrix(group_cover, contigs):
    """Sparse (groups x contigs) 0/1 incidence matrix plus the group-id order."""
    groups = list(group_cover)
    cidx = {c: j for j, c in enumerate(contigs)}
    rows, cols = [], []
    for i, g in enumerate(groups):
        for c in group_cover[g]:
            j = cidx.get(c)
            if j is not None:
                rows.append(i)
                cols.append(j)
    data = np.ones(len(rows))
    A = coo_array((data, (rows, cols)), shape=(len(groups), len(contigs))).tocsr()
    return groups, A


def best_min_cover(group_cover, all_contigs, quality=None):
    """
    Minimum-cardinality group cover, tie-broken to maximise summed group
    quality, using a two-stage lexicographic MILP:

        stage 1  minimise the number of groups          -> k*
        stage 2  fix count == k*, maximise summed quality of the chosen groups

    ``quality`` maps group id -> score (default: all zero, i.e. return any one
    minimum cover). Passing each group's best-representative explained fraction
    makes stage 2 maximise total explained coverage, so the single solve returns
    the fewest-references / most-coverage set directly - no enumeration of ties.

    Returns ``[tuple(group_ids)]`` (a single optimal cover) or ``[]`` if some
    contig cannot be covered by any group.
    """
    contigs = list(all_contigs)
    if not contigs:
        return []

    groups, A = _cover_matrix(group_cover, contigs)
    n = len(groups)
    if n == 0:
        return []

    cover = LinearConstraint(A.T, lb=np.ones(len(contigs)), ub=np.inf)
    bounds = Bounds(np.zeros(n), np.ones(n))
    integ = np.ones(n)

    # stage 1: fewest groups
    r1 = milp(c=np.ones(n), integrality=integ, bounds=bounds, constraints=cover)
    if not r1.success or r1.x is None:
        return []                                   # a contig is uncoverable
    k = int(round(r1.x.sum()))

    if quality is None:
        chosen = np.flatnonzero(r1.x > 0.5)
        return [tuple(groups[i] for i in chosen)]

    # stage 2: among covers of size k, maximise summed quality
    q = np.array([quality.get(g, 0.0) for g in groups])
    count_eq = LinearConstraint(np.ones(n), lb=k, ub=k)
    r2 = milp(c=-q, integrality=integ, bounds=bounds, constraints=[cover, count_eq])
    res = r2 if (r2.success and r2.x is not None) else r1
    chosen = np.flatnonzero(res.x > 0.5)
    return [tuple(groups[i] for i in chosen)]


def minimum_cover_groups(group_cover, all_contigs):
    """
    One minimum-cardinality set of groups covering every contig.

    Thin wrapper over :func:`best_min_cover` with no quality weighting, kept for
    callers that only need a smallest cover. Returns ``[tuple(group_ids)]`` or
    ``[]`` when no cover exists.
    """
    return best_min_cover(group_cover, all_contigs, quality=None)


def _reference_coverage(ref, ref_records):
    """
    Estimate coverage statistics for a single reference.

    Returns a dict with est_matches (de-duplicated across overlapping contigs),
    ref_len, explained_fraction (est_matches / ref_len), and num_contigs.
    """
    recs = ref_records[ref]
    est_matches = estimate_target_matches(recs)
    ref_len = max(r["tlen"] for r in recs.values())
    frac = est_matches / ref_len if ref_len else 0.0
    return {
        "est_matches": est_matches,
        "ref_len": ref_len,
        "explained_fraction": frac,
        "num_contigs": len(recs),
    }


def _query_contigs_from_paf(paf):
    """
    Longest observed length for every contig appearing in the PAF.

    This is only a fallback denominator: contigs that failed to align anywhere
    never appear in a PAF, so coverage computed from it is measured against the
    aligned portion of the assembly, not the whole assembly. Pass
    ``query_contigs`` to :func:`best` for the true total.
    """
    lengths = {}
    for rec in paf:
        q = rec["query"]
        lengths[q] = max(lengths.get(q, 0), rec.get("qlen", 0))
    return lengths


def _contig_assignments(references, ref_records):
    """
    Associate every explained contig with the selected reference covering it.

    A contig may align to several selected references; the one with the most
    matches wins, and exact ties go to the alphabetically first reference so the
    assignment is reproducible. Every selected reference the contig aligns to is
    retained in ``aligned_references``.
    """
    assignments = {}

    for ref in sorted(references):
        for contig, rec in ref_records[ref].items():
            entry = assignments.setdefault(contig, {
                "contig": contig,
                "contig_length": rec.get("qlen", 0),
                "reference": None,
                "matches": -1,
                "query_coverage": 0.0,
                "ref_start": None,
                "ref_end": None,
                "aligned_references": [],
            })
            entry["aligned_references"].append(ref)

            matches = rec.get("matches", 0)
            if matches > entry["matches"]:
                qlen = rec.get("qlen", 0)
                entry["matches"] = matches
                entry["reference"] = ref
                entry["query_coverage"] = matches / qlen if qlen else 0.0
                entry["ref_start"] = rec["tstart"]
                entry["ref_end"] = rec["tend"]

    return assignments


def assign_contigs(paf, references, min_query_cov=0.10):
    """
    Public contig->reference assignment for a fixed set of references.

    Rebuilds the alignment maps under the same query-coverage filter used during
    selection and returns the dict from :func:`_contig_assignments`: one entry
    per explained contig, keyed by contig name, recording the best-matching
    selected reference and the contig's full length. Contigs that align to none
    of ``references`` are simply absent.
    """
    _, _, ref_records = build_maps(paf, min_qcov=min_query_cov)
    return _contig_assignments(references, ref_records)


def _log_query_coverage(assignments, query_contigs):
    """Report how much of the query the selected references account for."""
    total_n = len(query_contigs)
    total_bp = sum(query_contigs.values())

    covered_n = len(assignments)
    covered_bp = sum(
        query_contigs.get(c, e["contig_length"]) for c, e in assignments.items()
    )

    pct_n = 100.0 * covered_n / total_n if total_n else 0.0
    pct_bp = 100.0 * covered_bp / total_bp if total_bp else 0.0

    LOGGER.info(
        f"Query covered by selected references: "
        f"{covered_n}/{total_n} contig(s) ({pct_n:.1f}%), "
        f"{covered_bp:,}/{total_bp:,} bp ({pct_bp:.1f}%)"
    )

    missed = sorted(set(query_contigs) - set(assignments))
    if missed:
        pct = 100 * len(missed) / len(query_contigs)
        LOGGER.warning(
            f"{len(missed)} contig(s) ({pct:.1f}%) not explained by any selected reference"
        )
        
    return {
        "contigs_total": total_n,
        "contigs_covered": covered_n,
        "bases_total": total_bp,
        "bases_covered": covered_bp,
    }


def _write_contig_summary(
    assignments,
    query_contigs,
    outdir,
    contig_file="query-coverage.csv",
):
    """
    Write one row per query contig showing which reference explains it.

    Contigs that no selected reference covers are still listed, with an empty
    reference, so the file accounts for the whole query.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    contig_path = outdir / contig_file

    with contig_path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "contig", "contig_length", "reference", "matches",
            "query_coverage", "ref_start", "ref_end", "aligned_references",
        ])
        for contig in sorted(query_contigs):
            e = assignments.get(contig)
            if e is None:
                writer.writerow([
                    contig, query_contigs[contig], "", 0, "0.0000", "", "", "",
                ])
                continue
            writer.writerow([
                contig,
                query_contigs.get(contig, e["contig_length"]),
                e["reference"],
                e["matches"],
                f"{e['query_coverage']:.4f}",
                e["ref_start"],
                e["ref_end"],
                ";".join(sorted(set(e["aligned_references"]))),
            ])

    LOGGER.info(
        f"Wrote query contig summary to {contig_path} "
        f"(contigs={len(query_contigs)}, assigned={len(assignments)})"
    )
    return contig_path


def _write_selection_metrics(
    scored,
    outdir,
    ranking_file="reference-rankings.csv",
    selected_file="selected-references.csv",
):
    """
    Write reference-selection metrics to the work directory for troubleshooting.

    ``scored`` is a list of solution-metric dicts (the selected solution is
    placed first and flagged via its ``selected`` key). Under the MILP selector
    this list holds the single optimal solution, but the file layout is
    unchanged so downstream steps keep working.

    - ranking_file:  one row per solution, with the total coverage used to
      choose it plus supporting stats (number of references, summed estimated
      matches, and the minimum / average explained fraction).
    - selected_file: the per-reference breakdown of the winning set.

    An empty ``scored`` still writes headers so downstream steps always find the
    files.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    ranking_path = outdir / ranking_file
    with ranking_path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "rank", "selected", "num_refs", "total_coverage", "summed_est_matches",
            "min_explained_fraction", "avg_explained_fraction", "references",
        ])
        for rank, m in enumerate(scored, start=1):
            writer.writerow([
                rank,
                "yes" if m.get("selected", rank == 1) else "no",
                m["num_refs"],
                f"{m['total_coverage']:.4f}",
                f"{m['summed_est_matches']:.4f}",
                f"{m['min_explained_fraction']:.4f}",
                f"{m['avg_explained_fraction']:.4f}",
                ";".join(sorted(m["references"])),
            ])
    LOGGER.info(
        f"Wrote reference-selection ranking to {ranking_path} "
        f"(solutions={len(scored)})"
    )

    selected_path = outdir / selected_file
    with selected_path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "reference", "est_matches", "ref_len",
            "explained_fraction", "num_contigs",
        ])
        if scored:
            best = scored[0]
            for ref in sorted(best["references"]):
                d = best["per_ref"][ref]
                writer.writerow([
                    ref,
                    f"{d['est_matches']:.4f}",
                    d["ref_len"],
                    f"{d['explained_fraction']:.4f}",
                    d["num_contigs"],
                ])
    LOGGER.info(f"Wrote selected-reference metrics to {selected_path}")


def best(paf, min_query_cov=0.10, min_ref_cov=0.50, outdir=None, query_contigs=None):
    """
    Select the best set of references explaining the query contigs.

    References are grouped by identical contig coverage, each candidate
    reference's coverage is estimated once, and every group is scored by its
    best representative - the highest-covered member meeting ``min_ref_cov``.
    A single two-stage MILP (:func:`best_min_cover`) then picks the
    minimum-cardinality set of groups that covers every contig and, among all
    such minimum sets, maximises the summed explained fraction of the
    representatives. This replaces the previous enumerate-every-minimum-cover
    approach with one solver call while optimising the same objective (fewest
    references first, then most coverage).

    When ``outdir`` is provided, three CSVs are written there for
    troubleshooting: the selected solution's summary, its per-reference
    breakdown, and a per-contig summary associating every query contig with the
    selected reference that explains it.

    ``query_contigs`` is an optional ``{contig: length}`` map of the entire
    query assembly, used as the denominator when reporting how much of the query
    the selected references cover. Without it the denominator comes from the
    PAF, which omits contigs that failed to align anywhere and so overstates
    coverage.

    Returns a list holding the selected ``(total_coverage, references)`` tuple,
    or an empty list if no complete, qualifying reference set exists. (The list
    return type is retained for compatibility with the previous ranked output.)
    """
    LOGGER.info(
        f"Selecting reference set: alignments={len(paf)}, "
        f"min_query_cov={min_query_cov}, min_ref_cov={min_ref_cov}"
    )

    if query_contigs is None:
        query_contigs = _query_contigs_from_paf(paf)
        LOGGER.debug(
            "No query contig lengths supplied; using the %d contig(s) present "
            "in the PAF as the coverage denominator", len(query_contigs)
        )

    (
        contig_to_refs,
        ref_to_contigs,
        ref_records,
    ) = build_maps(paf, min_qcov=min_query_cov)

    all_contigs = set(contig_to_refs)

    if not all_contigs:
        LOGGER.warning(
            f"No contigs passed the query-coverage filter (min_query_cov="
            f"{min_query_cov}); no reference set can be formed. Consider "
            f"lowering --min-query-cov or checking the query assembly."
        )
        _log_query_coverage({}, query_contigs)
        if outdir is not None:
            _write_selection_metrics([], outdir)
            _write_contig_summary({}, query_contigs, outdir)
        return []

    group_members, group_cover = collapse_reference_groups(ref_to_contigs)
    LOGGER.info(
        f"Collapsed {len(ref_to_contigs)} reference(s) into "
        f"{len(group_members)} group(s) of identical contig coverage"
    )

    # Estimate coverage once for every candidate reference. Coverage depends
    # only on the alignments, not the cover, so it can be computed up front and
    # reused to weight the MILP.
    ref_coverage = {}
    for members in group_members.values():
        for ref in members:
            if ref not in ref_coverage:
                ref_coverage[ref] = _reference_coverage(ref, ref_records)

    LOGGER.info(
        f"Estimated coverage for {len(ref_coverage)} candidate reference(s) "
        f"across {len(group_members)} group(s)"
    )

    # Each group's representative is its best-covered member meeting min_ref_cov;
    # its explained fraction is the group's quality weight for the MILP. A group
    # with no qualifying member contributes zero quality and no representative.
    def _reference_rank(ref):
        cov = ref_coverage[ref]
        return (cov["explained_fraction"], cov["est_matches"])

    group_rep = {}
    quality = {}
    for g, members in group_members.items():
        eligible = sorted(
            r for r in members
            if ref_coverage[r]["explained_fraction"] >= min_ref_cov
        )
        if eligible:
            rep = max(eligible, key=_reference_rank)
            group_rep[g] = rep
            quality[g] = ref_coverage[rep]["explained_fraction"]
        else:
            group_rep[g] = None
            quality[g] = 0.0
            LOGGER.debug(f"Group {g}: no member meets min_ref_cov={min_ref_cov}")

    # Minimum-cardinality cover, tie-broken to maximise summed coverage quality.
    solutions = best_min_cover(group_cover, all_contigs, quality=quality)

    if not solutions:
        LOGGER.warning(
            f"No combination of references covers all {len(all_contigs)} "
            f"contig(s); cannot form a complete reference set."
        )
        _log_query_coverage({}, query_contigs)
        if outdir is not None:
            _write_selection_metrics([], outdir)
            _write_contig_summary({}, query_contigs, outdir)
        return []

    solution = solutions[0]
    LOGGER.info(f"Optimal cover uses {len(solution)} group(s)")

    reps = [group_rep[g] for g in solution if group_rep[g] is not None]

    if not reps:
        LOGGER.warning(
            f"No reference in the optimal cover met the reference-coverage "
            f"threshold (min_ref_cov={min_ref_cov}); nothing selected. Consider "
            f"lowering --min-ref-cov."
        )
        _log_query_coverage({}, query_contigs)
        if outdir is not None:
            _write_selection_metrics([], outdir)
            _write_contig_summary({}, query_contigs, outdir)
        return []

    fractions = [ref_coverage[r]["explained_fraction"] for r in reps]
    total_coverage = sum(fractions)
    winner = {
        "references": sorted(reps),
        "num_refs": len(reps),
        "total_coverage": total_coverage,
        "summed_est_matches": sum(ref_coverage[r]["est_matches"] for r in reps),
        "min_explained_fraction": min(fractions),
        "avg_explained_fraction": total_coverage / len(fractions),
        "per_ref": {r: ref_coverage[r] for r in reps},
        "selected": True,
    }

    LOGGER.info(
        f"Selected reference set: references={sorted(winner['references'])}, "
        f"num_refs={winner['num_refs']}, "
        f"total_coverage={winner['total_coverage']:.3f}, "
        f"summed_est_matches={winner['summed_est_matches']:.1f}, "
        f"min_explained_fraction={winner['min_explained_fraction']:.3f}, "
        f"avg_explained_fraction={winner['avg_explained_fraction']:.3f}"
    )

    assignments = _contig_assignments(winner["references"], ref_records)
    _log_query_coverage(assignments, query_contigs)

    for ref in sorted(winner["references"]):
        contigs = sorted(c for c, e in assignments.items() if e["reference"] == ref)
        LOGGER.info(
            f"  {ref}: {len(contigs)} contig(s), "
            f"{sum(assignments[c]['contig_length'] for c in contigs):,} bp "
            f"{contigs[:5]}{' ...' if len(contigs) > 5 else ''}"
        )

    if outdir is not None:
        _write_selection_metrics([winner], outdir)
        _write_contig_summary(assignments, query_contigs, outdir)

    return [(winner["total_coverage"], winner["references"])]