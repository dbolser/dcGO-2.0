#!/usr/bin/env python3
"""Association-level temporal metric for the §4 ablation rungs.

The ablation (``validation/ablation.py``) judges each rung by protein-centric
F_max/AUPRC, which mostly tests the domain-to-protein *transfer* step and how
much of the cohort has a domain at all. A rung's actual product is a table of
(domain, GO) associations, so this scores that table directly against what
curators **added** to InterPro2GO between the training snapshot (t0, InterPro
85.0, 2021-04) and the current one (t1):

* **added pairs** — t1 InterPro2GO propagated up the GO DAG, minus t0
  propagated, restricted to domains present in *both* maps (new InterPro
  entries are not a prediction target) and in the rung's domain universe.
* **predicted pairs** — the rung's single-domain associations, direct plus
  ancestors, on the same domains.
* **precision** = |pred ∩ added| / |pred on domains that gained ≥1 pair|
  (domains curators did not touch cannot score a hit, so they are not
  counted against the rung). ``precision_novel`` additionally drops from the
  denominator the predictions that were already curated at t0 — those are
  not candidates for "added" either way.
* **recall** = |pred ∩ added| / |added|.
* **precision_at_budget** — the same precision over the top-``budget`` direct
  single-domain associations, so rungs of very different size are compared at
  equal cost. The driver sets the budget to the smallest rung's eligible
  direct-association count. Rows are ranked by :data:`RANKING`: q-value, then
  h-score (``hyper_score``; larger first) among equal q, then ids. A table
  read from the True-Path-propagated file counts its ``direct`` rows only:
  its ancestor rows are not candidates for the budget, the direct rows are
  ranked on their own test (the run's significant table, not the
  propagated file's merged values), and the chosen rows are propagated by
  the scorer exactly as for a table without them. An output-propagation
  rung therefore scores as its counterpart without output propagation.

Uncertainty is a **paired bootstrap over domains**: every replicate resamples
the eligible domains with replacement and re-scores every rung on that one
resample, so a rung-vs-reference delta has a legitimate interval
(``validation/resampling.py`` does the same over proteins).

Rungs keyed by a member-database signature (``--domain-key ssf`` / ``pfam``:
``SSFnnnnn`` / ``PFnnnnn`` ids) are mapped to their InterPro entry through the
protein2ipr file they were trained on (column 4 → column 2; a signature belongs
to exactly one entry) before scoring; unmapped signatures are counted.

Run on one or more rung tables::

    uv run python validation/temporal_domain_centric.py \\
        --rung supra=results/ablation-t0interpro/ipr_manual/supra/domain_go_associations_significant.tsv \\
        --rung full=results/ablation-t0interpro/ipr_manual/full/domain_go_annotations_propagated.tsv \\
        --interpro2go-t0 data/raw/interpro_archive/85.0/interpro2go \\
        --interpro2go-t1 data/raw/interpro2go/interpro2go \\
        --interpro data/interim/protein2ipr_human_t0_ipr85.dat.gz
"""

from __future__ import annotations

import gzip
import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd

Pair = tuple[str, str]
GetAncestors = Callable[[str], Iterable[str]]


class Scored(NamedTuple):
    """One association of a rung's table.

    ``h`` is its h-score (``hyper_score`` in the significant table,
    ``association_score`` in the propagated file; NaN when the table has
    neither). ``direct`` is False for the ancestor rows of a propagated file.
    """

    domain: str
    term: str
    q: float
    h: float = math.nan
    direct: bool = True


#: How precision_at_budget orders a rung's direct rows; written beside every
#: row of the output so tables ranked another way are told apart. Before
#: 2026-12-21 the order was q, then ids, and a propagated file's ancestor
#: rows were ranked with its direct ones on the file's merged values.
RANKING = (
    "direct rows on their own test: q, then h-score descending, then domain and term"
)
#: The h-score column of each table the scorer reads.
H_SCORE_COLUMNS = ("hyper_score", "association_score")

SIGNATURE_PREFIXES = {"ssf": "SSF", "pfam": "PF"}
METRICS = (
    "precision",
    "precision_novel",
    "recall",
    "precision_at_budget",
    "recall_at_budget",
)
COUNTS = (
    "n_eligible_domains",
    "n_gained_domains",
    "n_added_pairs",
    "n_direct_eligible",
    "n_pred_pairs",
    "n_pred_on_gained",
    "n_hit",
    "n_hit_at_budget",
    "n_unmapped_signatures",
)


# --------------------------------------------------------------------------- #
# Inputs                                                                       #
# --------------------------------------------------------------------------- #
def read_interpro2go(path: Path) -> set[Pair]:
    """``(IPR, GO)`` pairs of an InterPro2GO file (``InterPro:IPR… > … ; GO:…``)."""
    pairs: set[Pair] = set()
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!") or ">" not in line:
                continue
            left, right = line.rstrip("\n").split(">", 1)
            domain = left.split()[0].removeprefix("InterPro:")
            term = right.rsplit(";", 1)[-1].strip()
            if domain and term.startswith("GO:"):
                pairs.add((domain, term))
    return pairs


def retired_id_remapper(
    alt_id_map: Mapping[str, str], replaced_by_map: Mapping[str, str]
) -> Callable[[str], str]:
    """``term -> live term``: ``alt_id`` (merged) first, then ``replaced_by``.

    The same rule as ``temporal_benchmark.remap_retired_ids`` and the
    pipeline's input cleanup, so both InterPro2GO snapshots and the rung
    tables are compared on one vocabulary: a t0 pair naming a retired id and
    its t1 pair naming the successor are the same pair, not an addition.
    """
    return lambda term: alt_id_map.get(term) or replaced_by_map.get(term) or term


def remap_pairs(pairs: Iterable[Pair], remap: Callable[[str], str]) -> set[Pair]:
    """``(domain, term)`` pairs with every term put through ``remap``."""
    return {(domain, remap(term)) for domain, term in pairs}


def propagate_pairs(pairs: Iterable[Pair], get_ancestors: GetAncestors) -> set[Pair]:
    """Each ``(domain, term)`` plus ``(domain, ancestor)`` for every ancestor."""
    out: set[Pair] = set()
    for domain, term in pairs:
        out.add((domain, term))
        out.update((domain, ancestor) for ancestor in get_ancestors(term))
    return out


@dataclass(frozen=True)
class CuratedDelta:
    """What InterPro2GO curation added between t0 and t1 (both propagated)."""

    t0: frozenset[Pair]
    t1: frozenset[Pair]
    #: domains present in both snapshots: the only ones with an "added" notion
    shared_domains: frozenset[str]

    @property
    def added(self) -> frozenset[Pair]:
        return frozenset(p for p in self.t1 - self.t0 if p[0] in self.shared_domains)


def curated_delta(
    t0_pairs: Iterable[Pair],
    t1_pairs: Iterable[Pair],
    get_ancestors: GetAncestors,
    remap: Callable[[str], str] | None = None,
) -> CuratedDelta:
    """Both snapshots propagated (after ``remap``, see :func:`retired_id_remapper`)."""
    if remap is not None:
        t0_pairs, t1_pairs = remap_pairs(t0_pairs, remap), remap_pairs(t1_pairs, remap)
    t0 = propagate_pairs(t0_pairs, get_ancestors)
    t1 = propagate_pairs(t1_pairs, get_ancestors)
    shared = {d for d, _ in t0} & {d for d, _ in t1}
    return CuratedDelta(frozenset(t0), frozenset(t1), frozenset(shared))


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def read_protein2ipr_universe(
    path: Path, domain_key: str = "interpro", min_domain_length: int = 10
) -> tuple[set[str], dict[str, str]]:
    """The InterPro entries a run keyed by ``domain_key`` could have tested.

    Returns ``(entries, signature -> entry)``. For ``interpro`` the universe is
    every entry in the file; for a signature key it is the entries carrying a
    signature with that prefix, and the map lets the run's signature ids be
    re-keyed onto entries. A signature seen under two entries is dropped from
    the map (counted as unmapped downstream) rather than guessed.

    Rows are read as ``DomainAnnotationParser`` reads them for training: six
    columns, and a match of at least ``min_domain_length`` residues
    (``run_dcgo_human.MIN_DOMAIN_LENGTH``). An entry seen only in shorter
    matches was never tested, so it must not add to the recall denominator.
    """
    prefix = SIGNATURE_PREFIXES.get(domain_key)
    entries: set[str] = set()
    sig_to_entry: dict[str, str] = {}
    conflicts: set[str] = set()
    with _open_text(path) as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            try:
                length = int(cols[5]) - int(cols[4]) + 1
            except ValueError:
                continue
            if length < min_domain_length:
                continue
            entry, signature = cols[1], cols[3]
            if prefix is None:
                entries.add(entry)
                continue
            if not signature.startswith(prefix):
                continue
            entries.add(entry)
            previous = sig_to_entry.setdefault(signature, entry)
            if previous != entry:
                conflicts.add(signature)
    for signature in conflicts:
        del sig_to_entry[signature]
    return entries, sig_to_entry


def is_single_domain(domain: str) -> bool:
    """Supra-domain ids are comma-joined constituent ids."""
    return "," not in domain


def load_single_associations(path: Path) -> list[Scored]:
    """Single-domain rows of a rung's table.

    Accepts the significant-association table (``adj_p_value``,
    ``hyper_score``) and the True-Path-propagated one (``q_value``,
    ``association_score``). The propagated file's ancestor rows are kept,
    marked ``direct=False`` (``annotation_type``): they are what that rung
    reports, but not candidates for the budget. A table with no h-score
    column is refused, since the budget's ranking needs it.
    """
    frame = pd.read_csv(path, sep="\t")
    q_column = "adj_p_value" if "adj_p_value" in frame.columns else "q_value"
    h_column = next((c for c in H_SCORE_COLUMNS if c in frame.columns), None)
    missing = {"domain", "go_term", q_column} - set(frame.columns)
    if h_column is None:
        missing.add(" or ".join(H_SCORE_COLUMNS))
    if missing:
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    frame = frame[frame["domain"].map(is_single_domain)]
    direct = (
        frame["annotation_type"].eq("direct")
        if "annotation_type" in frame.columns
        else pd.Series(True, index=frame.index)
    )
    return [
        Scored(str(d), str(t), float(q), float(h), bool(is_direct))
        for d, t, q, h, is_direct in zip(
            frame["domain"], frame["go_term"], frame[q_column], frame[h_column], direct
        )
    ]


def pool_rows(rows: Iterable[Scored]) -> list[Scored]:
    """One row per ``(domain, term)``: smallest q and largest h-score.

    The merge the pipeline's own propagation makes when two rows support one
    pair (``src.hierarchy.propagate_via_ancestors``), with one exception:
    direct rows are pooled among themselves, and a pair with a direct row
    keeps only direct values, so an ancestor row (which carries its
    descendants' merged values) never changes how a direct row is ranked.
    """
    best: dict[Pair, Scored] = {}
    for row in rows:
        key = (row.domain, row.term)
        seen = best.get(key)
        if seen is None or (row.direct and not seen.direct):
            best[key] = row
            continue
        if seen.direct and not row.direct:
            continue
        hs = [h for h in (seen.h, row.h) if not math.isnan(h)]
        best[key] = Scored(
            row.domain,
            row.term,
            min(seen.q, row.q),
            max(hs) if hs else math.nan,
            row.direct,
        )
    return list(best.values())


@dataclass(frozen=True)
class RungTable:
    """A rung's single-domain rows, keyed by InterPro entry (a propagated
    file's ancestor rows included, marked ``direct=False``)."""

    name: str
    direct: tuple[Scored, ...]
    n_unmapped_signatures: int = 0


def map_signatures(
    rows: Iterable[Scored], sig_to_entry: Mapping[str, str]
) -> tuple[list[Scored], int]:
    """Re-key signature-keyed associations onto InterPro entries.

    Signatures of one entry pool (:func:`pool_rows`): a pair predicted by two
    of them keeps the smaller q and the larger h-score. Returns
    ``(rows, n_unmapped_signatures)``.
    """
    mapped: list[Scored] = []
    unmapped: set[str] = set()
    for row in rows:
        entry = sig_to_entry.get(row.domain)
        if entry is None:
            unmapped.add(row.domain)
            continue
        mapped.append(row._replace(domain=entry))
    return pool_rows(mapped), len(unmapped)


def own_test_table(path: Path) -> Path | None:
    """The significant table beside a propagated file (``None`` for any other).

    ``domain[_<key>]_go_annotations_propagated.tsv`` ->
    ``domain[_<key>]_go_associations_significant.tsv``, as the pipeline names
    them in one run directory.
    """
    if "_annotations_propagated" not in path.name:
        return None
    return path.with_name(
        path.name.replace("_annotations_propagated", "_associations_significant")
    )


def with_own_test_values(rows: Sequence[Scored], own: Path) -> list[Scored]:
    """``rows`` of a propagated file, its direct rows carrying their own test.

    The propagated file merges every pair's support: a direct row's q-value
    is the smallest, and its h-score the largest, over the pair *and all its
    descendants* (``src.hierarchy.propagate_via_ancestors``), so a general
    term inherits the evidence of its strongest child. The budget ranks each
    association on its own test, so the direct rows take the q-value and
    h-score of the run's significant table, which holds exactly those pairs
    (refused otherwise). Ancestor rows are kept as they are.
    """
    if not own.exists():
        raise FileNotFoundError(
            f"{own} (the significant table of the propagated file beside it) "
            "is needed to rank its direct rows"
        )
    by_pair = {(r.domain, r.term): r for r in load_single_associations(own)}
    direct = {(r.domain, r.term) for r in rows if r.direct}
    if direct != set(by_pair):
        raise ValueError(
            f"{own} holds {len(set(by_pair) - direct):,} pairs that are not "
            f"direct rows of its propagated file, which holds "
            f"{len(direct - set(by_pair)):,} it does not"
        )
    return [by_pair[(r.domain, r.term)] if r.direct else r for r in rows]


def load_rung(
    name: str,
    path: Path,
    sig_to_entry: Mapping[str, str] | None = None,
    remap: Callable[[str], str] | None = None,
) -> RungTable:
    """A rung's single-domain rows, on InterPro entries and live GO ids.

    A propagated file's direct rows take their own q-value and h-score from
    the significant table beside it (:func:`with_own_test_values`).
    ``remap`` (:func:`retired_id_remapper`) puts retired ids on their
    successor; two rows that land on one pair are pooled (:func:`pool_rows`).
    """
    rows = load_single_associations(path)
    own = own_test_table(path)
    if own is not None:
        rows = with_own_test_values(rows, own)
    elif not all(row.direct for row in rows):
        # Ancestor rows mean a propagated file, whose direct rows carry merged
        # values; without its significant table they cannot be ranked on their
        # own test, which RANKING records.
        raise ValueError(
            f"{path} has propagated (ancestor) rows but is not named "
            "*_annotations_propagated.tsv, so its significant table cannot be "
            "found to rank its direct rows on their own test"
        )
    if remap is not None:
        rows = pool_rows(row._replace(term=remap(row.term)) for row in rows)
    n_unmapped = 0
    if sig_to_entry is not None:
        rows, n_unmapped = map_signatures(rows, sig_to_entry)
    return RungTable(name, tuple(rows), n_unmapped)


# --------------------------------------------------------------------------- #
# Scoring                                                                      #
# --------------------------------------------------------------------------- #
def rank_key(row: Scored) -> tuple[float, float, str, str]:
    """:data:`RANKING`: q, then h-score (larger first; NaN last), then ids.

    The h-score separates the rows whose q-values are equal, which they are
    when p-values underflow to 0 (thousands of rows in the all-species cell).
    """
    h = -row.h if not math.isnan(row.h) else math.inf
    return (row.q, h, row.domain, row.term)


def top_by_q(rows: Iterable[Scored], budget: int | None) -> list[Scored]:
    """The ``budget`` strongest *direct* rows by :data:`RANKING`.

    Ancestor rows of a propagated file are left out before counting, so the
    budget buys the same thing in every rung; the scorer propagates the
    chosen rows itself.
    """
    ordered = sorted((r for r in rows if r.direct), key=rank_key)
    return ordered if budget is None else ordered[:budget]


@dataclass
class DomainCounts:
    """Per-domain counts for one rung, over the eligible domains in order.

    Every metric is a ratio of sums of these, so a bootstrap replicate over
    domains is a weighted sum with the resample's multiplicities.
    """

    domains: tuple[str, ...]
    added: np.ndarray
    hit: np.ndarray
    pred_on_gained: np.ndarray
    known_on_gained: np.ndarray
    hit_b: np.ndarray
    pred_on_gained_b: np.ndarray
    known_on_gained_b: np.ndarray
    n_pred_pairs: int = 0
    n_direct_eligible: int = 0
    n_unmapped_signatures: int = 0
    extras: dict[str, float] = field(default_factory=dict)

    def metrics(self, weights: np.ndarray | None = None) -> dict[str, float]:
        w = np.ones(len(self.domains)) if weights is None else weights

        def ratio(num: np.ndarray, den: np.ndarray) -> float:
            d = float(w @ den)
            return float(w @ num) / d if d > 0 else float("nan")

        return {
            "precision": ratio(self.hit, self.pred_on_gained),
            "precision_novel": ratio(
                self.hit, self.pred_on_gained - self.known_on_gained
            ),
            "recall": ratio(self.hit, self.added),
            "precision_at_budget": ratio(self.hit_b, self.pred_on_gained_b),
            "recall_at_budget": ratio(self.hit_b, self.added),
        }

    def counts(self) -> dict[str, float]:
        return {
            "n_eligible_domains": len(self.domains),
            "n_gained_domains": int((self.added > 0).sum()),
            "n_added_pairs": int(self.added.sum()),
            "n_direct_eligible": self.n_direct_eligible,
            "n_pred_pairs": self.n_pred_pairs,
            "n_pred_on_gained": int(self.pred_on_gained.sum()),
            "n_hit": int(self.hit.sum()),
            "n_hit_at_budget": int(self.hit_b.sum()),
            "n_unmapped_signatures": self.n_unmapped_signatures,
        }


def domain_counts(
    rung: RungTable,
    delta: CuratedDelta,
    eligible: Sequence[str],
    get_ancestors: GetAncestors,
    budget: int | None,
) -> DomainCounts:
    """Score one rung's table against the curated delta, per eligible domain."""
    index = {d: i for i, d in enumerate(eligible)}
    added_pairs = {p for p in delta.added if p[0] in index}
    gained = {d for d, _ in added_pairs}
    direct = [r for r in rung.direct if r[0] in index]

    def tally(rows: Iterable[Scored]) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
        pred = propagate_pairs(((r.domain, r.term) for r in rows), get_ancestors)
        hit = np.zeros(len(eligible))
        on_gained = np.zeros(len(eligible))
        known = np.zeros(len(eligible))
        for pair in pred:
            if pair[0] not in gained:
                continue
            i = index[pair[0]]
            on_gained[i] += 1
            if pair in added_pairs:
                hit[i] += 1
            elif pair in delta.t0:
                known[i] += 1
        return hit, on_gained, known, len(pred)

    hit, on_gained, known, n_pred = tally(direct)
    hit_b, on_gained_b, known_b, _ = tally(top_by_q(direct, budget))
    added = np.zeros(len(eligible))
    for d, _ in added_pairs:
        added[index[d]] += 1
    return DomainCounts(
        domains=tuple(eligible),
        added=added,
        hit=hit,
        pred_on_gained=on_gained,
        known_on_gained=known,
        hit_b=hit_b,
        pred_on_gained_b=on_gained_b,
        known_on_gained_b=known_b,
        n_pred_pairs=n_pred,
        n_direct_eligible=sum(1 for r in direct if r.direct),
        n_unmapped_signatures=rung.n_unmapped_signatures,
    )


def eligible_domains(delta: CuratedDelta, universe: Iterable[str] | None) -> list[str]:
    """Domains in both InterPro2GO snapshots and (if given) the run's universe."""
    domains = set(delta.shared_domains)
    if universe is not None:
        domains &= set(universe)
    return sorted(domains)


def default_budget(rungs: Iterable[RungTable], eligible: Iterable[str]) -> int:
    """The smallest rung's eligible direct-association count (ancestor rows of
    a propagated file are not counted)."""
    keep = set(eligible)
    return min(
        sum(1 for row in r.direct if row.direct and row.domain in keep) for r in rungs
    )


def _percentile_ci(samples: np.ndarray, level: float) -> tuple[float, float]:
    finite = samples[np.isfinite(samples)]
    if finite.size == 0:
        return (float("nan"), float("nan"))
    alpha = (1.0 - level) / 2.0
    lo, hi = np.quantile(finite, [alpha, 1.0 - alpha])
    return (float(lo), float(hi))


def evaluate_rungs(
    rungs: Sequence[RungTable],
    delta: CuratedDelta,
    get_ancestors: GetAncestors,
    universe: Iterable[str] | None = None,
    budget: int | None = None,
    reference: str | None = None,
    n_bootstrap: int = 1000,
    seed: int = 0,
    level: float = 0.95,
) -> list[dict]:
    """One row per rung × metric, with paired domain-bootstrap intervals.

    ``budget`` defaults to the smallest rung's eligible association count.
    ``reference`` names the rung every other rung's delta is taken against
    (default: the first rung). Count rows carry no interval.
    """
    eligible = eligible_domains(delta, universe)
    if budget is None:
        budget = default_budget(rungs, eligible)
    reference = reference or rungs[0].name
    tables = {
        r.name: domain_counts(r, delta, eligible, get_ancestors, budget) for r in rungs
    }
    observed = {name: t.metrics() for name, t in tables.items()}

    n = len(eligible)
    rng = np.random.default_rng(seed)
    reps = {(name, m): np.empty(n_bootstrap) for name in tables for m in METRICS}
    for r in range(n_bootstrap):
        weights = np.bincount(rng.integers(0, n, size=n), minlength=n).astype(float)
        for name, table in tables.items():
            for m, value in table.metrics(weights).items():
                reps[(name, m)][r] = value

    rows: list[dict] = []
    for name, table in tables.items():
        for m in METRICS:
            lo, hi = _percentile_ci(reps[(name, m)], level)
            diff = reps[(name, m)] - reps[(reference, m)]
            d_lo, d_hi = _percentile_ci(diff, level)
            rows.append(
                {
                    "rung": name,
                    "metric": m,
                    "value": observed[name][m],
                    "ci_lo": lo,
                    "ci_hi": hi,
                    "reference": reference,
                    "delta": observed[name][m] - observed[reference][m],
                    "delta_ci_lo": d_lo,
                    "delta_ci_hi": d_hi,
                    "budget": budget,
                    "n_replicates": n_bootstrap,
                    "ranking": RANKING,
                }
            )
        for m, value in table.counts().items():
            rows.append(
                {
                    "rung": name,
                    "metric": m,
                    "value": value,
                    "ci_lo": float("nan"),
                    "ci_hi": float("nan"),
                    "reference": reference,
                    "delta": float("nan"),
                    "delta_ci_lo": float("nan"),
                    "delta_ci_hi": float("nan"),
                    "budget": budget,
                    "n_replicates": 0,
                    "ranking": RANKING,
                }
            )
    return rows


# --------------------------------------------------------------------------- #
# CLI                                                                          #
# --------------------------------------------------------------------------- #
def main() -> int:  # pragma: no cover - I/O wiring
    import argparse
    import sys

    from loguru import logger

    root = Path(__file__).resolve().parents[1]
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    from src.ontology_processor import OntologyProcessor

    logger.remove()
    logger.add(sys.stderr, level="INFO")

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--rung",
        action="append",
        required=True,
        metavar="NAME=PATH",
        help="Labelled association table (repeatable); the significant "
        "associations or the True-Path-propagated file",
    )
    parser.add_argument(
        "--interpro2go-t0",
        type=Path,
        default=Path("data/raw/interpro_archive/85.0/interpro2go"),
    )
    parser.add_argument(
        "--interpro2go-t1",
        type=Path,
        default=Path("data/raw/interpro2go/interpro2go"),
    )
    parser.add_argument(
        "--go-ontology", type=Path, default=Path("data/raw/go_ontology/go-basic.obo")
    )
    parser.add_argument(
        "--interpro",
        type=Path,
        default=None,
        help="protein2ipr the rungs were trained on: fixes the domain universe "
        "and maps signature ids to entries under --domain-key ssf/pfam",
    )
    parser.add_argument(
        "--domain-key",
        choices=["interpro", *sorted(SIGNATURE_PREFIXES)],
        default="interpro",
    )
    parser.add_argument(
        "--budget",
        type=int,
        default=None,
        help="Top-N direct associations (by q, then h-score) for precision_at_budget "
        "(default: the smallest rung's eligible count)",
    )
    parser.add_argument(
        "--reference",
        default=None,
        help="Rung the deltas are taken against (default: the first --rung)",
    )
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--ci-level", type=float, default=0.95)
    parser.add_argument(
        "--output", type=Path, default=Path("validation/temporal_domain_centric.tsv")
    )
    args = parser.parse_args()

    for path in (args.interpro2go_t0, args.interpro2go_t1, args.go_ontology):
        if not path.exists():
            logger.error(f"Missing required input: {path}")
            return 1
    if args.domain_key != "interpro" and args.interpro is None:
        logger.error("--domain-key ssf/pfam needs --interpro to map signatures")
        return 1

    logger.info("Loading GO ontology...")
    processor = OntologyProcessor(args.go_ontology)
    get_ancestors = processor.get_ancestors
    remap = retired_id_remapper(processor.alt_id_map, processor.replaced_by_map)
    delta = curated_delta(
        read_interpro2go(args.interpro2go_t0),
        read_interpro2go(args.interpro2go_t1),
        get_ancestors,
        remap,
    )
    logger.info(
        f"InterPro2GO: {len(delta.shared_domains):,} shared domains, "
        f"{len(delta.added):,} added propagated pairs"
    )

    universe = sig_map = None
    if args.interpro is not None:
        universe, sig_map = read_protein2ipr_universe(args.interpro, args.domain_key)
        if args.domain_key == "interpro":
            sig_map = None
        logger.info(f"Universe: {len(universe):,} entries in {args.interpro}")

    rungs = []
    for spec in args.rung:
        name, _, path = spec.partition("=")
        if not path:
            logger.error(f"--rung must be NAME=PATH, got {spec!r}")
            return 1
        rung = load_rung(name, Path(path), sig_map, remap)
        logger.info(
            f"  {name}: {len(rung.direct):,} single-domain rows"
            + (
                f", {rung.n_unmapped_signatures} unmapped signatures"
                if sig_map is not None
                else ""
            )
        )
        rungs.append(rung)

    rows = evaluate_rungs(
        rungs,
        delta,
        get_ancestors,
        universe=universe,
        budget=args.budget,
        reference=args.reference,
        n_bootstrap=args.n_bootstrap,
        seed=args.seed,
        level=args.ci_level,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, sep="\t", index=False)
    for row in rows:
        if row["metric"] in METRICS:
            logger.info(
                f"  {row['rung']:24s} {row['metric']:20s} {row['value']:.4f} "
                f"[{row['ci_lo']:.4f}, {row['ci_hi']:.4f}]"
            )
    logger.info(f"✓ Wrote {len(rows)} rows to {args.output}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
