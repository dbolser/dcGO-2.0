#!/usr/bin/env python3
"""Component ablation + permutation null + bootstrap CIs — VALIDATION_PLAN §4.

Closes three P0 publication blockers from `ENGINEERING_SCIENTIFIC_REVIEW_TODOS.md`
in one driver, because they all need the same expensive scaffolding (the §2
temporal split, its no-knowledge cohort, and its propagated truth):

**(a) The ablation ladder.** Which parts of the method earn their place?

    ==================  =====================================================
    rung                what it adds
    ==================  =====================================================
    ``single``          single InterPro domains only
    ``supra``           + supra-domains (sets of 2-3 distinct domain ids)
    ``supra_input``     + True Path propagation of input annotations
    ``supra_relative``  + relative inference
    ``supra_output``    + True Path propagation of inferred associations
    ``full``            + all three hierarchy stages
    ==================  =====================================================

A supra-domain is every unordered combination of two or three distinct domain
ids a protein carries, adjacent or not (the pipeline's default ``--supra-mode
bag``, and the only mode this evaluator scores: :data:`SUPRA_MODE`). Under
``--domain-key interpro`` the ids that combine on a protein are, by default,
only the entries a Pfam signature matches there — InterPro's own definition
of a domain architecture; single entries are not affected. ``--supra-source``
must be the rungs' (``all`` for rungs trained before the option existed), so
target proteins get the combinations training formed. The permutation null
re-labels the rung's own association table, so it has the rung's feature
family whatever the rung's ``--supra-duplicates``.

**(b) A permutation null**, not one shuffle: ``--n-permutations`` seeded
re-labellings of the domain -> term map, summarised as a null distribution with a
percentile interval and an empirical p-value.

**(c) Protein-level bootstrap CIs**, including the **paired** difference between
rungs and against the naive baseline — resampling the benchmark proteins once per
replicate and recomputing every method on that resample.

Plus the two P1 reporting items that fall out of it: the full selection-stage
count ledger (including how the cohort changes with the IC floor), and prediction
coverage next to F_max.

How the rungs are produced
--------------------------
Fisher tests are independent per (feature, term) cell, so the rungs share work
without sharing statistics:

* ``single`` is its own pipeline run (``--disable-supra-domains``) because its BH
  hypothesis family is genuinely smaller — 3.1e8 tests, not 1.6e9 — and the FDR
  cut therefore differs.
* Every hierarchy-stage combination is a complete pipeline run. This is
  essential because input propagation changes the test universe and relative
  inference is combined before BH correction.
* Output propagation rungs are read from the pipeline's
  ``domain_go_annotations_propagated.tsv``; all other rungs use the significant
  association table. The p-score transfer derives each domain's propagated
  profile itself, and the propagated file holds that same profile, so which
  of a run's two files is read changes no protein-level score: an output
  rung can differ from the rung without output propagation only where the
  two pipeline runs wrote different associations.

Each rung is one ``run_dcgo_human.py --gaf <t0 GAF> --output-dir <run-dir>/<rung>``
plus its stage flags (``validation/ablation_manifests/*.json`` record the exact
commands). ``scripts/run_t0_interpro_ablation.py`` runs a whole cell — the nine
rungs and this evaluation — with ``--interpro`` set to t0 domain architectures.
``--interpro`` here must be the protein2ipr file the rungs were trained on,
``--t0-gaf`` their GAF and ``--domain-key``/``--evidence-filter`` their
settings: the driver refuses to score a run whose manifest says otherwise.
A cell trained on a wider universe than the one it is scored on (all species,
scored on human proteins) names its training files apart:
``--training-interpro``/``--training-gaf`` are then checked against the run
manifests, while ``--interpro`` (the transfer step and the InterPro2GO domain
universe) and ``--t0-gaf`` (cohort, IC, naive baseline) stay the human
evaluation's, so only the training universe differs between the cells.
Those two are then tied to t0 by checks of their own
(:func:`training_input_problems`: the training GAF is not dated after the t0
GAF, and both protein2ipr subsets come from one archive), and the training
GAF may not label a benchmark protein in the aspect it is held out in
(:func:`training_label_leaks`). ``--match-cell DIR`` refuses an evaluation
whose inputs differ from another scored cell's (:func:`match_cell_problems`)
and takes its fixed budget, so two cells that differ in training alone are
scored alike.
The rungs must also have been trained at one FDR threshold — a component
contrast between rungs cut at different thresholds measures the cut — so
rungs whose manifests record different thresholds are refused too, and
``ablation_provenance.tsv`` records each rung's (``fdr_threshold``).

The scored cohort is the no-knowledge proteins with a domain in
``--cohort-interpro`` (default: ``--interpro``). Fixing it to one file lets
cells trained on different architectures be scored on the same proteins: a
cohort protein with no domain in ``--interpro`` gets no dcGO prediction and
counts as a miss, rather than leaving the denominator.

With ``--interpro2go-t0``/``--interpro2go-t1`` the rungs are also scored on
what they actually produce: ``ablation_domain_centric.tsv`` holds each rung's
single-domain precision/recall against the (domain, GO) pairs curators added to
InterPro2GO between the two releases (``validation/temporal_domain_centric.py``,
paired bootstrap over domains) and the pooled emergence enrichment of its
supra-domain associations (``temporal_surprise.emergence_enrichment``).

The transfer score
------------------
Every rung is transferred on the **h-score**, the hypergeometric z-score the
paper's p-score sums (Fang & Gough 2013, Eq. 1). Both of a run's files carry
it: ``hyper_score`` in the significant table and ``association_score`` in the
propagated file, where an ancestor takes the max over the domain's
descendants. Each rung is also scored on ``-log10(q)`` as ``<rung>__q``, with
a paired row against the h-score. ``-log10(q)`` was the primary score of
every cell committed before 2026-11-30, so that pair is what the change of
score did; the change was made after those cells had been read, and is post
hoc with respect to them. ``ablation_provenance.tsv`` names the score and the
column behind each method. A run whose h-score is still on the old 1-100
scale is refused (``temporal_benchmark.legacy_h_score_evidence``).

``--score q`` scores every rung on ``-log10(q)`` alone, under its bare name
and with no ``__q`` rows: the layout of the cells committed before
2026-11-30, and the only way to score runs whose h-score is on the old scale.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent


def _load_sibling(name: str):
    """Import a sibling `validation/*.py` file (validation/ is not a package)."""
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, _HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


tb = _load_sibling("temporal_benchmark")
rs = _load_sibling("resampling")
tdc = _load_sibling("temporal_domain_centric")
ts = _load_sibling("temporal_surprise")

from src.domain_annotation_parser import (  # noqa: E402  (path set by tb)
    SUPRA_SOURCES,
    effective_supra_source,
)
from src.goa_parser import EVIDENCE_FILTERS  # noqa: E402
from src.run_manifest import parameter_mismatches  # noqa: E402

#: How this evaluator rebuilds supra-domains. The surprise and emergence code
#: (``src.surprise_score``) spells sub-combinations canonically (sorted ids), so
#: only ``bag`` runs can be scored; a run made with another ``--supra-mode`` is
#: refused by :func:`run_setting_mismatches` rather than scored on keys that
#: do not match.
SUPRA_MODE = "bag"

#: Which InterPro entries form supra-domains when the caller does not say:
#: the pipeline's default ``--supra-source``, entries a Pfam signature matches.
SUPRA_SOURCE = "pfam"


# --------------------------------------------------------------------------- #
# The ladder                                                                   #
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Rung:
    """One step of the ablation ladder."""

    name: str
    label: str
    adds: str
    #: sub-directory of --run-dir holding this rung's pipeline output
    run_dir: str
    #: which file in it: the direct associations or the True-Path-propagated ones
    kind: str  # "associations" | "propagated"
    #: rung this one is built on (for the paired "did this component help?" test)
    parent: str | None


LADDER: tuple[Rung, ...] = (
    Rung("single", "single domains", "-", "single", "associations", None),
    Rung(
        "supra", "+ supra-domains", "supra-domains", "supra", "associations", "single"
    ),
    Rung(
        "supra_input",
        "+ input propagation",
        "input propagation",
        "supra_input",
        "associations",
        "supra",
    ),
    Rung(
        "supra_relative",
        "+ relative inference",
        "relative inference",
        "supra_relative",
        "associations",
        "supra",
    ),
    Rung(
        "supra_output",
        "+ output propagation",
        "output propagation",
        "supra_output",
        "propagated",
        "supra",
    ),
    Rung(
        "supra_input_relative",
        "input + relative",
        "input propagation + relative inference",
        "supra_input_relative",
        "associations",
        "supra_input",
    ),
    Rung(
        "supra_input_output",
        "input + output",
        "input + output propagation",
        "supra_input_output",
        "propagated",
        "supra_input",
    ),
    Rung(
        "supra_relative_output",
        "relative + output",
        "relative inference + output propagation",
        "supra_relative_output",
        "propagated",
        "supra_relative",
    ),
    Rung(
        "full",
        "full current method",
        "input propagation + relative inference + output propagation",
        "full",
        "propagated",
        "supra_input_relative",
    ),
)

# Every one-component edge in the 2^3 hierarchy-stage factorial, plus supra
# versus single domains. These paired contrasts replace the old ambiguous
# filter-plus-propagation rung.
COMPONENT_EDGES: tuple[tuple[str, str], ...] = (
    ("supra", "single"),
    ("supra_input", "supra"),
    ("supra_relative", "supra"),
    ("supra_output", "supra"),
    ("supra_input_relative", "supra_input"),
    ("supra_input_relative", "supra_relative"),
    ("supra_input_output", "supra_input"),
    ("supra_input_output", "supra_output"),
    ("supra_relative_output", "supra_relative"),
    ("supra_relative_output", "supra_output"),
    ("full", "supra_input_relative"),
    ("full", "supra_input_output"),
    ("full", "supra_relative_output"),
)


@dataclass(frozen=True)
class TransferScore:
    """A domain -> term score the transfer can be fed, and where a run keeps it."""

    #: as written to the ``score`` column of ``ablation_provenance.tsv``
    name: str
    #: its column in ``domain_*_associations_significant.tsv``
    associations: str
    #: its column in ``domain_*_annotations_propagated.tsv``
    propagated: str

    def column(self, rung: Rung) -> str:
        """The column of ``rung``'s prediction file that carries this score."""
        return self.propagated if rung.kind == "propagated" else self.associations


#: The scores a rung can be transferred on, keyed as the ``--score`` choice of
#: the drivers that reproduce a committed table. ``h`` is the paper's (its
#: p-score sums h-scores); ``q`` ranks on ``-log10`` of the BH q-value, an
#: ancestor in the propagated file taking its best descendant's.
TRANSFER_SCORES: dict[str, TransferScore] = {
    "h": TransferScore("h-score", "hyper_score", "association_score"),
    "q": TransferScore("-log10(q)", "adj_p_value", "q_value"),
}
PRIMARY_SCORE = "h"
#: Scored beside the primary as ``<rung>__q``.
SENSITIVITY_SCORE = "q"


# --------------------------------------------------------------------------- #
# Selection-stage accounting (P1: "report counts at every selection stage")     #
# --------------------------------------------------------------------------- #
def selection_stage_counts(
    t0_map: Mapping[str, set],
    t1_exp_map: Mapping[str, set],
    all_architecture_proteins: Iterable[str],
    benchmark_all: Mapping[str, Mapping[str, set]],
    benchmark_with_domains: Mapping[str, Mapping[str, set]],
    ic: Mapping[str, float],
    ic_floors: Sequence[float],
    transfer_proteins: Iterable[str] | None = None,
) -> list[dict]:
    """Every filter between "the input files" and "the scored cohort", counted.

    The review's objection is specific and correct: an IC floor does not only
    drop *terms*, it drops *proteins* whose truth becomes empty, so IC >= 0, 2 and
    4 are not necessarily measuring the same proteins and a comparison across
    floors is not paired. This returns one row per selection stage, and for the
    IC stages also ``n_dropped_vs_ic0`` and ``pct_of_ic0`` — how much of the
    unfiltered cohort each floor loses — so that non-comparability is a number in
    the table rather than something a reader has to infer.

    ``benchmark_all`` is the no-knowledge benchmark built **without** the
    has-a-domain restriction; ``benchmark_with_domains`` is the one actually
    scored. Both are ``{aspect: {protein: truth}}``. ``transfer_proteins``,
    given when the cohort comes from another protein2ipr than the transfer
    step, adds the transfer file's own protein count and how many cohort
    proteins have no architecture to transfer through (scored as misses);
    ``all_architecture_proteins`` is then the cohort file's.
    """
    transfer = set(transfer_proteins) if transfer_proteins is not None else None
    rows: list[dict] = [
        {
            "stage": "t0_annotated_proteins",
            "aspect": "-",
            "min_ic": "-",
            "n_proteins": len(t0_map),
            "n_dropped_vs_ic0": "-",
            "pct_of_ic0": "-",
            "note": "proteins with >=1 GO annotation at t0 under the training "
            "evidence filter (the training universe)",
        },
        {
            "stage": "t1_experimental_proteins",
            "aspect": "-",
            "min_ic": "-",
            "n_proteins": len(t1_exp_map),
            "n_dropped_vs_ic0": "-",
            "pct_of_ic0": "-",
            "note": "proteins with >=1 experimental GO annotation at t1 (the gold standard)",
        },
        {
            "stage": "proteins_with_domains",
            "aspect": "-",
            "min_ic": "-",
            "n_proteins": len(set(all_architecture_proteins)),
            "n_dropped_vs_ic0": "-",
            "pct_of_ic0": "-",
            "note": (
                "proteins with >=1 InterPro domain in --cohort-interpro "
                "(the file that selects the scored cohort)"
                if transfer is not None
                else "proteins with >=1 InterPro domain (predictable at all by "
                "a domain method)"
            ),
        },
    ]
    if transfer is not None:
        rows.append(
            {
                "stage": "transfer_proteins_with_domains",
                "aspect": "-",
                "min_ic": "-",
                "n_proteins": len(transfer),
                "n_dropped_vs_ic0": "-",
                "pct_of_ic0": "-",
                "note": "proteins with >=1 InterPro domain in --interpro "
                "(predictable at all by this run's transfer step)",
            }
        )
    for aspect in ("BP", "MF", "CC"):
        rows.append(
            {
                "stage": "no_knowledge_candidates",
                "aspect": aspect,
                "min_ic": "-",
                "n_proteins": len(benchmark_all.get(aspect, {})),
                "n_dropped_vs_ic0": "-",
                "pct_of_ic0": "-",
                "note": "no t0 knowledge in this aspect, gained t1 experimental terms",
            }
        )
        rows.append(
            {
                "stage": "no_knowledge_with_domains",
                "aspect": aspect,
                "min_ic": "-",
                "n_proteins": len(benchmark_with_domains.get(aspect, {})),
                "n_dropped_vs_ic0": "-",
                "pct_of_ic0": "-",
                "note": "the scored cohort before any IC floor",
            }
        )
        if transfer is not None:
            rows.append(
                {
                    "stage": "no_knowledge_without_transfer_architectures",
                    "aspect": aspect,
                    "min_ic": "-",
                    "n_proteins": len(
                        set(benchmark_with_domains.get(aspect, {})) - transfer
                    ),
                    "n_dropped_vs_ic0": "-",
                    "pct_of_ic0": "-",
                    "note": "cohort proteins with no domain in --interpro: no "
                    "dcGO prediction, scored as misses",
                }
            )
    for aspect in ("BP", "MF", "CC"):
        base = set(benchmark_with_domains.get(aspect, {}))
        for min_ic in ic_floors:
            kept = set(
                tb.filter_by_ic(benchmark_with_domains.get(aspect, {}), ic, min_ic)
            )
            rows.append(
                {
                    "stage": "cohort_at_ic_floor",
                    "aspect": aspect,
                    "min_ic": f"{min_ic:g}",
                    "n_proteins": len(kept),
                    "n_dropped_vs_ic0": len(base) - len(kept),
                    "pct_of_ic0": (
                        round(100.0 * len(kept) / len(base), 1) if base else 0.0
                    ),
                    "note": "proteins whose truth is non-empty at this IC floor",
                }
            )
    return rows


# --------------------------------------------------------------------------- #
# Score-table helpers                                                          #
# --------------------------------------------------------------------------- #
def rung_prediction_file(
    run_root: Path, rung: Rung, domain_key: str = "interpro"
) -> Path:
    """Where a rung's domain->term table lives.

    The pipeline bakes a non-default domain key into the file stem
    (``domain_ssf_go_...``), mirroring run_dcgo_human's naming.
    """
    prefix = "domain_go" if domain_key == "interpro" else f"domain_{domain_key}_go"
    stem = (
        f"{prefix}_associations_significant.tsv"
        if rung.kind == "associations"
        else f"{prefix}_annotations_propagated.tsv"
    )
    return run_root / rung.run_dir / stem


def load_rung_scores(
    path: Path, rung: Rung, score: str = PRIMARY_SCORE
) -> dict[str, dict[str, float]]:
    """A rung's ``{domain: {term: score}}`` on one of :data:`TRANSFER_SCORES`.

    The h-score is read verbatim and ``-log10`` is taken of the q-value
    (``temporal_benchmark.load_domain_go_scores`` picks the transform from the
    column). Raises ``ValueError`` for a file without the column, or whose
    h-score is on the old 1-100 scale; the latter names ``--score q``, the
    option every driver built on this function offers.
    """
    try:
        return tb.load_domain_go_scores(path, TRANSFER_SCORES[score].column(rung))
    except tb.LegacyHScoreError as problem:
        raise tb.LegacyHScoreError(
            f"{problem} Re-run the pipeline to transfer on the h-score, or "
            f"pass --score {SENSITIVITY_SCORE} to score every rung on "
            f"{TRANSFER_SCORES[SENSITIVITY_SCORE].name} instead."
        ) from problem


def table_score(methods: Iterable[str]) -> str:
    """The ``--score`` an ``ablation_metrics.tsv`` was written under.

    Read off its ``method`` column: only a table scored on the primary score
    carries the ``<rung>__q`` sensitivity rows (:func:`build_methods`).
    """
    suffix = f"__{SENSITIVITY_SCORE}"
    scored_beside = any(str(method).endswith(suffix) for method in methods)
    return PRIMARY_SCORE if scored_beside else SENSITIVITY_SCORE


def score_choice_problem(methods: Iterable[str], score: str, table: Path) -> str | None:
    """Why ``--score score`` cannot reproduce a metrics table, or ``None``.

    For the drivers that rebuild a committed table and compare: with the
    wrong score the bare rung names hold another score's numbers, so this is
    said before anything is scored rather than found as a mismatch per cell.
    """
    found = table_score(methods)
    if found == score:
        return None
    rows = f"<rung>__{SENSITIVITY_SCORE} rows"
    return (
        f"{table} was scored on {TRANSFER_SCORES[found].name} (it has "
        f"{'' if found == PRIMARY_SCORE else 'no '}{rows}), not on "
        f"{TRANSFER_SCORES[score].name}: pass --score {found}"
    )


def recorded_fdr_thresholds(
    run_root: Path, rungs: Iterable[Rung]
) -> dict[str, float | None]:
    """Each rung's FDR threshold, as its run manifest records it.

    ``None`` for a rung with no manifest, or whose manifest records no
    threshold.
    """
    thresholds: dict[str, float | None] = {}
    for rung in rungs:
        manifest = run_root / rung.run_dir / "run_manifest_go.json"
        value = None
        if manifest.exists():
            parameters = json.loads(manifest.read_text(encoding="utf-8")).get(
                "parameters", {}
            )
            value = parameters.get("fdr_threshold")
        thresholds[rung.name] = None if value is None else float(value)
    return thresholds


def fdr_threshold_mismatches(thresholds: Mapping[str, float | None]) -> list[str]:
    """Why rungs cannot be compared: they were trained at different FDR thresholds.

    A rung contrast is meant to isolate one component; between rungs cut at
    different thresholds it also measures the cut. Empty when every recorded
    threshold is the same one, else one line naming each value and its rungs.
    Rungs with no recorded threshold (``None``) cannot be compared and are
    left out, as ``parameter_mismatches`` leaves out any setting a manifest
    does not record.
    """
    by_value: dict[float, list[str]] = defaultdict(list)
    for name, value in thresholds.items():
        if value is not None:
            by_value[value].append(name)
    if len(by_value) <= 1:
        return []
    # repr, not a rounded format: two thresholds that differ are spelled apart.
    spelled = "; ".join(
        f"{value!r} ({', '.join(names)})" for value, names in sorted(by_value.items())
    )
    return [f"rungs were trained at different FDR thresholds: {spelled}"]


def run_setting_mismatches(
    run_root: Path,
    rungs: Iterable[Rung],
    expected: Mapping[str, str],
    input_sha256: Mapping[str, str] | None = None,
) -> list[str]:
    """Rungs whose run manifest disagrees with the evaluator's settings.

    The no-knowledge cohort and IC are built from what training saw, so the
    evaluator's ``domain_key``/``evidence_filter`` must be the ones each run
    used. Likewise the evaluator must read the inputs the run was trained on:
    ``input_sha256``, if given, maps manifest input roles (the protein2ipr and
    the t0 GAF) to the evaluator's digests — see
    ``tb.training_input_mismatches``. The run's ``supra_mode`` is always
    checked against :data:`SUPRA_MODE`, and its ``supra_source`` against
    ``expected["supra_source"]`` (default :data:`SUPRA_SOURCE`) as in force
    for the domain key, since the architectures are rebuilt here; a manifest
    that records neither was made with positional windows over every entry.
    Rungs without a manifest are not checked.

    One setting is checked between the rungs rather than against the
    evaluator, which has no say in it: the FDR threshold
    (:func:`fdr_threshold_mismatches`).
    """
    expected = {"supra_mode": SUPRA_MODE, "supra_source": SUPRA_SOURCE, **expected}
    expected["supra_source"] = effective_supra_source(
        expected.get("domain_key", "interpro"), expected["supra_source"]
    )
    rungs = list(rungs)
    problems = fdr_threshold_mismatches(recorded_fdr_thresholds(run_root, rungs))
    for rung in rungs:
        manifest = run_root / rung.run_dir / "run_manifest_go.json"
        if not manifest.exists():
            continue
        problems.extend(
            f"{rung.name}: {problem}"
            for problem in parameter_mismatches(manifest, expected)
        )
        if input_sha256:
            problems.extend(
                f"{rung.name}: {problem}"
                for problem in tb.training_input_mismatches(manifest, input_sha256)
            )
    return problems


def association_count(path: Path) -> int:
    """Rows in a TSV, excluding the header (cheap; the files are large)."""
    with path.open() as handle:
        return max(0, sum(1 for _ in handle) - 1)


# --------------------------------------------------------------------------- #
# Evaluation inputs (shared with check_evaluator_cafaeval.py)                   #
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class BenchmarkInputs:
    """Everything the evaluation needs that does not depend on a rung."""

    get_ancestors: Callable[[str], set[str]]
    term_aspect: dict[str, str]
    #: retired GO id -> live id (``OntologyProcessor.alt_id_map`` / ``replaced_by_map``)
    alt_id_map: dict[str, str]
    replaced_by_map: dict[str, str]
    t0_map: dict[str, set[str]]
    t1_exp_map: dict[str, set[str]]
    #: protein -> features in ``--interpro`` (the transfer step)
    protein_domains: dict[str, list[str]]
    #: proteins with a feature in the cohort protein2ipr (``--cohort-interpro``,
    #: else ``--interpro``): the has-a-domain restriction on the cohort
    cohort_proteins: set[str]
    #: ``{aspect: {protein: truth}}`` without / with the has-a-domain restriction
    benchmark_all: dict[str, dict[str, set[str]]]
    benchmark: dict[str, dict[str, set[str]]]
    eval_proteins: set[str]
    ic: dict[str, float]
    #: propagated t0 term frequency (the naive baseline's scores)
    term_freq: dict[str, float]


def load_benchmark_inputs(
    t0_gaf: Path,
    t1_gaf: Path,
    interpro: Path,
    go_ontology: Path,
    domain_key: str,
    evidence_filter: str,
    cohort_interpro: Path | None = None,
    supra_source: str = SUPRA_SOURCE,
) -> BenchmarkInputs:  # pragma: no cover - I/O wiring
    """Parse the GAFs, ontology and architectures into the scored benchmark.

    The cohort is the no-knowledge proteins with a feature in
    ``cohort_interpro`` (default: ``interpro``); a cohort protein with none in
    ``interpro`` gets no dcGO prediction and is scored as a miss.
    ``supra_source`` is the rungs' ``--supra-source``: which entries combine
    into supra-domains on a target protein.
    """
    from loguru import logger

    if str(_ROOT) not in sys.path:
        sys.path.insert(0, str(_ROOT))

    from src.domain_annotation_parser import DomainAnnotationParser
    from src.goa_parser import EXPERIMENTAL_EVIDENCE, GOAParser, parse_goa
    from src.ontology_processor import OntologyProcessor

    logger.info("Loading GO ontology...")
    processor = OntologyProcessor(go_ontology)
    get_ancestors = processor.get_ancestors
    term_aspect = tb.build_term_aspect(processor)

    logger.info(f"Parsing t0 (training) GOA — {evidence_filter} evidence...")
    t0_map = parse_goa(t0_gaf, evidence_filter=evidence_filter)

    logger.info("Parsing t1 (test) GOA — experimental evidence only...")
    t1_exp_map = GOAParser(
        evidence_codes=EXPERIMENTAL_EVIDENCE, aspects={"P", "F", "C"}
    ).parse_gaf_file(t1_gaf)
    t0_map = tb.remap_retired_ids(
        t0_map, processor.alt_id_map, processor.replaced_by_map
    )
    t1_exp_map = tb.remap_retired_ids(
        t1_exp_map, processor.alt_id_map, processor.replaced_by_map
    )

    def feature_map(protein2ipr: Path) -> dict[str, list[str]]:
        architectures = DomainAnnotationParser(
            max_supra_domain_length=3,
            min_domain_length=10,
            domain_key=domain_key,
            supra_mode=SUPRA_MODE,
            supra_source=supra_source,
        ).parse_protein2ipr_file(protein2ipr)
        out: dict[str, list[str]] = {}
        for protein, arch in architectures.items():
            domains = list(arch.single_domains) + list(arch.supra_domains)
            if domains:
                out[protein] = domains
        return out

    logger.info("Parsing domain architectures...")
    protein_domains = feature_map(interpro)
    cohort_proteins = (
        set(feature_map(cohort_interpro)) if cohort_interpro else set(protein_domains)
    )

    # One cohort for every rung. Supra-domains are built out of single domains,
    # so "has >=1 feature" is the same set either way — which is what makes the
    # paired bootstrap across rungs legitimate.
    logger.info("Building the CAFA no-knowledge benchmark...")
    benchmark_all = tb.build_nk_benchmark_by_aspect(
        t0_map, t1_exp_map, term_aspect, get_ancestors, predictable_proteins=None
    )
    benchmark = tb.build_nk_benchmark_by_aspect(
        t0_map,
        t1_exp_map,
        term_aspect,
        get_ancestors,
        predictable_proteins=cohort_proteins,
    )
    eval_proteins = {p for aspect in benchmark.values() for p in aspect}
    for aspect, truths in benchmark.items():
        logger.info(f"  {aspect}: {len(truths):,} no-knowledge benchmark proteins")

    logger.info("Computing information content from t0...")
    ic = tb.information_content(t0_map, get_ancestors)
    n_t0 = len(t0_map)
    freq_counts: dict[str, int] = defaultdict(int)
    for terms in t0_map.values():
        for t in tb.propagate_terms(terms, get_ancestors):
            freq_counts[t] += 1
    term_freq = {t: c / n_t0 for t, c in freq_counts.items()} if n_t0 else {}

    return BenchmarkInputs(
        get_ancestors=get_ancestors,
        term_aspect=term_aspect,
        alt_id_map=processor.alt_id_map,
        replaced_by_map=processor.replaced_by_map,
        t0_map=t0_map,
        t1_exp_map=t1_exp_map,
        protein_domains=protein_domains,
        cohort_proteins=cohort_proteins,
        benchmark_all=benchmark_all,
        benchmark=benchmark,
        eval_proteins=eval_proteins,
        ic=ic,
        term_freq=term_freq,
    )


#: ``--transfer`` choice -> domain-to-protein transfer function
TRANSFERS = {
    "pscore": tb.transfer_predictions_pscore,
    "max": tb.transfer_predictions,
}


def build_methods(
    run_root: Path,
    inputs: BenchmarkInputs,
    transfer_name: str = "pscore",
    domain_key: str = "interpro",
    score: str = PRIMARY_SCORE,
) -> tuple[dict[str, dict], list[dict], dict[str, dict]]:
    """Per-protein predictions for every scored method.

    Each rung transferred on ``score`` under its own name and the naive
    baseline; on the primary score (the default) also every rung's
    ``-log10(q)`` variant, ``<rung>__q``. ``score="q"`` scores the rungs on
    ``-log10(q)`` alone — the layout of a table committed while that was the
    primary score, for the drivers that must reproduce one. Returns
    ``(methods, provenance rows, {rung: domain -> term scores})``; the last
    holds the rungs' ``score`` values and feeds the permutation null. Each
    provenance row names the score, its column and the FDR threshold the
    rung's manifest records (``not recorded`` when it records none). Raises
    ``FileNotFoundError`` when a rung's predictions are missing and
    ``ValueError`` when they cannot be read on the score asked for.
    """
    transfer = TRANSFERS[transfer_name]
    # A cohort protein with no architecture to transfer through gets no dcGO
    # prediction (only possible with a separate cohort protein2ipr).
    eval_domains = {p: inputs.protein_domains.get(p, []) for p in inputs.eval_proteins}
    # Method-name suffix -> score: the rung itself, then its sensitivity variant.
    variants = {"": score}
    if score == PRIMARY_SCORE:
        variants[f"__{SENSITIVITY_SCORE}"] = SENSITIVITY_SCORE

    methods: dict[str, dict] = {}
    provenance: list[dict] = []
    rung_scores: dict[str, dict] = {}
    fdr_thresholds = recorded_fdr_thresholds(run_root, LADDER)
    for rung in LADDER:
        path = rung_prediction_file(run_root, rung, domain_key)
        if not path.exists():
            raise FileNotFoundError(f"[{rung.name}] missing predictions: {path}")
        n_rows = association_count(path)
        for suffix, key in variants.items():
            loaded = load_rung_scores(path, rung, key)
            scores = tb.remap_retired_scores(
                loaded, inputs.alt_id_map, inputs.replaced_by_map, inputs.term_aspect
            )
            methods[f"{rung.name}{suffix}"] = transfer(
                eval_domains, scores, inputs.get_ancestors
            )
            if not suffix:
                rung_scores[rung.name] = scores
            provenance.append(
                {
                    "rung": f"{rung.name}{suffix}",
                    "label": (
                        f"{rung.label} ({TRANSFER_SCORES[key].name})"
                        if suffix
                        else rung.label
                    ),
                    "adds": "sensitivity: score column only" if suffix else rung.adds,
                    "predictions_file": str(path),
                    "n_rows": n_rows,
                    "n_domains": len(loaded),
                    "score": TRANSFER_SCORES[key].name,
                    "score_column": TRANSFER_SCORES[key].column(rung),
                    "fdr_threshold": (
                        "not recorded"
                        if fdr_thresholds[rung.name] is None
                        else repr(fdr_thresholds[rung.name])
                    ),
                }
            )
    methods["naive"] = tb.naive_predictions(inputs.eval_proteins, inputs.term_freq)
    provenance.append(
        {
            "rung": "naive",
            "label": "CAFA naive baseline",
            "adds": "-",
            "predictions_file": "-",
            "n_rows": len(inputs.term_freq),
            "n_domains": 0,
            "score": "propagated t0 term frequency",
            "score_column": "-",
            "fdr_threshold": "-",
        }
    )
    return methods, provenance, rung_scores


def floor_cell(
    truth: Mapping[str, set[str]],
    preds: Mapping[str, Mapping[str, float]],
    ic: Mapping[str, float],
    min_ic: float,
) -> tuple[dict, dict, list[float]]:
    """One aspect x IC-floor cell exactly as it is scored.

    The floor restricts **both** sides to terms with ``IC >= min_ic``; proteins
    left with no truth leave the cohort (proteins left with no prediction stay in
    it, as misses). The threshold sweep is drawn from the filtered predictions.
    Returns ``(truth, predictions, thresholds)``.
    """
    pred_f = tb.filter_by_ic(preds, ic, min_ic)
    return tb.filter_by_ic(truth, ic, min_ic), pred_f, tb._candidate_thresholds(pred_f)


def bootstrap_seed(seed: int, aspect: str, min_ic: float) -> int:
    """The paired bootstrap's seed for one aspect x IC-floor cell.

    Derived from ``--seed`` alone, so a re-analysis of the committed cells
    (``check_metric_conventions.py``) can score exactly the resamples their
    intervals were computed on.
    """
    import numpy as np

    rng = np.random.default_rng(seed)
    per_aspect = {a: int(rng.integers(0, 2**31 - 1)) for a in ("BP", "MF", "CC")}
    return per_aspect[aspect] + int(min_ic * 1000)


# --------------------------------------------------------------------------- #
# Association-level temporal metrics                                           #
# --------------------------------------------------------------------------- #
def domain_centric_rows(
    run_root: Path,
    inputs: BenchmarkInputs,
    interpro2go_t0: Path,
    interpro2go_t1: Path,
    interpro: Path,
    domain_key: str = "interpro",
    budget: int | None = None,
    reference: str = "supra_input_relative",
    n_bootstrap: int = 1000,
    seed: int = 0,
    level: float = 0.95,
) -> list[dict]:  # pragma: no cover - I/O wiring
    """Every rung scored on its associations, not on transferred proteins.

    Single-domain rows come from ``temporal_domain_centric.evaluate_rungs``
    (curated InterPro2GO pairs added t0 → t1, paired bootstrap over domains,
    ``budget`` defaulting to the smallest rung's eligible count). The
    ``emergence_enrichment`` rows pool every supra-domain association of the
    rung through ``temporal_surprise`` on the cell's own t0/t1 maps; rungs
    without supra-domains get an empty row.
    """
    from loguru import logger

    remap = tdc.retired_id_remapper(inputs.alt_id_map, inputs.replaced_by_map)
    delta = tdc.curated_delta(
        tdc.read_interpro2go(interpro2go_t0),
        tdc.read_interpro2go(interpro2go_t1),
        inputs.get_ancestors,
        remap,
    )
    universe, sig_map = tdc.read_protein2ipr_universe(interpro, domain_key)
    if domain_key == "interpro":
        sig_map = None
    logger.info(
        f"Domain-centric: {len(delta.shared_domains):,} shared InterPro2GO domains, "
        f"{len(delta.added):,} added propagated pairs; universe {len(universe):,}"
    )
    rungs = [
        tdc.load_rung(
            r.name, rung_prediction_file(run_root, r, domain_key), sig_map, remap
        )
        for r in LADDER
    ]
    rows = tdc.evaluate_rungs(
        rungs,
        delta,
        inputs.get_ancestors,
        universe=universe,
        budget=budget,
        reference=reference,
        n_bootstrap=n_bootstrap,
        seed=seed,
        level=level,
    )
    used_budget = rows[0]["budget"] if rows else budget

    t0_prop = {
        p: tb.propagate_terms(t, inputs.get_ancestors) for p, t in inputs.t0_map.items()
    }
    t1_prop = {
        p: tb.propagate_terms(t, inputs.get_ancestors)
        for p, t in inputs.t1_exp_map.items()
    }
    blank = {
        "ci_lo": float("nan"),
        "ci_hi": float("nan"),
        "reference": reference,
        "delta": float("nan"),
        "delta_ci_lo": float("nan"),
        "delta_ci_hi": float("nan"),
        "budget": used_budget,
        "n_replicates": 0,
        "ranking": tdc.RANKING,
    }
    for rung in LADDER:
        pairs = ts.supra_associations(
            rung_prediction_file(run_root, rung, domain_key), remap
        )
        result = ts.emergence_enrichment(
            pairs,
            inputs.protein_domains,
            t0_prop,
            t1_prop,
            n_resamples=n_bootstrap,
            seed=seed,
            name=rung.name,
        )
        logger.info(
            f"  [{rung.name}] emergence: {result.n_associations:,} supra associations, "
            f"{result.n_predicted:,} predictions, enrichment {result.enrichment:.2f} "
            f"[{result.ci_low:.2f}, {result.ci_high:.2f}]"
        )
        rows.append(
            {
                **blank,
                "rung": rung.name,
                "metric": "emergence_enrichment",
                "value": result.enrichment,
                "ci_lo": result.ci_low,
                "ci_hi": result.ci_high,
                "n_replicates": n_bootstrap,
            }
        )
        for metric, value in (
            ("emergence_n_associations", result.n_associations),
            ("emergence_n_predictions", result.n_predicted),
            ("emergence_n_hits", result.n_hit),
            ("emergence_expected_rate", result.expected_rate),
        ):
            rows.append({**blank, "rung": rung.name, "metric": metric, "value": value})
    return rows


# --------------------------------------------------------------------------- #
# Driver                                                                       #
# --------------------------------------------------------------------------- #
def build_parser():
    """The command line of :func:`main`."""
    import argparse

    parser = argparse.ArgumentParser(
        description="dcGO component ablation with bootstrap CIs and a permutation null "
        "(VALIDATION_PLAN §4)."
    )
    parser.add_argument("--t0-gaf", type=Path, required=True)
    parser.add_argument("--t1-gaf", type=Path, required=True)
    parser.add_argument(
        "--run-dir",
        type=Path,
        default=Path("results/ablation"),
        help="Root holding one sub-directory per current-code factorial run",
    )
    parser.add_argument(
        "--interpro",
        type=Path,
        default=Path("data/interim/protein2ipr_human.dat.gz"),
        help="protein2ipr file for the transfer step and the InterPro2GO "
        "domain universe — must be the one the runs under --run-dir were "
        "trained on, unless --training-interpro names that "
        "(default: data/interim/protein2ipr_human.dat.gz)",
    )
    parser.add_argument(
        "--training-interpro",
        type=Path,
        default=None,
        help="protein2ipr file the runs under --run-dir were trained on, when "
        "it is not --interpro (default: --interpro). For a cell trained on "
        "another universe than it is scored on, e.g. all species scored on "
        "human proteins: the run manifests are checked against this file, "
        "while --interpro still drives the transfer step and the InterPro2GO "
        "domain universe. Both files' provenance records must name the same "
        "interpro_source (one InterPro release)",
    )
    parser.add_argument(
        "--training-gaf",
        type=Path,
        default=None,
        help="GAF the runs under --run-dir were trained on, when it is not "
        "--t0-gaf (default: --t0-gaf). The run manifests are checked against "
        "this file; the cohort, IC and naive baseline still come from "
        "--t0-gaf. Refused if its date-generated is later than --t0-gaf's, "
        "or if under --evidence-filter it annotates a benchmark protein in "
        "the aspect it is held out in",
    )
    parser.add_argument(
        "--cohort-interpro",
        type=Path,
        default=None,
        help="protein2ipr file whose proteins define the scored cohort "
        "(default: --interpro). Pass one file to score cells trained on "
        "different architectures on the same proteins; a cohort protein with "
        "no domain in --interpro is scored with no dcGO predictions",
    )
    parser.add_argument(
        "--domain-key",
        choices=["interpro", "ssf"],
        default="interpro",
        help="Which protein2ipr column defines a domain — must match the "
        "--domain-key the pipeline runs under --run-dir were made with "
        "(default: interpro)",
    )
    parser.add_argument(
        "--supra-source",
        choices=list(SUPRA_SOURCES),
        default=SUPRA_SOURCE,
        help="Which InterPro entries formed the rungs' supra-domains — must "
        "match the --supra-source the runs under --run-dir were made with: "
        "'pfam' (default), only entries a Pfam signature matches on the "
        "protein, or 'all', as in runs made before the option existed. Does "
        "not apply under --domain-key ssf",
    )
    parser.add_argument(
        "--evidence-filter",
        choices=EVIDENCE_FILTERS,
        default="manual",
        help="t0 evidence filter — must match the --evidence-filter the pipeline "
        "runs were trained with, since the no-knowledge cohort and IC are built "
        "from what training saw (default: manual)",
    )
    parser.add_argument(
        "--go-ontology", type=Path, default=Path("data/raw/go_ontology/go-basic.obo")
    )
    parser.add_argument("--output-dir", type=Path, default=Path("validation"))
    parser.add_argument("--transfer", choices=sorted(TRANSFERS), default="pscore")
    parser.add_argument(
        "--score",
        choices=sorted(TRANSFER_SCORES),
        default=PRIMARY_SCORE,
        help="Transfer score: h, the h-score, with every rung also scored on "
        "-log10(q) as <rung>__q (default); or q, every rung on -log10(q) alone "
        "under its bare name — the layout of the cells committed before "
        "2026-11-30, and the only way to score runs whose h-score is on the "
        "old 1-100 scale. ablation_provenance.tsv records which",
    )
    parser.add_argument(
        "--min-ic",
        type=float,
        action="append",
        metavar="BITS",
        help="Information-content floor(s). Default: 0, 2, 4.",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Protein-level bootstrap replicates (default: 1000)",
    )
    parser.add_argument(
        "--n-permutations",
        type=int,
        default=200,
        help="Seeded domain-label permutations for the null (default: 200). The "
        "smallest attainable empirical p is 1/(n+1).",
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--ci-level", type=float, default=0.95, help="Percentile interval coverage"
    )
    parser.add_argument(
        "--null-rung",
        default="supra",
        help="Which rung the permutation null is computed against (default: supra, "
        "the configuration reported in §2)",
    )
    parser.add_argument(
        "--interpro2go-t0",
        type=Path,
        default=None,
        help="InterPro2GO of the training release (e.g. "
        "data/raw/interpro_archive/85.0/interpro2go). With --interpro2go-t1, "
        "adds the association-level temporal metrics "
        "(ablation_domain_centric.tsv)",
    )
    parser.add_argument(
        "--interpro2go-t1",
        type=Path,
        default=None,
        help="Current InterPro2GO (e.g. data/raw/interpro2go/interpro2go)",
    )
    parser.add_argument(
        "--domain-centric-budget",
        type=int,
        default=None,
        help="Top-N direct single-domain associations by q for the "
        "precision_at_budget rows (default: the smallest rung's eligible count)",
    )
    parser.add_argument(
        "--match-cell",
        type=Path,
        default=None,
        help="A scored cell (its directory) this evaluation must match: every "
        "evaluation-input SHA-256 both record in ablation_provenance.tsv "
        "(transfer and cohort protein2ipr, t0/t1 GAFs, GO, InterPro2GO) must "
        "be equal, or nothing is scored; and its precision_at_budget budget is "
        "used unless --domain-centric-budget is given. For a cell that differs "
        "from another in training only",
    )
    parser.add_argument(
        "--domain-centric-reference",
        default="supra_input_relative",
        help="Rung the domain-centric deltas are taken against "
        "(default: supra_input_relative)",
    )
    return parser


#: ``ablation_provenance.tsv`` columns that identify the evaluation (not the
#: training): what ``--match-cell`` compares with another cell's.
EVALUATION_SHA256_COLUMNS = (
    "interpro_sha256",
    "cohort_interpro_sha256",
    "t0_gaf_sha256",
    "t1_gaf_sha256",
    "go_ontology_sha256",
    "interpro2go_t0_sha256",
    "interpro2go_t1_sha256",
)


@dataclass(frozen=True)
class EvaluationFiles:
    """Every file one evaluation reads, resolved from the command line.

    The evaluation side (``interpro`` for the transfer step and the
    InterPro2GO domain universe, the cohort, the t0/t1 GAFs, GO, InterPro2GO)
    and the training side (what the rung manifests must record) are named
    apart: they differ for a cell trained on a wider universe than it is
    scored on. ``cohort_interpro`` is ``None`` when not given (the cohort is
    then ``interpro``'s proteins).
    """

    interpro: Path
    cohort_interpro: Path | None
    t0_gaf: Path
    t1_gaf: Path
    go_ontology: Path
    training_interpro: Path
    training_gaf: Path
    interpro2go_t0: Path | None = None
    interpro2go_t1: Path | None = None

    @classmethod
    def from_args(cls, args) -> "EvaluationFiles":
        return cls(
            interpro=args.interpro,
            cohort_interpro=args.cohort_interpro,
            t0_gaf=args.t0_gaf,
            t1_gaf=args.t1_gaf,
            go_ontology=args.go_ontology,
            training_interpro=args.training_interpro or args.interpro,
            training_gaf=args.training_gaf or args.t0_gaf,
            interpro2go_t0=args.interpro2go_t0,
            interpro2go_t1=args.interpro2go_t1,
        )

    @property
    def cohort(self) -> Path:
        return self.cohort_interpro or self.interpro

    def paths(self) -> list[Path]:
        """Every input, once each, for the existence check."""
        return list(
            dict.fromkeys(
                p
                for p in (
                    self.t0_gaf,
                    self.t1_gaf,
                    self.interpro,
                    self.cohort,
                    self.training_interpro,
                    self.training_gaf,
                    self.go_ontology,
                    self.interpro2go_t0,
                    self.interpro2go_t1,
                )
                if p is not None
            )
        )

    def inputs_used(self, sha256: Callable[[Path], str]) -> dict[str, str]:
        """File and SHA-256 of every input, as ``ablation_provenance.tsv``
        records them (each file hashed once)."""
        digests: dict[Path, str] = {}

        def digest(path: Path) -> str:
            if path not in digests:
                digests[path] = sha256(path)
            return digests[path]

        named = {
            "interpro": self.interpro,
            "cohort_interpro": self.cohort,
            "t0_gaf": self.t0_gaf,
            "t1_gaf": self.t1_gaf,
            # What the rungs were trained on: the same files as above unless
            # the cell was trained on a wider universe than it is scored on.
            "training_interpro": self.training_interpro,
            "training_gaf": self.training_gaf,
            "go_ontology": self.go_ontology,
            "interpro2go_t0": self.interpro2go_t0,
            "interpro2go_t1": self.interpro2go_t1,
        }
        used: dict[str, str] = {}
        for name, path in named.items():
            if path is not None:
                used[f"{name}_file"] = str(path)
                used[f"{name}_sha256"] = digest(path)
        return used

    @staticmethod
    def manifest_sha256(inputs_used: Mapping[str, str]) -> dict[str, str]:
        """Manifest input role -> the digest every rung must record: the
        training files', never the evaluation's."""
        return {
            "domain_annotations": inputs_used["training_interpro_sha256"],
            "gaf": inputs_used["training_gaf_sha256"],
        }


def training_input_problems(
    files: EvaluationFiles,
    date_generated: Callable[[Path], str | None],
    interpro_source: Callable[[Path], str | None],
) -> list[str]:
    """Why training files named apart cannot stand in for the evaluation's.

    While training and evaluation read the same files, the run manifests' hash
    check ties the transfer architectures and the t0 GAF to what the rungs
    were trained on. Named apart, they need a check of their own: the training
    GAF's ``date-generated`` may not be later than the t0 GAF's (nothing seen
    in training may postdate the cut), and the two protein2ipr subsets must
    record the same ``interpro_source`` (one InterPro release on both sides,
    so the transfer does not read architectures from after t0). A date or a
    source that cannot be read is a problem too.
    """
    problems = []
    if files.training_gaf != files.t0_gaf:
        trained, cut = date_generated(files.training_gaf), date_generated(files.t0_gaf)
        if trained is None or cut is None:
            problems.append(
                f"no date-generated in {files.training_gaf if trained is None else files.t0_gaf}: "
                "cannot check the training GAF is not later than the t0 GAF"
            )
        elif trained > cut:
            problems.append(
                f"training GAF {files.training_gaf} was generated {trained}, "
                f"after the t0 GAF {files.t0_gaf} ({cut})"
            )
    if files.training_interpro != files.interpro:
        sources = {
            path: interpro_source(path)
            for path in (files.training_interpro, files.interpro)
        }
        missing = [str(path) for path, source in sources.items() if source is None]
        if missing:
            problems.append(
                f"no provenance record (interpro_source) for {', '.join(missing)}: "
                "cannot check training and transfer architectures are one release"
            )
        elif len(set(sources.values())) > 1:
            problems.append(
                "training and transfer architectures come from different "
                "protein2ipr files: "
                + "; ".join(f"{path} from {source}" for path, source in sources.items())
            )
    return problems


def training_label_leaks(
    training_map: Mapping[str, set[str]],
    benchmark: Mapping[str, Mapping[str, set[str]]],
    term_aspect: Mapping[str, str],
    get_ancestors: Callable[[str], set[str]],
) -> dict[str, list[str]]:
    """Benchmark proteins the training GAF already annotates in their aspect.

    ``benchmark[aspect]`` holds proteins with no t0 annotation in ``aspect``
    (no-knowledge). If the training GAF, under the training evidence filter,
    gives one of them a term in that aspect, the rungs saw a label the
    benchmark holds out. Aspect -> sorted proteins, only aspects with any.
    """
    leaks: dict[str, list[str]] = {}
    for aspect, proteins in benchmark.items():
        found = sorted(
            protein
            for protein in proteins
            if protein in training_map
            and aspect
            in {
                term_aspect.get(t)
                for t in tb.propagate_terms(training_map[protein], get_ancestors)
            }
        )
        if found:
            leaks[aspect] = found
    return leaks


def _read_tsv(path: Path) -> list[dict[str, str]]:
    import csv

    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def match_cell_problems(
    cell: Path, inputs_used: Mapping[str, str]
) -> tuple[list[str], list[str]]:
    """(problems, unchecked columns) against another cell's evaluation inputs.

    Every :data:`EVALUATION_SHA256_COLUMNS` value recorded in ``cell``'s
    ``ablation_provenance.tsv`` must equal this evaluation's: the two cells
    then score on the same truth, cohort, transfer architectures and
    ontology. A column one of them does not record is returned as unchecked
    (cells made before it was recorded).
    """
    provenance = cell / "ablation_provenance.tsv"
    if not provenance.exists():
        return [f"{provenance} does not exist"], []
    rows = _read_tsv(provenance)
    if not rows:
        return [f"{provenance} has no rows"], []
    problems, unchecked = [], []
    for column in EVALUATION_SHA256_COLUMNS:
        recorded = {row.get(column) or None for row in rows}
        ours = inputs_used.get(column)
        if recorded == {None} or ours is None:
            unchecked.append(column)
            continue
        if recorded != {ours}:
            problems.append(
                f"{column}: {cell} recorded {', '.join(sorted(map(str, recorded)))}; "
                f"this evaluation reads {ours}"
            )
    return problems, unchecked


def match_cell_budget(cell: Path, required: bool = False) -> int | None:
    """The fixed budget of ``cell``'s ``precision_at_budget`` rows (``None``:
    the cell has no domain-centric table). One value, ranked as
    :data:`temporal_domain_centric.RANKING`, or a ``ValueError``.

    ``required``: the endpoint is scored and no budget was given, so without
    the cell's budget it would fall back to this cell's own smallest rung,
    which is not the equal-budget comparison --match-cell asks for. A missing
    table is then a ``ValueError`` too.
    """
    table = cell / "ablation_domain_centric.tsv"
    if not table.exists():
        if required:
            raise ValueError(
                f"{cell} has no ablation_domain_centric.tsv to take the fixed "
                "budget from (score it with the InterPro2GO endpoint first, or "
                "give --domain-centric-budget)"
            )
        return None
    rows = _read_tsv(table)
    # A cell ranked another way may have counted its budget another way (the
    # rule before 2026-12-21 counted a propagated file's ancestor rows).
    rankings = {row.get("ranking") or "" for row in rows}
    if rankings != {tdc.RANKING}:
        shown = sorted(r or "q, then ids (before 2026-12-21)" for r in rankings)
        raise ValueError(
            f"{table} ranks precision_at_budget by {'; '.join(shown)}, "
            f"not {tdc.RANKING!r}"
        )
    budgets = {row["budget"] for row in rows if row.get("budget")}
    if len(budgets) != 1:
        raise ValueError(f"{table} records budgets {sorted(budgets)}, not one")
    return int(float(budgets.pop()))


def main() -> int:  # pragma: no cover - I/O wiring
    import pandas as pd
    from loguru import logger

    logger.remove()
    logger.add(sys.stderr, level="INFO")

    if str(_ROOT) not in sys.path:
        sys.path.insert(0, str(_ROOT))
    from src.goa_parser import gaf_date_generated, parse_goa
    from src.run_manifest import sha256_file
    from src.universe_provenance import read_marker

    parser = build_parser()
    args = parser.parse_args()
    ic_floors = sorted(set(args.min_ic)) if args.min_ic else [0.0, 2.0, 4.0]
    if (args.interpro2go_t0 is None) != (args.interpro2go_t1 is None):
        parser.error("--interpro2go-t0 and --interpro2go-t1 go together")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    files = EvaluationFiles.from_args(args)
    for path in files.paths():
        if not path.exists():
            logger.error(f"Missing required input: {path}")
            return 1
    # Every method is scored with these inputs; recorded per provenance row.
    inputs_used = files.inputs_used(sha256_file)

    def interpro_source(path: Path) -> str | None:
        marker = read_marker(path)
        return None if marker is None else marker.interpro_source

    problems = training_input_problems(files, gaf_date_generated, interpro_source)
    budget = args.domain_centric_budget
    if args.match_cell is not None:
        mismatched, unchecked = match_cell_problems(args.match_cell, inputs_used)
        problems += [f"--match-cell {problem}" for problem in mismatched]
        if unchecked:
            logger.warning(
                f"--match-cell {args.match_cell}: not checked (recorded by one "
                f"side only): {', '.join(unchecked)}"
            )
        try:
            cell_budget = match_cell_budget(
                args.match_cell,
                required=budget is None and args.interpro2go_t0 is not None,
            )
        except ValueError as problem:
            problems.append(f"--match-cell {problem}")
            cell_budget = None
        if budget is None:
            budget = cell_budget
        elif cell_budget is not None and budget != cell_budget:
            logger.warning(
                f"--domain-centric-budget {budget} overrides {args.match_cell}'s "
                f"{cell_budget}"
            )
    if problems:
        for problem in problems:
            logger.error(f"Input mismatch — {problem}")
        return 1
    mismatches = run_setting_mismatches(
        args.run_dir,
        LADDER,
        {
            "domain_key": args.domain_key,
            "evidence_filter": args.evidence_filter,
            "supra_source": args.supra_source,
        },
        input_sha256=EvaluationFiles.manifest_sha256(inputs_used),
    )
    if mismatches:
        for problem in mismatches:
            logger.error(f"Settings mismatch — {problem}")
        return 1
    # Not a refusal: a rung without a manifest is scored unchecked on every
    # other setting too. Said here, and in the provenance table.
    unrecorded = [
        name
        for name, value in recorded_fdr_thresholds(args.run_dir, LADDER).items()
        if value is None
    ]
    if unrecorded:
        logger.warning(
            f"No FDR threshold recorded for {', '.join(unrecorded)}: not "
            "checked against the other rungs"
        )

    # ---------------------------------------------------------------- inputs --
    inputs = load_benchmark_inputs(
        files.t0_gaf,
        files.t1_gaf,
        files.interpro,
        files.go_ontology,
        args.domain_key,
        args.evidence_filter,
        cohort_interpro=files.cohort_interpro,
        supra_source=args.supra_source,
    )
    benchmark, ic, term_aspect = inputs.benchmark, inputs.ic, inputs.term_aspect
    if not inputs.eval_proteins:
        logger.error("Empty benchmark.")
        return 1
    if files.training_gaf != files.t0_gaf:
        # The benchmark is no-knowledge under the t0 GAF; the rungs saw the
        # training GAF. A held-out protein it annotates in its aspect leaks.
        logger.info(
            f"Checking {files.training_gaf} for labels on held-out proteins "
            f"({args.evidence_filter} evidence)..."
        )
        training_map = tb.remap_retired_ids(
            parse_goa(files.training_gaf, evidence_filter=args.evidence_filter),
            inputs.alt_id_map,
            inputs.replaced_by_map,
        )
        leaks = training_label_leaks(
            training_map, benchmark, term_aspect, inputs.get_ancestors
        )
        del training_map
        if leaks:
            for aspect, proteins in leaks.items():
                logger.error(
                    f"Training GAF annotates {len(proteins)} {aspect} benchmark "
                    f"protein(s) in {aspect}: {', '.join(proteins[:10])}"
                    + (" ..." if len(proteins) > 10 else "")
                )
            return 1

    counts = selection_stage_counts(
        inputs.t0_map,
        inputs.t1_exp_map,
        inputs.cohort_proteins,
        inputs.benchmark_all,
        benchmark,
        ic,
        ic_floors,
        transfer_proteins=set(inputs.protein_domains)
        if files.cohort_interpro
        else None,
    )

    # ----------------------------------------------------- transfer per rung --
    # Before anything is written: a run that is refused here (a missing rung,
    # an h-score on the old scale) must leave --output-dir as it found it,
    # which may be a committed cell.
    try:
        methods, provenance, rung_scores = build_methods(
            args.run_dir, inputs, args.transfer, args.domain_key, score=args.score
        )
    except (FileNotFoundError, ValueError) as problem:
        logger.error(str(problem))
        return 1
    counts_file = args.output_dir / "ablation_selection_counts.tsv"
    pd.DataFrame(counts).to_csv(counts_file, sep="\t", index=False)
    logger.info(f"✓ Selection-stage counts: {counts_file}")
    provenance = [{**row, **inputs_used} for row in provenance]
    pd.DataFrame(provenance).to_csv(
        args.output_dir / "ablation_provenance.tsv", sep="\t", index=False
    )

    # --------------------------------------------------- evaluate + bootstrap --
    metric_rows: list[dict] = []
    paired_rows: list[dict] = []

    aspect_preds = {
        name: {
            aspect: tb.restrict_to_aspect(preds, aspect, term_aspect)
            for aspect in ("BP", "MF", "CC")
        }
        for name, preds in methods.items()
    }

    for aspect in ("BP", "MF", "CC"):
        if not benchmark[aspect]:
            continue
        for min_ic in ic_floors:
            true_a = tb.filter_by_ic(benchmark[aspect], ic, min_ic)
            if not true_a:
                continue
            panels: dict[str, rs.EvaluationPanel] = {}
            observed: dict[str, dict[str, float]] = {}
            rows_here: dict[str, dict] = {}
            for name in methods:
                truth_f, pred_f, taus = floor_cell(
                    benchmark[aspect], aspect_preds[name][aspect], ic, min_ic
                )
                panel = rs.build_panel(pred_f, truth_f, ic, taus)
                panels[name] = panel
                observed[name] = rs.panel_metrics(panel)
                row = {
                    "aspect": aspect,
                    "min_ic": min_ic,
                    "method": name,
                    **observed[name],
                }
                rows_here[name] = row
                metric_rows.append(row)
                logger.info(
                    f"  [{aspect} IC>={min_ic:g}] {name:16s} F_max={observed[name]['f_max']:.4f} "
                    f"AUPRC={observed[name]['auprc']:.4f} "
                    f"cov={observed[name]['coverage_at_fmax']:.2f} "
                    f"(n={observed[name]['n_eval_proteins']})"
                )

            logger.info(
                f"  [{aspect} IC>={min_ic:g}] paired bootstrap, {args.n_bootstrap} replicates..."
            )
            reps = rs.paired_bootstrap(
                panels,
                metrics=("f_max", "auprc"),
                n_replicates=args.n_bootstrap,
                seed=bootstrap_seed(args.seed, aspect, min_ic),
                level=args.ci_level,
            )
            for name in panels:
                for metric in ("f_max", "auprc"):
                    lo, hi = rs.percentile_ci(reps[f"{name}::{metric}"], args.ci_level)
                    rows_here[name][f"{metric}_ci_lo"] = lo
                    rows_here[name][f"{metric}_ci_hi"] = hi

            # Paired comparisons that matter: each rung against the component it
            # adds to, against the naive baseline, and against itself on the
            # sensitivity score (what the choice of transfer score did).
            comparisons = list(COMPONENT_EDGES)
            comparisons += [(r.name, "naive") for r in LADDER]
            comparisons += [("full", "single")]
            comparisons += [(r.name, f"{r.name}__{SENSITIVITY_SCORE}") for r in LADDER]
            for a_name, b_name in comparisons:
                if a_name not in panels or b_name not in panels:
                    continue
                for metric in ("f_max", "auprc"):
                    paired_rows.append(
                        {
                            "aspect": aspect,
                            "min_ic": min_ic,
                            "n_eval_proteins": panels[a_name].n_proteins,
                            **rs.summarise_paired(
                                reps,
                                a_name,
                                b_name,
                                metric,
                                observed[a_name][metric],
                                observed[b_name][metric],
                                level=args.ci_level,
                            ),
                        }
                    )

    metrics_file = args.output_dir / "ablation_metrics.tsv"
    pd.DataFrame(metric_rows).to_csv(metrics_file, sep="\t", index=False)
    logger.info(f"✓ Ablation metrics: {metrics_file}")

    paired_file = args.output_dir / "ablation_paired_bootstrap.tsv"
    pd.DataFrame(paired_rows).to_csv(paired_file, sep="\t", index=False)
    logger.info(f"✓ Paired bootstrap: {paired_file}")

    # ------------------------------------------- association-level metrics --
    if args.interpro2go_t0 is not None:
        if args.domain_centric_reference not in {r.name for r in LADDER}:
            logger.error(
                f"--domain-centric-reference {args.domain_centric_reference} "
                "is not a rung of the ladder"
            )
            return 1
        logger.info("Association-level temporal metrics (domain-centric)...")
        dc_rows = domain_centric_rows(
            args.run_dir,
            inputs,
            args.interpro2go_t0,
            args.interpro2go_t1,
            files.interpro,
            domain_key=args.domain_key,
            budget=budget,
            reference=args.domain_centric_reference,
            n_bootstrap=args.n_bootstrap,
            seed=args.seed,
            level=args.ci_level,
        )
        dc_file = args.output_dir / "ablation_domain_centric.tsv"
        pd.DataFrame(dc_rows).to_csv(dc_file, sep="\t", index=False)
        logger.info(f"✓ Domain-centric metrics: {dc_file}")

    # ------------------------------------------------------ permutation null --
    if args.n_permutations > 0:
        null_rung = args.null_rung
        if null_rung not in rung_scores:
            logger.error(f"--null-rung {null_rung} is not a rung of the ladder")
            return 1
        logger.info(
            f"Permutation null: {args.n_permutations} seeded domain-label permutations "
            f"of the '{null_rung}' association table..."
        )
        base_scores = rung_scores[null_rung]
        transfer = TRANSFERS[args.transfer]
        eval_domains = {
            p: inputs.protein_domains.get(p, []) for p in inputs.eval_proteins
        }
        null_samples: dict[tuple[str, float, str], list[float]] = defaultdict(list)
        for i in range(args.n_permutations):
            seed = args.seed * 1_000_003 + i
            shuffled = tb.shuffle_domain_go(base_scores, seed=seed)
            preds = transfer(eval_domains, shuffled, inputs.get_ancestors)
            for aspect in ("BP", "MF", "CC"):
                if not benchmark[aspect]:
                    continue
                pred_a = tb.restrict_to_aspect(preds, aspect, term_aspect)
                for min_ic in ic_floors:
                    true_a = tb.filter_by_ic(benchmark[aspect], ic, min_ic)
                    if not true_a:
                        continue
                    truth_f, pred_f, taus = floor_cell(
                        benchmark[aspect], pred_a, ic, min_ic
                    )
                    panel = rs.build_panel(pred_f, truth_f, ic, taus)
                    vals = rs.panel_metrics(panel)
                    null_samples[(aspect, min_ic, "f_max")].append(vals["f_max"])
                    null_samples[(aspect, min_ic, "auprc")].append(vals["auprc"])
            if (i + 1) % 10 == 0:
                logger.info(f"  permutation {i + 1}/{args.n_permutations}")

        null_rows = []
        observed_lookup = {
            (r["aspect"], r["min_ic"], r["method"]): r for r in metric_rows
        }
        for (aspect, min_ic, metric), samples in sorted(null_samples.items()):
            obs = observed_lookup[(aspect, min_ic, null_rung)][metric]
            null_rows.append(
                {
                    "aspect": aspect,
                    "min_ic": min_ic,
                    "metric": metric,
                    "rung": null_rung,
                    "n_eval_proteins": observed_lookup[(aspect, min_ic, null_rung)][
                        "n_eval_proteins"
                    ],
                    **rs.summarise_null(obs, samples, level=args.ci_level),
                }
            )
        null_file = args.output_dir / "ablation_permutation_null.tsv"
        pd.DataFrame(null_rows).to_csv(null_file, sep="\t", index=False)
        logger.info(f"✓ Permutation null: {null_file}")

    logger.info("=" * 70)
    logger.info("ABLATION COMPLETE")
    for aspect in ("BP", "MF", "CC"):
        for min_ic in ic_floors:
            line = [f"{aspect} IC>={min_ic:g}:"]
            for rung in LADDER:
                row = next(
                    (
                        r
                        for r in metric_rows
                        if r["aspect"] == aspect
                        and r["min_ic"] == min_ic
                        and r["method"] == rung.name
                    ),
                    None,
                )
                if row:
                    line.append(f"{rung.name}={row['f_max']:.3f}")
            if len(line) > 1:
                logger.info("  " + " ".join(line))
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
