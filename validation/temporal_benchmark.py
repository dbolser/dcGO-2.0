#!/usr/bin/env python3
"""Temporal held-out benchmark (CAFA-style) for dcGO — VALIDATION_PLAN.md §2.

This is the precision-capable test the InterPro2GO coverage comparison (§1) could
not provide. The idea, following CAFA:

  * Train domain->GO associations using only annotations available at an early
    GOA release ``t0``.
  * Build a **no-knowledge** benchmark (CAFA-style), per aspect: proteins that
    had no experimental annotation in that aspect at ``t0`` but gained one by a
    later release ``t1``. Each such protein's truth is its *full* propagated
    ``t1`` experimental term set in that aspect — so every scored term is a
    genuine prediction, never memorised from training.
  * Transfer the ``t0`` domain associations to each benchmark protein via its
    domains — by default the paper's p-score, which sums the **h-scores** of
    the protein's domains and supra-domains (Fang & Gough 2013, Eq. 1; see
    :func:`transfer_predictions_pscore` and :func:`load_domain_go_scores`) —
    then score with the CAFA **protein-centric** metrics: ``F_max``,
    ``S_min`` (information-content weighted) and ``AUPRC``, reported separately
    per GO aspect (BP / MF / CC).
  * Optionally sweep an **information-content floor** (``--min-ic``): excluding
    near-universal low-IC terms (e.g. GO:0005515 "protein binding", ~85% of human
    experimental MF annotations) tests whether the naive baseline's F_max lead is
    just base-rate recovery of generic terms.

The domain architectures come from ``--interpro``. By default that is the
current ``protein2ipr`` subset, so only the GOA annotations move in time and the
split is purely on the annotation side. Passing a subset of an archived
InterPro release (``extract_human_interpro.py --source``) moves the
architectures to t0 too; it must be the file the predictions were trained on,
which is checked against the run manifest beside ``--predictions``. So are the
settings the architectures are rebuilt with, so that a target protein gets
the supra-domains training formed: ``--domain-key``, ``--supra-mode`` and
``--supra-source`` (by default only the InterPro entries a Pfam signature
matches on the protein combine, InterPro's own definition of a domain
architecture; single entries are not affected). A run made before
``--supra-source`` existed combined every entry: score it with
``--supra-source all``.

The metric maths lives in small pure functions (unit-tested in
``tests/unit/test_temporal_benchmark.py``); the ``main`` at the bottom wires them
to real files.

Notes / deliberate simplifications (documented so they are not oversold):
  * Information content is the **marginal** IC, ``IC(t) = -log2(P(t))`` estimated
    from the propagated ``t0`` training frequencies. This is the common CAFA
    approximation, not the full Clark & Radivojac information-accretion (which
    conditions on parents). It is enough to weight rare, specific terms above
    generic ones for ``S_min``.
  * The three aspect roots (GO:0008150 / GO:0003674 / GO:0005575) are excluded
    from evaluation — they are trivially true for every protein.
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Container, Iterable, Mapping, Sequence

if TYPE_CHECKING:
    import pandas as pd

# Runnable both as a package module and as a bare script (repo convention).
_PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from src.information_content import (  # noqa: E402
    information_content_from_term_sets as shared_information_content_from_term_sets,
)
from src.run_manifest import (  # noqa: E402
    H_SCORE_HYPERGEOMETRIC_Z,
    manifest_for_output,
)

# The three GO aspect roots — trivially true, excluded from scoring (CAFA does
# the same). Also used to map a term to its aspect via namespace.
BP_ROOT = "GO:0008150"
MF_ROOT = "GO:0003674"
CC_ROOT = "GO:0005575"
ASPECT_ROOTS = frozenset({BP_ROOT, MF_ROOT, CC_ROOT})

#: Lowest cutoff F_max is read at: CAFA-evaluator's threshold grid starts at
#: its step (0.001 as the §4 cross-check ran it) and cannot reach below. The
#: same value is ``resampling.CAFA_MIN_TAU`` (the two files share no import).
CAFA_MIN_TAU = 0.001

# namespace (obonet) -> short aspect code
NAMESPACE_TO_ASPECT = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}

#: Columns the pipeline exports the h-score (the hypergeometric z-score) in:
#: ``hyper_score`` in ``domain_*_associations_significant.tsv`` and
#: ``association_score`` in ``domain_*_annotations_propagated.tsv``, where an
#: ancestor row carries the max over the domain's significant descendants.
H_SCORE_COLUMNS = ("hyper_score", "association_score")

#: What the same columns held before the h-score was a z-score
#: (:func:`reproduces_legacy_h_score`), as refusal messages spell it.
LEGACY_H_SCORE_FORMULA = "min(100, max(1, -10 log10 p_value))"

#: Probability columns: ranked as ``-log10`` unless the caller says otherwise.
PROBABILITY_COLUMNS = frozenset({"p_value", "adj_p_value", "q_value"})

#: Sums closer than this (relative to the largest) are one value: the same
#: contributions added in another order differ in the last bits, and min-max
#: scaling would stretch that rounding noise over the whole of [0, 1].
EQUAL_SUMS_RTOL = 1e-9

GetAncestors = Callable[[str], set[str]]
# protein -> {go_term: score}
PredScores = Mapping[str, Mapping[str, float]]
# protein -> {go_term}
TrueSets = Mapping[str, set[str]]


# --------------------------------------------------------------------------- #
# Propagation helpers                                                          #
# --------------------------------------------------------------------------- #
def propagate_terms(terms: Iterable[str], get_ancestors: GetAncestors) -> set[str]:
    """Expand a set of GO terms to include all their ancestors (True Path Rule)."""
    out: set[str] = set()
    for t in terms:
        out.add(t)
        out.update(get_ancestors(t))
    return out


def remap_retired_ids(
    annotation_map: Mapping[str, set[str]],
    alt_id_map: Mapping[str, str],
    replaced_by_map: Mapping[str, str],
) -> dict[str, set[str]]:
    """Map retired GO ids onto their live successor, as the pipeline's input
    cleanup does: ``alt_id`` (merged) first, then ``replaced_by`` (obsoleted
    with an official successor). Anything else passes through unchanged.

    The evaluator must apply this to its GAF maps so scoring uses the same
    vocabulary training did: a t0 annotation the pipeline rescued onto its
    successor has to count towards that successor's IC and towards the
    protein's t0 knowledge, or the protein can leak into the no-knowledge
    cohort.
    """
    return {
        protein: {alt_id_map.get(t) or replaced_by_map.get(t) or t for t in terms}
        for protein, terms in annotation_map.items()
    }


def remap_retired_scores(
    domain_go_scores: Mapping[str, Mapping[str, float]],
    alt_id_map: Mapping[str, str],
    replaced_by_map: Mapping[str, str],
    known_terms: Container[str],
) -> dict[str, dict[str, float]]:
    """Put an association table on the scoring vocabulary before transfer.

    A run trained without the hierarchy skips the pipeline's input cleanup, so
    its table can still name retired GO ids. Each is mapped as
    :func:`remap_retired_ids` maps the GAFs; ids the ontology still does not
    know are dropped. Without this a prediction on a merged id was never
    propagated or scored, yet still took part in the p-score's per-protein
    min-max scaling — while CAFA-evaluator scores it under the live id. Two
    associations of one domain that land on the same term keep the higher
    score, as :func:`load_domain_go_scores` does for duplicate rows.
    """
    out: dict[str, dict[str, float]] = {}
    for domain, terms in domain_go_scores.items():
        mapped: dict[str, float] = {}
        for term, score in terms.items():
            live = alt_id_map.get(term) or replaced_by_map.get(term) or term
            if live in known_terms and score > mapped.get(live, float("-inf")):
                mapped[live] = score
        if mapped:
            out[domain] = mapped
    return out


def build_nk_benchmark_by_aspect(
    t0_known_map: Mapping[str, set[str]],
    t1_exp_map: Mapping[str, set[str]],
    term_aspect: Mapping[str, str],
    get_ancestors: GetAncestors,
    predictable_proteins: set[str] | None = None,
) -> dict[str, dict[str, set[str]]]:
    """CAFA **no-knowledge** benchmark, split by GO aspect.

    Returns ``{aspect: {protein: true_terms}}``. For a given aspect a protein is a
    benchmark ("no-knowledge") target only if it had **no annotation known at t0
    in that aspect** but gained experimental annotation by t1 — so every scored
    term is a genuine prediction, never available to training. Its truth set is
    then the **full** propagated t1 experimental terms in that aspect (aspect
    roots excluded), which is the correct scoring reference: a method must not be
    penalised for correctly predicting a term the protein really has. (An earlier
    delta-only design, ``t1 minus t0``, wrongly scored correct predictions of
    already-known terms as misinformation.)

    ``t0_known_map`` must be the annotations available to *training* — i.e. under
    the **same evidence filter the pipeline trained on** (``manual``: no IEA,
    ND or high-throughput codes), not experimental-only. Gating on a narrower
    set than training would leak: a protein with a computational (e.g.
    ISS/IBA) t0 label the model already saw could re-enter the held-out set
    and have that label's later experimental confirmation scored as a fresh
    prediction. ``t1_exp_map`` holds t1
    **experimental** annotations (the gold standard). ``predictable_proteins``
    (if given) keeps only proteins with at least one domain.
    """
    aspects = ("BP", "MF", "CC")
    benchmark: dict[str, dict[str, set[str]]] = {a: {} for a in aspects}
    for protein, t1_terms in t1_exp_map.items():
        if predictable_proteins is not None and protein not in predictable_proteins:
            continue
        t1_closed = propagate_terms(t1_terms, get_ancestors)
        t0_closed = propagate_terms(t0_known_map.get(protein, set()), get_ancestors)
        t0_aspects = {term_aspect.get(t) for t in t0_closed}
        for aspect in aspects:
            if aspect in t0_aspects:
                # Already had experimental knowledge here at t0 — not no-knowledge.
                continue
            targets = {
                t for t in t1_closed if term_aspect.get(t) == aspect
            } - ASPECT_ROOTS
            if targets:
                benchmark[aspect][protein] = targets
    return benchmark


# --------------------------------------------------------------------------- #
# Information content                                                          #
# --------------------------------------------------------------------------- #
def information_content(
    annotation_map: Mapping[str, set[str]], get_ancestors: GetAncestors
) -> dict[str, float]:
    """Marginal information content ``IC(t) = -log2(P(t))`` from training frequencies.

    ``P(t)`` is the fraction of annotated proteins carrying term ``t`` after
    propagating each protein's annotations to its ancestor closure. Terms never
    seen get IC 0 (they carry no information for weighting). The estimate is over
    the set of annotated proteins in ``annotation_map``.

    The counting convention is the project-wide one in
    :func:`src.information_content.information_content` (also behind the
    pipeline's ``ic`` column and ``--min-ic`` floor); this wrapper adds the
    propagation the benchmark's unpropagated maps need, streamed one closure
    at a time so the full propagated map is never materialised.
    """
    return shared_information_content_from_term_sets(
        propagate_terms(terms, get_ancestors) for terms in annotation_map.values()
    )


# --------------------------------------------------------------------------- #
# Prediction transfer                                                          #
# --------------------------------------------------------------------------- #
def transfer_predictions(
    protein_domains: Mapping[str, Iterable[str]],
    domain_go_scores: Mapping[str, Mapping[str, float]],
    get_ancestors: GetAncestors,
) -> dict[str, dict[str, float]]:
    """Transfer domain->GO associations to proteins, max-propagated up the DAG.

    A protein's predicted GO terms are the union over its domains of that
    domain's associated terms; the score for a (protein, term) is the **max**
    association score across contributing domains. Each predicted term is then
    propagated to its ancestors, an ancestor taking the max score of any
    descendant that implies it (standard CAFA score propagation). Aspect roots
    are dropped.
    """
    predictions: dict[str, dict[str, float]] = {}
    for protein, domains in protein_domains.items():
        scores: dict[str, float] = {}
        for domain in domains:
            for go, s in domain_go_scores.get(domain, {}).items():
                # propagate the raw term and its ancestors with the same score,
                # keeping the max seen for each term.
                for term in (go, *get_ancestors(go)):
                    if term in ASPECT_ROOTS:
                        continue
                    if s > scores.get(term, float("-inf")):
                        scores[term] = s
        if scores:
            predictions[protein] = scores
    return predictions


def propagate_domain_profile(
    scores: Mapping[str, float], get_ancestors: GetAncestors
) -> dict[str, float]:
    """One domain's associations propagated up the DAG: ``{term: max score}``.

    The paper's output-propagation rule — an ancestor is scored by the best of
    the domain's significant descendants, never by their number. Aspect roots
    are dropped.
    """
    profile: dict[str, float] = {}
    for go, s in scores.items():
        for term in (go, *get_ancestors(go)):
            if term in ASPECT_ROOTS:
                continue
            if s > profile.get(term, float("-inf")):
                profile[term] = s
    return profile


def transfer_predictions_pscore(
    protein_domains: Mapping[str, Iterable[str]],
    domain_go_scores: Mapping[str, Mapping[str, float]],
    get_ancestors: GetAncestors,
) -> dict[str, dict[str, float]]:
    """Transfer via the original dcGO Predictor **p-score** (Fang & Gough 2013).

    Each of the protein's domains contributes **one** score per term — the term's
    score in that domain's propagated profile
    (:func:`propagate_domain_profile`: an ancestor takes the max over the
    domain's significant descendants). Those are **summed across the protein's
    domains** (additive evidence), then each protein's scores are **min-max
    normalised to [0, 1]** — a per-protein calibration so the threshold sweep
    ranks each protein's own predictions relative to each other. Aspect roots
    are dropped.

    The score the paper sums is the h-score, a z-score, which decides three
    edge cases:

    * **Only finite, positive contributions are summed.** A z-score of zero or
      below says the domain's carriers hold the term no more often than
      chance, which is no evidence for the term: adding it would lower another
      domain's evidence (negative) or predict the term on nothing (zero). NaN
      and infinity cannot be summed at all. A term left with no positive
      contribution is not predicted. At any usual FDR threshold a
      significant association cannot carry such a score — the one-sided test
      passes only when the observed overlap exceeds the expected one, in the
      overall and the relative table alike — so this guards a damaged table
      rather than a normal one.
    * **Equal sums normalise to all-1** — a protein with one term, or whose
      terms are all supported equally, has no weakest term to place at 0, and
      0 would put its only predictions below the lowest cutoff ``F_max`` reads
      (:data:`CAFA_MIN_TAU`). Sums within :data:`EQUAL_SUMS_RTOL` of each
      other count as equal.
    * Otherwise the protein's weakest term scales to exactly 0 and its
      strongest to 1.

    Before 2026-10-15 every association of a domain added its score to every
    ancestor, so a domain with ``k`` significant descendants of ``T`` added
    ``k`` scores to ``T`` and general terms were inflated. A domain listed twice
    in an architecture (a repeat) still counts twice, as it did.
    """
    profiles: dict[str, dict[str, float]] = {}
    predictions: dict[str, dict[str, float]] = {}
    for protein, domains in protein_domains.items():
        sums: dict[str, float] = defaultdict(float)
        for domain in domains:
            if domain not in profiles:
                # Non-finite scores leave before the max is taken: an infinity
                # would win an ancestor's max and then be discarded, taking the
                # domain's finite descendants of that ancestor with it.
                profiles[domain] = propagate_domain_profile(
                    {
                        term: s
                        for term, s in domain_go_scores.get(domain, {}).items()
                        if math.isfinite(s)
                    },
                    get_ancestors,
                )
            for term, s in profiles[domain].items():
                if s > 0:
                    sums[term] += s
        if not sums:
            continue
        lo, hi = min(sums.values()), max(sums.values())
        span = hi - lo
        # min-max to [0, 1]; equal sums map to 1.0 (see the docstring).
        constant = span <= EQUAL_SUMS_RTOL * hi
        predictions[protein] = {
            t: (1.0 if constant else (v - lo) / span) for t, v in sums.items()
        }
    return predictions


def naive_predictions(
    eval_proteins: Iterable[str],
    term_frequency: Mapping[str, float],
) -> dict[str, dict[str, float]]:
    """CAFA ``Naive`` baseline: predict every term for every protein at its freq.

    ``term_frequency`` maps a GO term to its propagated training frequency in
    [0, 1]; every evaluation protein gets the identical prediction vector. F_max
    of this baseline is the floor any real method must clear.
    """
    base = {t: f for t, f in term_frequency.items() if t not in ASPECT_ROOTS}
    return {p: dict(base) for p in eval_proteins}


def restrict_to_covered_proteins(
    predictions: PredScores, reference: PredScores, min_score: float = CAFA_MIN_TAU
) -> dict[str, dict[str, float]]:
    """Keep ``predictions`` only for proteins ``reference`` can predict a term for.

    The naive baseline predicts for every protein; a domain-based method only
    for proteins with a scored domain. Because CAFA averages precision over the
    predicted proteins but recall over the whole cohort, the two are not scored
    on the same footing. Scoring naive on the method's *covered* proteins —
    same truth, same cohort, the uncovered proteins staying as misses for both
    — gives the fair comparison; report it beside the full-coverage naive.

    "Can predict" means a score ``>= min_score``, the lowest cutoff F_max is
    read at (:data:`CAFA_MIN_TAU`): a protein whose only reference scores
    sit below it (the p-score's min-max scaling puts each protein's weakest
    term at exactly 0) is never covered by the method's sweep, so naive is
    not scored on it either.
    """
    return {
        p: dict(terms)
        for p, terms in predictions.items()
        if any(s >= min_score for s in reference.get(p, {}).values())
    }


def shuffle_domain_go(
    domain_go_scores: Mapping[str, Mapping[str, float]],
    seed: int = 0,
) -> dict[str, dict[str, float]]:
    """Random-domain null: permute which GO-set each domain owns.

    Each domain is reassigned another domain's entire (term -> score) association
    set by a seeded permutation of the domain labels. Run once this is an
    anecdote; :func:`permutation_null_seeds` turns it into a distribution.

    **What is exchangeable, exactly.** The null hypothesis is *"a domain's
    identity carries no information about which functions its carrier proteins
    have"*. Permuting the labels of the domain -> GO map, and nothing else, is the
    randomisation that hypothesis licenses. Note what it preserves and what it
    destroys, because both matter for how hard the null is to beat:

    * **Preserved.** Every protein keeps its real architecture. The multiset of
      GO-sets is unchanged, so the marginal frequency of each GO term across the
      association table is exactly preserved — a permuted table still predicts
      ``protein binding`` about as often as the real one. The null is therefore
      *base-rate preserving*, which is why it scores in the same range as the
      naive baseline at IC >= 0 rather than at zero. The number of domains that
      make any prediction, and the size distribution of their term sets, are also
      preserved.
    * **Destroyed.** The pairing between a domain and its terms, and with it the
      correlation between a domain's *prevalence* and the *size/specificity* of
      its term set: a rare domain can inherit a promiscuous domain's 400-term
      set.

    **What this null does NOT test, stated plainly.** It permutes the *surviving,
    FDR-significant* association table, so it inherits the real pipeline's
    decisions about which domains are predictive at all and how many terms each
    gets. It is a null for the **transfer step**, not for the whole method: it
    cannot say whether the Fisher + BH stage itself is calibrated. The stronger
    null — permute the protein -> GO labels and re-run inference end to end — is
    still open (see VALIDATION_PLAN §2 "Baselines"), and would be a much harder
    null to beat because a permuted training set would yield far fewer
    significant associations rather than the same number of scrambled ones.
    """
    import numpy as np

    domains = list(domain_go_scores.keys())
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(domains))
    return {
        domains[i]: dict(domain_go_scores[domains[perm[i]]])
        for i in range(len(domains))
    }


def permutation_null_seeds(base_seed: int, n_permutations: int) -> list[int]:
    """The seeds of a permutation null, so it is reproducible and auditable.

    Seed ``i`` is ``base_seed + i``, which means permutation 0 is exactly the
    single shuffle the harness used to report — the old result is now the first
    draw of a distribution rather than the whole story.
    """
    if n_permutations < 1:
        raise ValueError(f"n_permutations must be >= 1, got {n_permutations}")
    return [base_seed + i for i in range(n_permutations)]


# --------------------------------------------------------------------------- #
# CAFA protein-centric metrics                                                 #
# --------------------------------------------------------------------------- #
def precision_recall_at_threshold(
    pred_scores: PredScores, true_sets: TrueSets, tau: float
) -> tuple[float, float, int]:
    """Average precision/recall at score threshold ``tau`` (CAFA convention).

    Precision is averaged only over proteins with at least one prediction at or
    above ``tau`` (count ``m``); recall is averaged over **all** benchmark
    proteins in ``true_sets``. Returns ``(precision, recall, m)``.
    """
    n_eval = len(true_sets)
    if n_eval == 0:
        return 0.0, 0.0, 0
    prec_sum = 0.0
    rec_sum = 0.0
    m = 0
    for protein, true_terms in true_sets.items():
        if not true_terms:
            continue
        predicted = {t for t, s in pred_scores.get(protein, {}).items() if s >= tau}
        if predicted:
            m += 1
            tp = len(predicted & true_terms)
            prec_sum += tp / len(predicted)
            rec_sum += tp / len(true_terms)
        # proteins with no prediction contribute 0 recall (and are excluded from
        # the precision average, per CAFA).
    precision = prec_sum / m if m else 0.0
    recall = rec_sum / n_eval
    return precision, recall, m


def _candidate_thresholds(
    pred_scores: PredScores, n_points: int = 51, n_grid: int = 101
) -> list[float]:
    """Threshold sweep: score quantiles, an even value grid, and a predict-nothing endpoint.

    Two samplings, because each misses what the other catches. Quantiles of the
    observed scores put cutoffs where the predictions are dense: for skewed
    scores like ``-log10(p)`` a value grid alone wastes points in the empty high
    range and can miss the cutoff that separates a useful term from a slightly
    lower false one. But quantiles alone leave the sparse upper tail unsampled,
    and that is where a ranking's best cutoff can sit: the naive baseline gives
    every protein the same term frequencies, nearly all close to zero, so the
    quantiles had no cutoff between ~0.03 and the single top term and its F_max
    was read off the wrong operating point (BP at IC >= 0: 0.093 instead of
    0.246). ``n_grid`` evenly spaced values over ``[min, max]`` — CAFA's 0.01
    step when scores span [0, 1] — keep the whole range resolved.

    A sentinel strictly above the maximum is always appended so ``S_min`` (and
    ``F_max``) can evaluate "predict nothing" when every prediction is a high
    false positive.
    """
    all_scores = [s for terms in pred_scores.values() for s in terms.values()]
    if not all_scores:
        return [0.0]
    hi = max(all_scores)
    sentinel = hi + (abs(hi) if hi != 0 else 1.0)  # strictly above max => empty set
    uniq = sorted(set(all_scores))
    if len(uniq) <= n_points:
        return uniq + [sentinel]
    # Quantile sample of the observed scores: each cutoff is a real score, placed
    # where the mass is. Keeps the sweep cheap while tracking the distribution.
    xs = sorted(all_scores)
    step = (len(xs) - 1) / (n_points - 1)
    sampled = {xs[round(i * step)] for i in range(n_points)}
    lo = xs[0]
    grid = {lo + (hi - lo) * i / (n_grid - 1) for i in range(n_grid)}
    return sorted(sampled | grid) + [sentinel]


def pr_curve(
    pred_scores: PredScores,
    true_sets: TrueSets,
    thresholds: Iterable[float] | None = None,
) -> list[tuple[float, float, float, float]]:
    """(threshold, precision, recall, coverage) points across the score sweep.

    ``coverage`` is the fraction of the cohort with a prediction at the cutoff.
    """
    taus = (
        list(thresholds)
        if thresholds is not None
        else _candidate_thresholds(pred_scores)
    )
    n_eval = len(true_sets)
    curve = []
    for tau in taus:
        p, r, m = precision_recall_at_threshold(pred_scores, true_sets, tau)
        curve.append((tau, p, r, m / n_eval if n_eval else 0.0))
    return curve


def f_max(
    pred_scores: PredScores,
    true_sets: TrueSets,
    thresholds: Iterable[float] | None = None,
    min_tau: float = CAFA_MIN_TAU,
) -> tuple[float, float]:
    """CAFA ``F_max``: the best harmonic mean of precision/recall over the sweep.

    Only cutoffs ``tau >= min_tau`` are read (:data:`CAFA_MIN_TAU` by default —
    CAFA-evaluator's grid starts at its step and cannot reach below; the
    p-score's min-max scaling gives every protein's weakest term exactly 0, so
    "predict every transferred term" is an operating point our sweep sees and
    CAFA's does not). ``min_tau=0.0`` restores the pre-2026-10-15 reading over
    the whole sweep. Returns ``(f_max, tau_star)``.
    """
    best_f = 0.0
    best_tau = 0.0
    for tau, p, r, _cov in pr_curve(pred_scores, true_sets, thresholds):
        if tau < min_tau:
            continue
        if p + r > 0:
            f = 2 * p * r / (p + r)
            if f > best_f:
                best_f, best_tau = f, tau
    return best_f, best_tau


def s_min(
    pred_scores: PredScores,
    true_sets: TrueSets,
    ic: Mapping[str, float],
    thresholds: Iterable[float] | None = None,
) -> tuple[float, float]:
    """CAFA ``S_min``: minimum semantic distance ``sqrt(ru^2 + mi^2)`` over the sweep.

    ``ru`` (remaining uncertainty) sums the IC of missed true terms; ``mi``
    (misinformation) sums the IC of predicted-but-wrong terms; both averaged over
    all benchmark proteins. Returns ``(s_min, tau_star)``. Lower is better.
    """
    n_eval = len(true_sets)
    if n_eval == 0:
        return 0.0, 0.0
    taus = (
        list(thresholds)
        if thresholds is not None
        else _candidate_thresholds(pred_scores)
    )
    best_s = float("inf")
    best_tau = 0.0
    for tau in taus:
        ru_sum = 0.0
        mi_sum = 0.0
        for protein, true_terms in true_sets.items():
            predicted = {t for t, s in pred_scores.get(protein, {}).items() if s >= tau}
            for t in true_terms - predicted:
                ru_sum += ic.get(t, 0.0)
            for t in predicted - true_terms:
                mi_sum += ic.get(t, 0.0)
        ru = ru_sum / n_eval
        mi = mi_sum / n_eval
        s = math.sqrt(ru * ru + mi * mi)
        if s < best_s:
            best_s, best_tau = s, tau
    return best_s, best_tau


def auprc(curve: Sequence[tuple[float, ...]], anchor_origin: bool = False) -> float:
    """Area under the precision-recall curve via trapezoidal integration.

    ``curve`` is a list of ``(threshold, precision, recall, coverage)`` points
    (:func:`pr_curve`). Points are sorted by increasing recall and integrated;
    precision is treated as a function of recall. Nothing is extrapolated
    towards recall 1.

    By default the zero-coverage points are dropped first, as CAFA-evaluator
    drops zero-coverage rows: the sweep's predict-nothing sentinel
    (:func:`_candidate_thresholds`) is a point of its own at recall 0,
    precision 0, and with it kept (``anchor_origin=True``, the pre-2026-10-15
    behaviour) the area runs to the origin — a triangle of ``r_top * p_top / 2``
    below the strictest real cutoff, worth up to 0.13 for the naive baseline in
    §4 (``check_metric_conventions.py`` measures it).
    """
    pts = sorted((r, p) for _t, p, r, cov in curve if anchor_origin or cov > 0)
    # collapse duplicate recall values to their max precision (upper envelope)
    dedup: dict[float, float] = {}
    for r, p in pts:
        if r not in dedup or p > dedup[r]:
            dedup[r] = p
    xs = sorted(dedup)
    if len(xs) < 2:
        return 0.0
    area = 0.0
    for i in range(1, len(xs)):
        r0, r1 = xs[i - 1], xs[i]
        p0, p1 = dedup[r0], dedup[r1]
        area += (r1 - r0) * (p0 + p1) / 2.0
    return area


def restrict_to_aspect(
    mapping: Mapping[str, Mapping[str, float] | set[str]],
    aspect: str,
    term_aspect: Mapping[str, str],
) -> dict:
    """Restrict a predictions or true-set mapping to terms of one aspect (BP/MF/CC)."""
    out: dict = {}
    for protein, terms in mapping.items():
        if isinstance(terms, dict):
            kept = {t: s for t, s in terms.items() if term_aspect.get(t) == aspect}
        else:
            kept = {t for t in terms if term_aspect.get(t) == aspect}
        if kept:
            out[protein] = kept
    return out


def filter_by_ic(
    mapping: Mapping[str, Mapping[str, float] | set[str]],
    ic: Mapping[str, float],
    min_ic: float,
) -> dict:
    """Drop terms whose information content is below ``min_ic`` (bits).

    Applied identically to truth and to every method's predictions, this removes
    near-universal, low-information terms (e.g. GO:0005515 "protein binding",
    which covers ~85% of human experimental MF annotations) so the evaluation
    rewards *informative* predictions rather than base-rate recovery. Proteins
    left with no terms are dropped. ``min_ic <= 0`` is a no-op (returns a copy).
    """
    out: dict = {}
    for protein, terms in mapping.items():
        if isinstance(terms, dict):
            kept = {t: s for t, s in terms.items() if ic.get(t, 0.0) >= min_ic}
        else:
            kept = {t for t in terms if ic.get(t, 0.0) >= min_ic}
        if kept:
            out[protein] = kept
    return out


def evaluate_aspect(
    pred_scores: PredScores,
    true_sets: TrueSets,
    ic: Mapping[str, float],
    min_tau: float = CAFA_MIN_TAU,
    anchor_origin: bool = False,
) -> dict[str, float]:
    """All three metrics for one already-aspect-restricted (pred, true) pair.

    ``min_tau`` and ``anchor_origin`` are the CAFA-evaluator conventions of
    :func:`f_max` and :func:`auprc`; ``S_min`` reads the whole sweep either way.
    """
    fmax, fmax_tau = f_max(pred_scores, true_sets, None, min_tau=min_tau)
    smin, smin_tau = s_min(pred_scores, true_sets, ic, None)
    curve = pr_curve(pred_scores, true_sets, None)
    return {
        "n_eval_proteins": len(true_sets),
        "f_max": fmax,
        "f_max_tau": fmax_tau,
        "s_min": smin,
        "s_min_tau": smin_tau,
        "auprc": auprc(curve, anchor_origin=anchor_origin),
    }


# --------------------------------------------------------------------------- #
# I/O + orchestration                                                          #
# --------------------------------------------------------------------------- #
def reproduces_legacy_h_score(
    p_values: Iterable[float], h_scores: Iterable[float]
) -> bool:
    """Whether an h-score column is the old 1-100 score of its own p-values.

    Before the h-score became the hypergeometric z-score the pipeline wrote
    ``min(100, max(1, -10 * log10(p)))`` in the same column. That value is a
    function of the row's ``p_value``, so a table in which most rows reproduce
    it is on the old scale; a z-score reproduces it only by coincidence
    (measured: every row of a run made before the change, no row of a run
    made after). The tolerance covers the two-decimal score and the
    six-significant-figure p-value the pipeline prints.
    """
    import numpy as np

    p = np.asarray(p_values, dtype=float)
    h = np.asarray(h_scores, dtype=float)
    usable = np.isfinite(p) & np.isfinite(h)
    if not usable.any():
        return False
    legacy = np.clip(-10.0 * np.log10(np.maximum(p[usable], 1e-320)), 1.0, 100.0)
    return float(np.mean(np.abs(h[usable] - legacy) <= 0.006)) > 0.5


class LegacyHScoreError(ValueError):
    """A predictions file whose h-score is not the hypergeometric z-score.

    The message states the fact and its evidence only. What to do instead is
    a matter of the caller's own options, so each caller adds it:
    :func:`main` here names ``--score-column``, ``ablation.load_rung_scores``
    names ``--score q``.
    """


def recorded_h_score(predictions_file: Path) -> str | None:
    """The h-score scale the run that wrote a predictions file recorded.

    ``analysis.h_score`` of the manifest that vouches for the file
    (``src.run_manifest.manifest_for_output``: completed, and listing the
    file by name and SHA-256). ``None`` when no manifest does, or when the
    one that does predates the field.
    """
    manifest = manifest_for_output(predictions_file)
    if manifest is None:
        return None
    return (manifest.get("analysis") or {}).get("h_score")


def legacy_h_score_evidence(
    frame: pd.DataFrame, score_column: str, path: Path
) -> str | None:
    """Why a file's h-score column is on the old 1-100 scale, or ``None``.

    Summing 1-100 scores as if they were z-scores would be silent and wrong
    (the old score saturated: over a third of significant associations sat at
    exactly 100). A run made since 2026-11-30 records its scale in its
    manifest (:func:`recorded_h_score`), and that record is taken as it is.
    This function is for a file with no such record: the scale is read off
    the data, by three checks in turn. The first two test p-values against
    the old formula and are sure; the third is a guess:

    * A table with a ``p_value`` column is tested directly
      (:func:`reproduces_legacy_h_score`), and that test decides.
    * The propagated file has no ``p_value``. The significant table its run
      wrote beside it is tested instead, and decides — provided it is that
      run's: every score in the propagated file is then one of the table's.
    * Failing both (no table beside it, or another run's), scores that all
      lie in [1, 100] with the largest at exactly 100 are taken for the old
      score's ceiling. This last check can be wrong either way — an old-scale
      run with no association at p <= 1e-10 passes it, a z-score run whose
      strongest association is exactly 100.00 fails it — which is why it
      comes last.
    """
    import numpy as np
    import pandas as pd

    formula = LEGACY_H_SCORE_FORMULA
    if "p_value" in frame.columns:
        if reproduces_legacy_h_score(frame["p_value"], frame[score_column]):
            return f"{score_column} reproduces {formula}"
        return None
    scores = frame[score_column].to_numpy(dtype=float)
    scores = scores[np.isfinite(scores)]
    name = path.name.replace("_annotations_propagated", "_associations_significant")
    sibling = path.with_name(name)
    if name != path.name and sibling.exists():
        beside = pd.read_csv(
            sibling, sep="\t", usecols=lambda c: c in {"p_value", "hyper_score"}
        )
        if {"p_value", "hyper_score"} <= set(beside.columns) and (
            np.isin(scores, beside["hyper_score"].to_numpy(dtype=float)).all()
        ):
            if reproduces_legacy_h_score(beside["p_value"], beside["hyper_score"]):
                return (
                    f"hyper_score in {sibling.name}, written by the same run, "
                    f"reproduces {formula}"
                )
            return None
    if scores.size and scores.min() >= 1.0 and scores.max() == 100.0:
        return f"every {score_column} lies in [1, 100] and the largest is exactly 100"
    return None


def load_domain_go_scores(
    predictions_file: str | Path,
    score_column: str | None = None,
    neg_log10: bool | None = None,
) -> dict[str, dict[str, float]]:
    """Load a dcGO associations TSV into ``{domain: {go_term: score}}``.

    By default the score is the **h-score** — the hypergeometric z-score the
    paper's transfer sums — read verbatim from whichever of
    :data:`H_SCORE_COLUMNS` the file carries: ``hyper_score`` in the
    significant table, ``association_score`` in the propagated file. Name a
    ``score_column`` to rank on something else; a probability column
    (:data:`PROBABILITY_COLUMNS`) becomes ``-log10`` so that higher = more
    confident, any other column is used as it is, and ``neg_log10`` overrides
    that choice either way.

    Three things are checked on the way in:

    * A file whose h-score is not the hypergeometric z-score is refused with
      a :class:`LegacyHScoreError` (a ``ValueError``). The run's manifest
      decides when it records the scale (:func:`recorded_h_score`: it vouches
      for the file by SHA-256). For a file without that record — no manifest
      beside it, another run's, or one from before the field — the old 1-100
      scale is recognised from the data (:func:`legacy_h_score_evidence`).
    * Rows with a missing or non-finite score are dropped and counted in a
      warning — the pipeline writes NaN for a table it could not score, and a
      NaN can be neither ranked nor summed.
    * Non-positive h-scores are kept but counted in a warning: the p-score
      transfer does not sum them (:func:`transfer_predictions_pscore`).

    Duplicate (domain, term) rows keep the higher score.
    """
    import numpy as np
    import pandas as pd
    from loguru import logger

    path = Path(predictions_file)
    df = pd.read_csv(path, sep="\t")
    if score_column is None:
        carried = [c for c in H_SCORE_COLUMNS if c in df.columns]
        if len(carried) != 1:
            raise ValueError(
                f"{path}: expected exactly one h-score column "
                f"({' or '.join(H_SCORE_COLUMNS)}), found {carried or 'none'}"
            )
        score_column = carried[0]
    required = {"domain", "go_term", score_column}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    if neg_log10 is None:
        neg_log10 = score_column in PROBABILITY_COLUMNS
    is_h_score = score_column in H_SCORE_COLUMNS and not neg_log10
    if is_h_score:
        recorded = recorded_h_score(path)
        if recorded not in (None, H_SCORE_HYPERGEOMETRIC_Z):
            raise LegacyHScoreError(
                f"{path}: its run manifest records the h-score as {recorded!r}, "
                f"not the hypergeometric z-score ({H_SCORE_HYPERGEOMETRIC_Z!r})."
            )
        evidence = (
            legacy_h_score_evidence(df, score_column, path)
            if recorded is None
            else None
        )
        if evidence:
            raise LegacyHScoreError(
                f"{path}: the h-score is on the old 1-100 scale, not the "
                f"hypergeometric z-score ({evidence})."
            )
    # A NaN key breaks lookups (NaN != NaN).
    df = df.dropna(subset=["domain", "go_term"])
    raw = df[score_column].to_numpy(dtype=float)
    finite = np.isfinite(raw)
    if not finite.all():
        logger.warning(
            f"{path.name}: {int((~finite).sum()):,} rows with a missing or "
            f"non-finite {score_column} dropped"
        )
    if is_h_score and (raw[finite] <= 0).any():
        logger.warning(
            f"{path.name}: {int((raw[finite] <= 0).sum()):,} rows carry a "
            f"non-positive {score_column}; the p-score transfer does not sum them"
        )
    out: dict[str, dict[str, float]] = defaultdict(dict)
    for domain, go, value in zip(
        df["domain"][finite], df["go_term"][finite], raw[finite].tolist()
    ):
        # -log10 with a floor so underflowed p == 0.0 doesn't become +inf.
        score = -math.log10(max(value, 1e-320)) if neg_log10 else value
        prev = out[domain].get(go)
        if prev is None or score > prev:
            out[domain][go] = score
    return dict(out)


def _load_resampling():  # pragma: no cover - import plumbing
    """Import the sibling ``validation/resampling.py`` (validation/ is not a package)."""
    import importlib.util
    import sys
    from pathlib import Path

    if "resampling" in sys.modules:
        return sys.modules["resampling"]
    path = Path(__file__).resolve().parent / "resampling.py"
    spec = importlib.util.spec_from_file_location("resampling", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["resampling"] = module
    spec.loader.exec_module(module)
    return module


#: Run-manifest input roles an evaluator reads too, and how to name them.
TRAINING_INPUT_LABELS = {"domain_annotations": "protein2ipr", "gaf": "GAF"}


def training_input_mismatches(
    manifest_path: Path, evaluator_sha256: Mapping[str, str]
) -> list[str]:
    """Training inputs a run manifest records with other bytes than the evaluator's.

    ``evaluator_sha256`` maps a manifest input role to the SHA-256 of the file
    the evaluator reads for it:

    * ``domain_annotations`` (``--interpro``) — the transfer step must read the
      architectures training learned from: a different file is a different
      domain vocabulary (supra-domain ids are built from it) and, for a
      temporal benchmark, a different date.
    * ``gaf`` (``--t0-gaf``) — the cohort, IC and naive baseline must come from
      the snapshot training saw. A run trained on a later GAF has seen the
      held-out labels.

    A role the manifest does not record is not checked. The digest is of the
    file's bytes, so a re-compressed copy of identical rows also counts as
    different — pass the files the runs were made with.
    """
    data = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    recorded = {r.get("role"): r.get("sha256") for r in data.get("inputs", [])}
    return [
        f"run {TRAINING_INPUT_LABELS.get(role, role)} sha256={recorded[role]}, "
        f"evaluator {sha256}"
        for role, sha256 in evaluator_sha256.items()
        if recorded.get(role) is not None and recorded[role] != sha256
    ]


def build_term_aspect(processor) -> dict[str, str]:
    """Map each GO term to BP/MF/CC using the ontology namespace."""
    term_aspect: dict[str, str] = {}
    for term, data in processor.go_graph.nodes(data=True):
        aspect = NAMESPACE_TO_ASPECT.get(data.get("namespace", ""))
        if aspect:
            term_aspect[term] = aspect
    return term_aspect


def main() -> int:
    import argparse
    import sys
    from pathlib import Path

    import pandas as pd
    from loguru import logger

    logger.remove()
    logger.add(sys.stderr, level="INFO")

    project_root = Path(__file__).resolve().parents[1]
    if str(project_root) not in sys.path:
        sys.path.insert(0, str(project_root))

    from src.domain_annotation_parser import (
        DOMAIN_KEYS,
        SUPRA_MODES,
        SUPRA_SOURCES,
        DomainAnnotationParser,
        effective_supra_source,
    )
    from src.goa_parser import EXPERIMENTAL_EVIDENCE, GOAParser, parse_goa_human
    from src.ontology_processor import OntologyProcessor
    from src.run_manifest import parameter_mismatches, sha256_file

    parser = argparse.ArgumentParser(
        description="Temporal held-out CAFA-style benchmark for dcGO (VALIDATION_PLAN §2)."
    )
    parser.add_argument(
        "--t0-gaf", type=Path, required=True, help="Early (training) GOA GAF"
    )
    parser.add_argument(
        "--t1-gaf", type=Path, required=True, help="Later (test) GOA GAF"
    )
    parser.add_argument(
        "--predictions",
        type=Path,
        required=True,
        help="dcGO associations TSV trained on t0",
    )
    parser.add_argument(
        "--interpro",
        type=Path,
        default=Path("data/interim/protein2ipr_human.dat.gz"),
        help="protein2ipr human subset (domain architectures) — must be the "
        "file the predictions were trained on",
    )
    parser.add_argument(
        "--domain-key",
        default="interpro",
        choices=list(DOMAIN_KEYS),
        help="Domain keying the predictions were trained with (run_dcgo_human.py "
        "--domain-key); the architectures are rebuilt here with it",
    )
    parser.add_argument(
        "--supra-mode",
        default="bag",
        choices=list(SUPRA_MODES),
        help="Supra-domain mode the predictions were trained with "
        "(run_dcgo_human.py --supra-mode); the architectures are rebuilt here "
        "with it",
    )
    parser.add_argument(
        "--supra-source",
        default="pfam",
        choices=list(SUPRA_SOURCES),
        help="Which InterPro entries formed the run's supra-domains "
        "(run_dcgo_human.py --supra-source): 'pfam' (default), only entries a "
        "Pfam signature matches on the protein, or 'all', as in runs made "
        "before the option existed. The architectures are rebuilt here with "
        "it. Does not apply under --domain-key ssf or pfam",
    )
    parser.add_argument(
        "--allow-input-mismatch",
        action="store_true",
        help="Score predictions whose run manifest records another protein2ipr "
        "or GAF than --interpro/--t0-gaf, with a warning instead of an error "
        "(another --domain-key, --supra-mode or --supra-source is still an "
        "error). "
        "For a deliberately wider training universe transferred onto the human "
        "subset (scratch_allspecies/13, 14)",
    )
    parser.add_argument(
        "--go-ontology",
        type=Path,
        default=Path("data/raw/go_ontology/go-basic.obo"),
    )
    parser.add_argument(
        "--score-column",
        default=None,
        help="Association score column. Default: the h-score the pipeline "
        "exports (hyper_score in the significant table, association_score in "
        "the propagated file), which is what the paper's p-score sums. "
        "p_value, adj_p_value and q_value are ranked as -log10; any other "
        "column is used verbatim",
    )
    score_transform = parser.add_mutually_exclusive_group()
    score_transform.add_argument(
        "--neg-log10",
        dest="neg_log10",
        action="store_true",
        default=None,
        help="Rank --score-column as -log10 (automatic for p_value, "
        "adj_p_value and q_value)",
    )
    score_transform.add_argument(
        "--raw-score",
        dest="neg_log10",
        action="store_false",
        default=None,
        help="Use --score-column verbatim (automatic for every other column)",
    )
    parser.add_argument(
        "--enable-supra-domains",
        action="store_true",
        default=True,
    )
    parser.add_argument(
        "--disable-supra-domains",
        dest="enable_supra_domains",
        action="store_false",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("validation"))
    parser.add_argument(
        "--seed", type=int, default=0, help="Base seed for the permutation null"
    )
    parser.add_argument(
        "--n-permutations",
        type=int,
        default=100,
        help="Seeded domain-label permutations forming the random-domain null "
        "(default: 100). Permutation 0 uses --seed, so the 'random_domain' row in "
        "the metrics table is the first draw of the reported distribution. The "
        "smallest attainable empirical p is 1/(n+1).",
    )
    parser.add_argument(
        "--transfer",
        choices=["max", "pscore"],
        default="pscore",
        help="Domain->protein transfer: 'pscore' (default; Fang & Gough: sum of "
        "scores, min-max normalised per protein — the calibrated choice) or 'max' "
        "(max score, propagated).",
    )
    parser.add_argument(
        "--min-ic",
        type=float,
        action="append",
        metavar="BITS",
        help="Information-content floor(s): exclude terms below this IC (bits) from "
        "scoring, for truth and all methods alike. Repeatable to sweep. Default: "
        "0 (no filter) plus 2 and 4.",
    )
    args = parser.parse_args()
    ic_floors = sorted(set(args.min_ic)) if args.min_ic else [0.0, 2.0, 4.0]

    for p in (
        args.t0_gaf,
        args.t1_gaf,
        args.predictions,
        args.interpro,
        args.go_ontology,
    ):
        if not p.exists():
            logger.error(f"Missing required input: {p}")
            return 1

    # Score through the architectures and t0 snapshot training read (see
    # training_input_mismatches). Predictions without a manifest are not checked.
    manifest = args.predictions.parent / "run_manifest_go.json"
    if manifest.exists():
        input_mismatches = training_input_mismatches(
            manifest,
            {
                "domain_annotations": sha256_file(args.interpro),
                "gaf": sha256_file(args.t0_gaf),
            },
        )
        # --allow-input-mismatch is for other input files only. How the run
        # keyed its domains and formed its supra-domains must be how the
        # architectures are rebuilt here, whatever universe it trained on.
        # With --disable-supra-domains none is rebuilt, so only the key counts.
        expected = {"domain_key": args.domain_key}
        if args.enable_supra_domains:
            expected["supra_mode"] = args.supra_mode
            expected["supra_source"] = effective_supra_source(
                args.domain_key, args.supra_source
            )
        setting_mismatches = parameter_mismatches(manifest, expected)
        log = logger.warning if args.allow_input_mismatch else logger.error
        for problem in input_mismatches:
            log(f"Settings mismatch — {manifest}: {problem}")
        for problem in setting_mismatches:
            logger.error(f"Settings mismatch — {manifest}: {problem}")
        if setting_mismatches or (input_mismatches and not args.allow_input_mismatch):
            return 1

    args.output_dir.mkdir(parents=True, exist_ok=True)

    logger.info("Loading GO ontology (for propagation + aspects)...")
    processor = OntologyProcessor(args.go_ontology)
    get_ancestors = processor.get_ancestors
    term_aspect = build_term_aspect(processor)

    logger.info(
        "Parsing t0 (training) GOA — manual evidence (no IEA, ND or "
        "high-throughput codes)..."
    )
    # Same evidence filter the pipeline trains on. Used for IC, the naive term
    # frequencies, AND the no-knowledge gate — gating on anything narrower than
    # training would leak already-seen labels into the held-out set.
    t0_map = parse_goa_human(args.t0_gaf, evidence_filter="manual")

    logger.info("Parsing t1 (test) GOA — experimental evidence only...")
    t1_parser = GOAParser(evidence_codes=EXPERIMENTAL_EVIDENCE, aspects={"P", "F", "C"})
    t1_exp_map = t1_parser.parse_gaf_file(args.t1_gaf)
    # Score on the vocabulary training used: retired ids (merged / obsoleted
    # with a successor) onto the live term, as the pipeline's input cleanup does.
    t0_map = remap_retired_ids(t0_map, processor.alt_id_map, processor.replaced_by_map)
    t1_exp_map = remap_retired_ids(
        t1_exp_map, processor.alt_id_map, processor.replaced_by_map
    )

    logger.info("Parsing domain architectures...")
    dom_parser = DomainAnnotationParser(
        max_supra_domain_length=3,
        min_domain_length=10,
        domain_key=args.domain_key,
        supra_mode=args.supra_mode,
        supra_source=args.supra_source,
    )
    architectures = dom_parser.parse_protein2ipr_file(args.interpro)
    protein_domains: dict[str, list[str]] = {}
    for protein, arch in architectures.items():
        domains = list(arch.single_domains)
        if args.enable_supra_domains:
            domains.extend(arch.supra_domains)
        if domains:
            protein_domains[protein] = domains

    logger.info("Building no-knowledge benchmark (per aspect, full t1-exp truth)...")
    benchmark = build_nk_benchmark_by_aspect(
        t0_map,
        t1_exp_map,
        term_aspect,
        get_ancestors,
        predictable_proteins=set(protein_domains),
    )
    eval_proteins = {p for aspect in benchmark.values() for p in aspect}
    for aspect, truths in benchmark.items():
        logger.info(f"  {aspect}: {len(truths):,} no-knowledge benchmark proteins")
    if not eval_proteins:
        logger.error(
            "Empty benchmark — the two snapshots may be too close together, or no "
            "no-knowledge protein has domains. Pick a wider t0/t1 gap."
        )
        return 1

    logger.info(
        f"Loading t0 domain->GO associations "
        f"(score: {args.score_column or 'h-score'})..."
    )
    try:
        domain_go_scores = load_domain_go_scores(
            args.predictions, args.score_column, neg_log10=args.neg_log10
        )
    except LegacyHScoreError as problem:
        logger.error(
            f"{problem} Re-run the pipeline to transfer on the h-score, or "
            "pass --score-column adj_p_value (q_value for a propagated file) "
            "to rank on -log10(q) instead."
        )
        return 1
    except ValueError as problem:
        logger.error(str(problem))
        return 1
    # A run trained without the hierarchy skips the pipeline's input cleanup and
    # can still name retired ids; put them on the scoring vocabulary (ids the
    # ontology does not know are dropped) before transfer, or they would be
    # silently lost after taking part in the p-score's per-protein scaling.
    n_raw = sum(len(t) for t in domain_go_scores.values())
    domain_go_scores = remap_retired_scores(
        domain_go_scores, processor.alt_id_map, processor.replaced_by_map, term_aspect
    )
    n_live = sum(len(t) for t in domain_go_scores.values())
    logger.info(
        f"  {n_raw:,} associations -> {n_live:,} on live GO ids "
        f"({n_raw - n_live:,} merged into a successor or dropped as unknown)"
    )

    logger.info("Computing information content from t0 (propagated frequencies)...")
    ic = information_content(t0_map, get_ancestors)

    # Term frequency (propagated) among t0-annotated proteins for the naive baseline.
    n_t0 = len(t0_map)
    freq_counts: dict[str, int] = defaultdict(int)
    for terms in t0_map.values():
        for t in propagate_terms(terms, get_ancestors):
            freq_counts[t] += 1
    term_freq = {t: c / n_t0 for t, c in freq_counts.items()} if n_t0 else {}

    logger.info(
        f"Transferring dcGO predictions to benchmark proteins ({args.transfer})..."
    )
    transfer = (
        transfer_predictions_pscore
        if args.transfer == "pscore"
        else transfer_predictions
    )
    eval_domains = {p: protein_domains[p] for p in eval_proteins}
    dcgo_pred = transfer(eval_domains, domain_go_scores, get_ancestors)
    naive_pred = naive_predictions(eval_proteins, term_freq)
    shuffled = shuffle_domain_go(domain_go_scores, seed=args.seed)
    shuffle_pred = transfer(eval_domains, shuffled, get_ancestors)

    methods = {"dcGO": dcgo_pred, "naive": naive_pred, "random_domain": shuffle_pred}

    logger.info(f"Scoring at IC floors (bits): {ic_floors}")
    rows = []
    for aspect in ("BP", "MF", "CC"):
        if not benchmark[aspect]:
            logger.warning(f"No benchmark proteins for aspect {aspect}; skipping.")
            continue
        # Pre-restrict predictions to this aspect once, then filter per IC floor.
        aspect_preds = {
            method: restrict_to_aspect(preds, aspect, term_aspect)
            for method, preds in methods.items()
        }
        for min_ic in ic_floors:
            true_a = filter_by_ic(benchmark[aspect], ic, min_ic)
            if not true_a:
                continue
            cell_preds = {
                method: filter_by_ic(pred_a, ic, min_ic)
                for method, pred_a in aspect_preds.items()
            }
            # The fair naive comparison: same truth and cohort, naive scored
            # only where dcGO has a prediction in this cell.
            cell_preds["naive_covered"] = restrict_to_covered_proteins(
                cell_preds["naive"], cell_preds["dcGO"]
            )
            for method, pred_f in cell_preds.items():
                metrics = evaluate_aspect(pred_f, true_a, ic)
                metrics.update({"aspect": aspect, "method": method, "min_ic": min_ic})
                rows.append(metrics)
                logger.info(
                    f"  [{aspect} IC≥{min_ic:g}] {method:14s} "
                    f"F_max={metrics['f_max']:.3f} S_min={metrics['s_min']:.3f} "
                    f"AUPRC={metrics['auprc']:.3f} (n={metrics['n_eval_proteins']})"
                )

    result_df = pd.DataFrame(rows)[
        [
            "aspect",
            "min_ic",
            "method",
            "n_eval_proteins",
            "f_max",
            "f_max_tau",
            "s_min",
            "s_min_tau",
            "auprc",
        ]
    ]
    out_file = args.output_dir / "temporal_benchmark_metrics.tsv"
    result_df.to_csv(out_file, sep="\t", index=False)
    logger.info(f"✓ Saved metrics: {out_file}")

    # ---------------------------------------------------------------------- #
    # Permutation null. One shuffle is an anecdote; this repeats it under N
    # seeds and reports the distribution, a percentile interval and an
    # empirical p-value for the observed dcGO statistic against it.
    # ---------------------------------------------------------------------- #
    if args.n_permutations > 1:
        rs = _load_resampling()
        seeds = permutation_null_seeds(args.seed, args.n_permutations)
        logger.info(
            f"Permutation null: {len(seeds)} seeded domain-label permutations..."
        )
        null_samples: dict[tuple[str, float, str], list[float]] = defaultdict(list)
        for n_done, s in enumerate(seeds, start=1):
            perm_pred = transfer(
                eval_domains, shuffle_domain_go(domain_go_scores, seed=s), get_ancestors
            )
            for aspect in ("BP", "MF", "CC"):
                if not benchmark[aspect]:
                    continue
                pred_a = restrict_to_aspect(perm_pred, aspect, term_aspect)
                for min_ic in ic_floors:
                    true_a = filter_by_ic(benchmark[aspect], ic, min_ic)
                    if not true_a:
                        continue
                    pred_f = filter_by_ic(pred_a, ic, min_ic)
                    panel = rs.build_panel(
                        pred_f, true_a, ic, _candidate_thresholds(pred_f)
                    )
                    vals = rs.panel_metrics(panel)
                    null_samples[(aspect, min_ic, "f_max")].append(vals["f_max"])
                    null_samples[(aspect, min_ic, "auprc")].append(vals["auprc"])
            if n_done % 10 == 0:
                logger.info(f"  permutation {n_done}/{len(seeds)}")

        observed = {(r["aspect"], r["min_ic"], r["method"]): r for r in rows}
        null_rows = []
        for (aspect, min_ic, metric), samples in sorted(null_samples.items()):
            obs = observed[(aspect, min_ic, "dcGO")][metric]
            null_rows.append(
                {
                    "aspect": aspect,
                    "min_ic": min_ic,
                    "metric": metric,
                    "n_eval_proteins": observed[(aspect, min_ic, "dcGO")][
                        "n_eval_proteins"
                    ],
                    **rs.summarise_null(obs, samples),
                }
            )
        null_file = args.output_dir / "temporal_benchmark_permutation_null.tsv"
        pd.DataFrame(null_rows).to_csv(null_file, sep="\t", index=False)
        logger.info(f"✓ Saved permutation null: {null_file}")

    # Headline: does dcGO clear the naive F_max floor, and how does that change
    # as low-information terms are filtered out?
    logger.info("=" * 70)
    logger.info("TEMPORAL BENCHMARK COMPLETE — dcGO vs naive F_max by IC floor:")
    for aspect in ("BP", "MF", "CC"):
        for min_ic in ic_floors:
            sub = result_df[
                (result_df["aspect"] == aspect) & (result_df["min_ic"] == min_ic)
            ].set_index("method")
            if "dcGO" in sub.index and "naive" in sub.index:
                d = sub.loc["dcGO", "f_max"]
                nf = sub.loc["naive", "f_max"]
                nc = sub.loc["naive_covered", "f_max"]
                verdict = "✓ above" if d > nf else "✗ below"
                logger.info(
                    f"  {aspect} IC≥{min_ic:g}: dcGO {d:.3f} vs naive {nf:.3f} "
                    f"[{verdict} floor; naive on covered proteins {nc:.3f}]  "
                    f"(n={int(sub.loc['dcGO', 'n_eval_proteins'])})"
                )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
