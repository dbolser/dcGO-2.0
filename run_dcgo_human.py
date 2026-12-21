#!/usr/bin/env python3
"""
dcGO Pipeline - Protein Domain/Ontology Association Analysis

This script runs the complete dcGO statistical inference pipeline for any species.
It performs domain/ontology association analysis using sparse matrix operations and
vectorized Fisher's exact tests.

Every run writes a provenance manifest, run_manifest_<ontology>.json, into the
output directory: input/output SHA-256 hashes and release headers, the Git
revision, the uv.lock hash, the command line and every effective threshold. See
REPRODUCIBILITY.md.

Every run has a configuration name, shown in the run log and recorded in the
manifest (analysis.configuration). It depends only on the three hierarchy
stages:
    overall-test   none of them (the run with no flags): the overall Fisher
                   test alone, with no input propagation, no relative test and
                   no output propagation
    paper-model    all three (--paper-model): the Fang & Gough 2013 model
    custom         any other mix
--min-ic is a reporting floor and is not part of any name.

Supra-domains (domain combinations) are formed, under the default --domain-key
interpro, only from the InterPro entries a Pfam signature matches on the
protein: InterPro's own definition of a domain architecture, which keeps
several labels for one region from counting as a combination
(--supra-source). A combination carried by exactly the proteins of one of its
own parts is not tested (--supra-duplicates). Single-entry tests are affected
by neither. Both settings and the resulting counts are in the manifest
(analysis.thresholds, summary).

Usage:
    uv run python run_dcgo_human.py [OPTIONS]

Options:
    --species STR            Species to analyze: 'human', 'mouse', etc. (default: human)
    --gaf PATH               GO annotation file (default: data/raw/goa_annotations/goa_<species>.gaf.gz)
    --interpro PATH          protein2ipr domain file (default: data/interim/protein2ipr_<species>.dat.gz)
    --ontology STR           Ontology to associate domains with (default: go). See
                             src/ontology_registry.py, or --help, for the full list:
                             go, ec, reactome, keyword, disease, doid, orphanet,
                             orphanet_doid, mondo, orphanet_mondo, ncit,
                             oncotree, hpo, efo, celltype, syngo, mp,
                             wbphenotype, wbbt, zfa, fbcv, fbbt, tcdb, merops,
                             cazy, unipathway, complex, drugbank, pharos,
                             condensate, subcellular, ligand, cofactor, rhea, xref
    --doid-obo PATH          Path to doid.obo, used when --ontology doid|orphanet_doid
    --mondo-obo PATH         Path to mondo.obo, used when --ontology mondo|orphanet_mondo
    --xref-db STR            UniProt DR database name, required when --ontology xref (e.g. KEGG, BRENDA)
    --xref-type STR          Optional DR third-field filter for --ontology xref (e.g. 'phenotype')
    --enzyme-dat PATH        Path to Expasy enzyme.dat, used when --ontology ec
    --uniprot-dat PATH       Path to UniProt Swiss-Prot flat file, used by every UniProt-native ontology
    --subcell PATH           Path to UniProt subcell.txt, used when --ontology subcellular
    --chebi-obo PATH         Path to ChEBI OBO, for --ontology ligand|cofactor --enable-true-path
    --domain-key STR         Which protein2ipr column defines a domain: 'interpro'
                             (integrated entry, default), 'ssf' (SUPERFAMILY/SCOP
                             signature, the published dcGO's domain universe) or
                             'pfam' (Pfam signature)
    --supra-mode STR         How supra-domains are formed: 'bag' (default; unordered
                             combinations of a protein's distinct domains, sorted
                             key) or 'contiguous' (positional windows, N→C key)
    --supra-source STR       Which InterPro entries form combinations: 'pfam' (default;
                             only entries a Pfam signature matches on the protein,
                             InterPro's own definition of a domain architecture) or
                             'all' (every entry). Single-entry tests are not affected.
                             Does not apply under --domain-key ssf or pfam
    --supra-duplicates STR   'drop' (default) leaves out a combination carried by
                             exactly the proteins of one of its own parts; 'keep'
                             tests it as well
    --evidence-filter STR    Evidence code filter: 'all', 'manual', 'manual_htp' ('manual'
                             plus the high-throughput codes HTP/HDA/HMP/HGI/HEP),
                             'experimental' (default: manual)
    --fdr-threshold FLOAT    FDR significance threshold (default: 0.01)
    --min-support INT        Drop associations with fewer than N supporting proteins, after FDR (default: 0, no filter)
    --min-ic FLOAT           Drop associations whose term's information content is below
                             this floor, after FDR (default: 0, no floor)
    --num-cores INT          Accepted for compatibility; the Fisher stage is in-process Cython (default: 8)
    --output-dir PATH        Output directory for results (default: results/)
    --batch-size INT         Batch size for Fisher tests (default: 50000)
    --permute-annotations N  Calibration control: shuffle protein↔term-set assignment (null run)
    --paper-model            The paper-model configuration: turns on --propagate-annotations,
                             --enable-relative-inference and --enable-true-path
                             (any ontology with a hierarchy)
    --propagate-annotations  True Path Rule on the *input* protein→term map, before any test is built
                             (any ontology with a hierarchy)
    --enable-true-path       True Path propagation *only* (GO via OBO DAG, EC via numbering, reactome/keyword via hierarchy files)
    --enable-relative-inference
                             Relative inference: combine with a parental-background p-value before FDR (any ontology with a hierarchy)
    --go-ontology PATH       Path to GO ontology file (default: data/raw/go_ontology/go-basic.obo)

Examples:
    # Run for human proteins
    uv run python run_dcgo_human.py --species human --num-cores 16

    # Run for mouse proteins with experimental evidence only
    uv run python run_dcgo_human.py --species mouse --evidence-filter experimental

    # Associate human domains with Enzyme Commission numbers instead of GO
    uv run python run_dcgo_human.py --ontology ec

    # UniProt-native vocabularies (all keyed by accession, no id mapping)
    uv run python run_dcgo_human.py --ontology reactome
    uv run python run_dcgo_human.py --ontology keyword
    uv run python run_dcgo_human.py --ontology disease            # OMIM phenotype (DR MIM), flat
    uv run python run_dcgo_human.py --ontology doid --enable-true-path  # same curation, on the DO DAG
    uv run python run_dcgo_human.py --ontology subcellular        # CC SUBCELLULAR LOCATION
    uv run python run_dcgo_human.py --ontology ligand             # FT /ligand_id (ChEBI)
    uv run python run_dcgo_human.py --ontology tcdb               # transporter classification
    uv run python run_dcgo_human.py --ontology xref --xref-db KEGG # any DR database

    # Gene-keyed layers (genes re-keyed to UniProt accessions at parse time)
    uv run python run_dcgo_human.py --ontology hpo                # HPO phenotypes (NCBI GeneID)
    uv run python run_dcgo_human.py --ontology syngo              # SynGO synaptic terms (HGNC)
    uv run python run_dcgo_human.py --ontology efo                # GWAS Catalog traits (gene symbols)
    uv run python run_dcgo_human.py --ontology celltype           # HPA cell types (Ensembl genes; flat)
    uv run python run_dcgo_human.py --ontology ncit               # CIViC cancer evidence -> NCIt
    uv run python run_dcgo_human.py --ontology oncotree           # ... -> OncoTree tumour types

    # Model-organism phenotype layers: learn the domain association on the
    # model organism's own proteins (domains are species-agnostic)
    uv run python run_dcgo_human.py --species mouse --ontology mp
    uv run python run_dcgo_human.py --species worm --ontology wbphenotype
    uv run python run_dcgo_human.py --species worm --ontology wbbt  # expression-based anatomy
    uv run python run_dcgo_human.py --species zebrafish --ontology zfa
    uv run python run_dcgo_human.py --species fly --ontology fbcv

    # Run with True Path Rule propagation (paper Step 3)
    uv run python run_dcgo_human.py --enable-true-path --go-ontology data/raw/go_ontology/go-basic.obo

    # Run with relative inference (paper Step 2's parental-background test)
    uv run python run_dcgo_human.py --enable-relative-inference

    # The paper-model configuration: input propagation, relative inference
    # and output propagation
    uv run python run_dcgo_human.py --paper-model

    # Key domains by SCOP superfamily instead of InterPro entry, to compare
    # against the published dcGO (VALIDATION_PLAN §3)
    uv run python run_dcgo_human.py --domain-key ssf

    # Train on dated snapshots (temporal benchmark, VALIDATION_PLAN §2/§4):
    # archived GOA release 205 and a subset of InterPro 85.0, both April 2021
    uv run python run_dcgo_human.py \
        --gaf data/raw/goa_archive/goa_human.gaf.205.gz \
        --interpro data/interim/protein2ipr_human_t0_ipr85.dat.gz
"""

import argparse
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from loguru import logger

from src.annotation_source import restrict_to_universe
from src.domain_annotation_parser import (
    DOMAIN_KEYS,
    SUPRA_DUPLICATES,
    SUPRA_MODES,
    SUPRA_SOURCES,
    DomainAnnotationParser,
    effective_supra_source,
    repeated_supra_domains,
)
from src.goa_parser import EVIDENCE_FILTERS
from src.hierarchy import (
    PROPAGATION_RELATIONS,
    iter_propagated_term_sets,
    propagate_annotation_map,
    propagate_via_ancestors,
)
from src.information_content import (
    information_content,
    information_content_from_term_sets,
)
from src.ontology_processor import OntologyProcessor
from src.ontology_registry import (
    OntologyEntry,
    describe_ontologies,
    get_ontology,
    ontology_keys,
)
from src.relative_inference import compute_relative_p_values
from src.release_pins import (
    FLYBASE_FBAL_TO_FBGN_FILENAME,
    FLYBASE_FBGN_UNIPROT_FILENAME,
    FLYBASE_GENOTYPE_PHENOTYPE_FILENAME,
    WORMBASE_ANATOMY_FILENAME,
    WORMBASE_PHENOTYPE_FILENAME,
)
from src.run_manifest import (
    H_SCORE_HYPERGEOMETRIC_Z,
    RunManifest,
    describe_file,
    manifest_filename,
)
from src.runner import (
    CONFIGURATION_DESCRIPTIONS,
    CUSTOM,
    OVERALL_TEST,
    PAPER_MODEL,
    PAPER_MODEL_FLAGS,
    RunRequest,
    resolve_inputs,
)
from src.sparse_fisher import (
    DomainType,
    build_sparse_matrices,
    compute_cooccurring_contingency_tables,
)
from src.vectorized_fisher import (
    benjamini_hochberg_by_family,
    fisher_exact_parallel,
)

logger.remove()
logger.add(sys.stderr, level="INFO")

# Analysis constants that are not exposed as CLI flags. They are named here (and
# recorded in the run manifest) rather than buried as literals at their call
# sites, so "every threshold" in the provenance record cannot drift from the
# thresholds the code actually applied.
MAX_SUPRA_DOMAIN_LENGTH = 3  # longest contiguous domain combination tested
MIN_DOMAIN_LENGTH = 10  # residues; shorter InterPro matches are discarded
FISHER_ALTERNATIVE = "greater"  # one-sided: enrichment only
PARENTAL_MIN_BACKGROUND_SIZE = 3  # smallest usable parental background

#: The named configurations, as ``--help`` states them. The names and what
#: decides them live in ``src/runner.py`` (``configuration_name``).
CONFIGURATION_HELP = f"""\
Every run has a configuration name, shown in the run log and recorded in the
run manifest (analysis.configuration). It depends only on the three hierarchy
stages:
  {OVERALL_TEST}  the run with no hierarchy flags (the default): the overall
                Fisher test alone, with no input propagation, no relative
                test and no output propagation
  {PAPER_MODEL}   --paper-model: the Fang & Gough 2013 model, i.e. input
                propagation, relative test and output propagation
  {CUSTOM}        any other mix of the three
--min-ic is a reporting floor and is not part of any name."""

#: ``ontology_paths`` key → the ``config/settings.py`` data source it is
#: downloaded from. Used only to *label* manifest inputs with where they came
#: from; the SHA-256 recorded alongside is what actually identifies the bytes.
INPUT_SOURCE_NAMES = {
    "go_obo": "go_ontology",
    "enzyme_dat": "enzyme",
    "uniprot_dat": "uniprot_sprot_dat",
    "reactome_relations": "reactome_relations",
    "keywlist": "uniprot_keywlist",
    "subcell": "uniprot_subcell",
    "chebi_obo": "chebi",
    "doid_obo": "disease_ontology",
    "mondo_obo": "mondo_ontology",
    "hpo_g2p": "hpo_annotations",
    "hpo_obo": "hpo_ontology",
    "gwas_associations": "gwas_catalog",
    "efo_obo": "efo_ontology",
    "hpa_single_cell": "hpa_single_cell",
    "civic_evidence": "civic_evidence",
    "ncit_obo": "ncit_ontology",
    "oncotree_json": "oncotree_tumortypes",
    "syngo_zip": "syngo",
    "mgi_genepheno": "mgi_genepheno",
    "mgi_marker_swissprot": "mgi_marker_swissprot",
    "mp_obo": "mp_ontology",
    "wb_phenotype": "wormbase_phenotype",
    "wb_anatomy": "wormbase_anatomy",
    "worm_idmapping": "worm_idmapping",
    "wbphenotype_obo": "wbphenotype_ontology",
    "wbbt_obo": "wbbt_ontology",
    "zfin_phenotype": "zfin_phenotype",
    "zfin_uniprot": "zfin_uniprot",
    "zfa_obo": "zfa_ontology",
    "fb_genotype_phenotype": "flybase_genotype_phenotype",
    "fbal_to_fbgn": "flybase_fbal_to_fbgn",
    "fbgn_uniprot": "flybase_fbgn_uniprot",
    "fbbt_obo": "fbbt_ontology",
    "fbcv_obo": "fbcv_ontology",
    # Not an ontology input: the upstream source protein2ipr_<species>.dat.gz
    # was derived from, recorded as `derived_from`.
    "interpro_mappings": "interpro_mappings",
}


def input_source_urls(species: str) -> dict:
    """Upstream download URL for each pipeline input, keyed as in ``INPUT_SOURCE_NAMES``.

    Best-effort by design: ``config/`` is a source-checkout convenience and is
    not shipped in the wheel, and importing it builds the project directory
    layout as a side effect. A run that cannot resolve URLs records input hashes
    without them rather than failing — the hash is the identity, the URL is a
    convenience label.
    """
    try:
        from config.settings import Config

        config = Config(use_env_overrides=False)
    except Exception as exc:  # any config problem: these labels are optional
        logger.debug(f"Source URLs unavailable for the manifest: {exc}")
        return {}

    urls = {
        key: config.data_sources[name].url
        for key, name in INPUT_SOURCE_NAMES.items()
        if name in config.data_sources
    }
    # data_sources pins the *human* GAF; every other species has its own URL.
    # Temporal snapshots (human_t0_2021, allspecies_t0_2021) have none that can
    # be composed from the name, and they say so by raising. Leaving the key out
    # makes the manifest omit source_url for the GAF, which is the truthful
    # outcome — the file's SHA-256 is still its identity.
    try:
        urls["gaf"] = config.goa_url_for(species)
    except Exception as exc:
        logger.debug(f"No upstream URL for the {species!r} GAF: {exc}")
    return urls


@dataclass
class AssociationResult:
    """Simple dataclass to hold association results for True Path Rule."""

    domain: str
    go_term: str
    p_value: float
    q_value: float
    hyper_score: float
    a: int  # proteins with both
    b: int  # proteins with domain only
    c: int  # proteins with GO only
    d: int  # proteins with neither


def calculate_hypergeometric_score(a: int, b: int, c: int, d: int) -> float:
    """The paper's hypergeometric *standard score* (z-score) for one table.

    Fang & Gough 2013 define the h-score as the standardised deviation of the
    observed overlap from its hypergeometric expectation, ``z = (x - E[X]) /
    sd(X)``, computed for the overall and the relative test, the smaller of
    the two being reported (see ``combined_hyper_score``). They introduced it
    precisely because p-value-derived scores saturate at the top of the
    ranking.

    Scale: the score (the exported ``hyper_score`` column) is the raw,
    unclipped z-score, as the 2013 methods paper defines it
    (docs/1471-2105-14-S3-S9.pdf). The 2023 dcGO paper (docs/EMS185259.pdf,
    p. 3, "The dcGO building method") describes its score as "rescaled into
    the 1–100 range"; that is not done here, for two reasons. A bounded scale
    is what saturated before: this function's earlier 1-100 score,
    ``min(100, max(1, -10 log10 p))``, put 37% of significant associations at
    exactly 100. And the 2013 paper's protein-level transfer (its Eq. 1) sums
    h-scores, which needs an unbounded score.
    ``p_value`` is exported alongside for -log10(p) users.

    With ``n = a+b+c+d``, ``k = a+c`` (domain carriers), ``m = a+b`` (term
    carriers) and ``x = a`` (both), ``X ~ Hypergeometric(n, k, m)``:
    ``E[X] = km/n`` and ``Var[X] = km(n-k)(n-m) / (n^2 (n-1))``.

    Args:
        a: Proteins with both domain and GO term
        b: Proteins with GO term only (not domain)
        c: Proteins with domain only (not GO)
        d: Proteins with neither

    Returns:
        float: The z-score — unbounded, positive for over-representation and
        negative for under-representation; 0.0 when the null has no variance
        (an empty or full margin), or NaN when the table is not a contingency
        table at all. NaN is deliberate: this column is exported and read
        downstream, so a failure must be visibly missing rather than a
        plausible mid-range number.
    """
    n = a + b + c + d  # total proteins
    k = a + c  # proteins with domain
    m = a + b  # proteins with GO term
    x = a  # proteins with both

    # A contingency cell cannot be negative.
    if min(a, b, c, d) < 0:
        logger.warning(
            f"Hypergeometric score: negative contingency cell "
            f"(a={a} b={b} c={c} d={d}). Reporting NaN."
        )
        return float("nan")

    if k == 0 or m == 0 or n < 2:
        return 0.0

    mean = k * m / n
    var = k * m * (n - k) * (n - m) / (n**2 * (n - 1))
    if var == 0:
        return 0.0
    return float((x - mean) / math.sqrt(var))


def combined_hyper_score(
    idx: int,
    a: int,
    b: int,
    c: int,
    d: int,
    relative_tables: np.ndarray | None,
) -> float:
    """The paper's h-score: the *smaller* of the overall and relative scores.

    "We also took the smaller of the overall and relative hypergeometric
    scores ... to indicate the strength of associations, denoted as
    h-score." The same conservative direction as taking the larger of the
    two p-values — the weaker evidence governs.

    Args:
        idx: The pair's row in ``relative_tables``.
        a, b, c, d: The pair's overall contingency cells, as in
            :func:`calculate_hypergeometric_score`.
        relative_tables: The ``(n_pairs, 2, 2)`` parental-background tables
            from relative inference, or ``None`` when it is off.

    Returns:
        The overall score alone when relative inference is off, or when the
        pair's relative table is all zeros (untested: the term has no parent,
        or its parental background could not be tested); otherwise the
        minimum of the overall and the relative score.
    """
    overall = calculate_hypergeometric_score(a, b, c, d)
    if relative_tables is None:
        return overall
    table = relative_tables[idx]
    if not table.any():
        return overall
    return min(
        overall,
        calculate_hypergeometric_score(
            int(table[0, 0]), int(table[0, 1]), int(table[1, 0]), int(table[1, 1])
        ),
    )


def odds_ratio_interval(a: int, b: int, c: int, d: int) -> tuple:
    """Woolf log-interval for the odds ratio, Haldane–Anscombe corrected.

    FDR significance alone can keep biologically fragile associations built on
    sparse tables — a P1 review item asks for the contingency cells and an
    odds-ratio interval so a reader can see that fragility instead of inferring
    it from a bare p-value.

    Method, stated because it is a choice and not the only one: 0.5 is added to
    every cell when any cell is zero (Haldane–Anscombe), then the interval is
    ``exp(log OR ± 1.96 × sqrt(1/a + 1/b + 1/c + 1/d))``. This is the standard
    large-sample interval; it is *not* the exact conditional interval, so on the
    smallest tables treat it as indicative. `VALIDATION_PLAN.md` §5 carries the
    open decision about adopting the Haldane-corrected OR as the point estimate
    too — this changes no existing column.

    Returns ``(low, high)``, or ``(nan, nan)`` when the table is unusable.
    """
    if min(a, b, c, d) < 0:
        return (float("nan"), float("nan"))
    cells = [a, b, c, d]
    if min(cells) == 0:
        cells = [value + 0.5 for value in cells]
    ca, cb, cc, cd = cells
    if cb == 0 or cc == 0:
        return (float("nan"), float("nan"))
    try:
        log_or = math.log((ca * cd) / (cb * cc))
        se = math.sqrt(1 / ca + 1 / cb + 1 / cc + 1 / cd)
    except (ValueError, ZeroDivisionError, OverflowError):
        return (float("nan"), float("nan"))
    return (math.exp(log_or - 1.96 * se), math.exp(log_or + 1.96 * se))


def validate_arguments(
    args: argparse.Namespace, parser: argparse.ArgumentParser
) -> None:
    """Reject nonsensical parameters before the expensive stages start.

    argparse checks types, not ranges. Without this an ``--fdr-threshold 5``
    past the prior instead of interpolating toward it, and a non-positive
    ``--batch-size`` makes the progress callback divide by zero — each of them an
    hour into a run, or worse, silently. ``parser.error`` exits 2 with usage,
    which is what a caller checking the exit status expects.
    """
    if not 0.0 < args.fdr_threshold <= 1.0:
        parser.error(
            f"--fdr-threshold must be in (0, 1], got {args.fdr_threshold}. "
            "A threshold above 1 calls every test significant."
        )
    if args.batch_size <= 0:
        parser.error(f"--batch-size must be positive, got {args.batch_size}")
    if args.min_support < 0:
        parser.error(f"--min-support must be >= 0, got {args.min_support}")
    # isfinite, not just >= 0: NaN compares False against everything, so it
    # would sail through a plain range check, silently disable the floor
    # (NaN > 0 is False), yet still be truthy enough to write literal NaN —
    # invalid JSON — into the manifest's thresholds. Infinity would engage
    # the floor and drop every association.
    if not math.isfinite(args.min_ic) or args.min_ic < 0:
        parser.error(f"--min-ic must be a finite value >= 0, got {args.min_ic}")
    if args.num_cores <= 0:
        parser.error(f"--num-cores must be positive, got {args.num_cores}")
    if not args.species or "/" in args.species:
        parser.error(
            f"--species must be a bare name used in the input filenames, got "
            f"{args.species!r}"
        )
    # --paper-model is checked before the stages it turns on, so the message
    # names the option the user actually passed.
    if getattr(args, "paper_model", False):
        entry = get_ontology(args.ontology)
        if not entry.supports_true_path:
            parser.error(
                f"--paper-model is not available for --ontology "
                f"{args.ontology}: it has no term hierarchy, so there is "
                "nothing to propagate and no parental background to test "
                f"against. Run it without the flag (the {OVERALL_TEST} "
                "configuration)."
            )
    # Relative inference needs each term's *direct parents*. Every registry
    # ontology with a hierarchy now supplies them (`build_parents`); the flat
    # cross-reference layers have nothing to test against, so they are rejected
    # here rather than silently running the overall inference alone.
    if args.propagate_annotations:
        entry = get_ontology(args.ontology)
        if not entry.supports_true_path:
            parser.error(
                f"--propagate-annotations is not available for --ontology "
                f"{args.ontology}: it has no term hierarchy, so a child "
                "annotation implies nothing."
            )
    if args.enable_relative_inference:
        entry = get_ontology(args.ontology)
        if not entry.supports_relative_inference:
            parser.error(
                f"--enable-relative-inference is not available for --ontology "
                f"{args.ontology}: it has no term hierarchy, so an association "
                "has no parental background to be tested against."
            )


def build_ontology_paths(args: argparse.Namespace) -> dict[str, Path]:
    """Compatibility helper backed by the generic input-resolution request."""
    return RunRequest.from_namespace(args).ontology_paths()


def resolve_ic_source(args: argparse.Namespace, ontology_entry: OntologyEntry) -> str:
    """Where the frequencies behind the exported term IC come from in this run.

    ``"propagated"``: the run's True-Path-propagated protein→term map — the
    correct estimate whenever a hierarchy is in play, because an unpropagated
    ``P(t)`` understates every non-leaf term's frequency and inflates its IC.
    Chosen whenever the run already engages the hierarchy (any of the three
    hierarchy stage flags) or the IC actually gates output (``--min-ic``), each
    of which makes the hierarchy inputs mandatory.

    ``"direct"``: the input map as annotated. Correct as-is for a flat
    vocabulary. For a hierarchy ontology it applies only to a bare run (no
    hierarchy flags, no floor), where requiring the hierarchy file would change
    the default run's input contract just to decorate a column; the manifest
    records which estimate a given artifact carries.
    """
    engaged = RunRequest.from_namespace(args).engages_hierarchy
    if ontology_entry.supports_true_path and engaged:
        return "propagated"
    return "direct"


def start_run_manifest(
    args: argparse.Namespace,
    *,
    ontology_entry: OntologyEntry,
    ontology_label: str,
    ontology_paths: dict,
    interpro_file: Path,
) -> RunManifest:
    """Open the provenance manifest for this run, hashing every input first.

    Which inputs those are comes from what the *selected* registry entry
    declares — ``needs``, plus ``hierarchy_needs`` when True Path propagation is
    on (``src/ontology_registry.py``). Driving it off the registry rather than an
    ``if/elif`` over ``--ontology`` means every registered ontology is covered,
    and a newly registered one is covered without touching this file.

    The manifest is written before the expensive stages, with
    ``"status": "running"``; :meth:`RunManifest.complete` finalizes it. A run
    that fails therefore leaves a visibly unfinished record rather than a stale
    "completed" one from a previous invocation.
    """
    source_urls = input_source_urls(args.species)
    # A file passed with --gaf/--interpro is not the one the species' upstream
    # URL names (an archived GAF, a subset of an archived protein2ipr), so it
    # gets no URL label rather than a wrong one. Its SHA-256 and release
    # headers are recorded exactly as for the defaults.
    if getattr(args, "gaf", None) is not None:
        source_urls.pop("gaf", None)
    if getattr(args, "interpro", None) is not None:
        source_urls.pop("interpro_mappings", None)
    input_records = [
        describe_file(
            interpro_file,
            role="domain_annotations",
            derived_from=source_urls.get("interpro_mappings"),
        )
    ]
    # Anything that engages the hierarchy — either stage flag, input-map
    # propagation, or the --min-ic floor (whose frequencies are estimated over
    # the propagated map) — pulls the hierarchy inputs into the manifest. One
    # predicate for all three call sites: RunRequest.engages_hierarchy.
    hierarchy_inputs = (
        list(ontology_entry.hierarchy_needs)
        if RunRequest.from_namespace(args).engages_hierarchy
        else []
    )
    # dict.fromkeys de-duplicates while preserving order: an ontology may list
    # the same file as both an annotation and a hierarchy input (subcellular).
    for name in dict.fromkeys(list(ontology_entry.needs) + hierarchy_inputs):
        input_records.append(
            describe_file(
                ontology_paths[name], role=name, source_url=source_urls.get(name)
            )
        )

    return RunManifest(
        args.output_dir / manifest_filename(ontology_label),
        repository=Path.cwd(),
        parameters=vars(args),
        inputs=input_records,
        analysis={
            # overall-test, paper-model or custom: a name for the mix of the
            # three hierarchy stages recorded individually below
            # (thresholds.input_annotations_propagated,
            # ontology.relative_inference_enabled, ontology.true_path_enabled).
            # A manifest written before the names existed has no such key.
            "configuration": RunRequest.from_namespace(args).configuration,
            # What the exported h-score columns hold (hyper_score,
            # association_score): calculate_hypergeometric_score's z-score.
            # Evaluators that sum h-scores read this instead of guessing the
            # scale from the numbers; a manifest written before the key
            # existed leaves them to the guess.
            "h_score": H_SCORE_HYPERGEOMETRIC_Z,
            "ontology": {
                "key": ontology_entry.key,
                "label": ontology_label,
                "ontology_id": ontology_entry.spec.ontology_id,
                "name": ontology_entry.spec.name,
                "term_prefix": ontology_entry.spec.term_prefix,
                "annotation_inputs": list(ontology_entry.needs),
                "supports_true_path": ontology_entry.supports_true_path,
                "true_path_enabled": bool(args.enable_true_path),
                # Recorded separately from true_path_enabled because they are
                # separate stages: relative inference filters, propagation adds.
                # A manifest written before this split records only
                # true_path_enabled, and for --ontology go that meant both.
                "relative_inference_enabled": bool(args.enable_relative_inference),
                "hierarchy_inputs": hierarchy_inputs,
                "propagation": (
                    "go_dag"
                    if ontology_entry.external_propagation
                    else "ancestor_closure"
                    if ontology_entry.build_ancestors is not None
                    else None
                ),
                # The edge types the GO DAG traverses. Artifacts produced
                # before this key existed were propagated over a DAG that also
                # included the ~7,800 regulates-family edges, so mixed-era
                # comparisons are confounded — see VALIDATION_PLAN §4.
                # Registry closures declare their edges in their own loaders
                # (see hierarchy_inputs), so nothing is recorded for them here.
                "propagation_relations": (
                    list(PROPAGATION_RELATIONS)
                    if ontology_entry.external_propagation
                    else None
                ),
            },
            "thresholds": {
                "evidence_filter": args.evidence_filter,
                "fdr_threshold": args.fdr_threshold,
                "fdr_method": "benjamini_hochberg",
                # Single domains and supra-domains are corrected as
                # separate families; each controls FDR at fdr_threshold
                # within itself.
                "fdr_families": ["single", "supra"],
                "fisher_alternative": FISHER_ALTERNATIVE,
                # 0 means no minimum-support filter: an association is kept on
                # FDR significance alone. Recorded explicitly rather than by
                # omission, either way.
                "min_proteins_per_association": args.min_support or None,
                # 0 means no information-content floor. IC is the shared
                # annotation-frequency convention (src/information_content.py)
                # over this run's own analysable universe; like min-support it
                # is applied after BH, narrowing only what is reported.
                "min_ic": args.min_ic or None,
                # Whether the ic column (and the floor) was estimated from the
                # True-Path-propagated input map or the direct one — see
                # resolve_ic_source.
                "ic_source": resolve_ic_source(args, ontology_entry),
                "min_domain_length": MIN_DOMAIN_LENGTH,
                "max_supra_domain_length": MAX_SUPRA_DOMAIN_LENGTH,
                "supra_mode": args.supra_mode,
                # Which entries form combinations, as in force: under a
                # signature key every match takes part and this is "all"
                # (effective_supra_source). And whether a combination carried
                # by exactly the proteins of one of its parts is left out of
                # the tested family. A manifest written before the two options
                # existed has neither key; that run was "all" and "keep".
                "supra_source": args.supra_source,
                "supra_duplicates": args.supra_duplicates,
                "enable_supra_domains": bool(args.enable_supra_domains),
                "parental_background_min_size": PARENTAL_MIN_BACKGROUND_SIZE,
                # The relative p-value is combined with the overall one before
                # BH (max of the two), so there is no separate alpha for it.
                "input_annotations_propagated": bool(args.propagate_annotations),
                "relative_inference_combination": (
                    "max_overall_relative_then_bh"
                    if args.enable_relative_inference
                    else None
                ),
            },
        },
        command=[sys.executable, *sys.argv],
    )


def build_argument_parser() -> argparse.ArgumentParser:
    """Build the legacy command-line contract without executing the pipeline."""
    parser = argparse.ArgumentParser(
        description=(
            "dcGO Pipeline - Protein Domain/Ontology Association Analysis\n\n"
            + CONFIGURATION_HELP
        ),
        # Raw description and epilog so the configuration and ontology tables
        # keep their line breaks; argument help strings are still wrapped
        # normally.
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="ontologies available to --ontology:\n" + describe_ontologies(),
    )
    parser.add_argument(
        "--domain-key",
        default="interpro",
        choices=list(DOMAIN_KEYS),
        help="Which protein2ipr column defines a domain: 'interpro' (the "
        "integrated entry, default), 'ssf' (the SUPERFAMILY/SCOP signature, "
        "i.e. the domain universe the published dcGO used) or 'pfam' (the Pfam "
        "signature). Only the domain axis changes; the ontology and the "
        "statistics are unaffected.",
    )
    parser.add_argument(
        "--supra-mode",
        default="bag",
        choices=list(SUPRA_MODES),
        help="How a protein's domains combine into supra-domains: 'bag' "
        "(default) takes every unordered combination of its distinct domain "
        "ids, keyed as the sorted ids; 'contiguous' takes positional windows "
        "of consecutive rows (the historical behaviour), keyed N→C.",
    )
    parser.add_argument(
        "--supra-source",
        default="pfam",
        choices=list(SUPRA_SOURCES),
        help="Which InterPro entries form supra-domains under --domain-key "
        "interpro: 'pfam' (default) lets an entry take part in a combination "
        "on a protein only if a Pfam signature matches it there. This is "
        "InterPro's own definition of a domain architecture (the protein's "
        "Pfam matches) and keeps several labels for one region from counting "
        "as a domain combination; the combination is still keyed by InterPro "
        "entry ids. 'all' lets every entry take part (the behaviour before "
        "the option existed). Single-entry tests are not affected: every "
        "entry on a protein is tested, whatever signature matched it. Under "
        "--supra-mode contiguous the other rows are left out before the "
        "windows are formed. Does not apply under --domain-key ssf or pfam: "
        "those rows are already one member database, all of them take part, "
        "and the run is recorded as 'all'.",
    )
    parser.add_argument(
        "--supra-duplicates",
        default="drop",
        choices=list(SUPRA_DUPLICATES),
        help="'drop' (default) leaves out of the tested features a "
        "supra-domain carried by exactly the same proteins as one of its own "
        "parts — one of its domains tested alone or, for a triple, one of "
        "its sub-pairs. It has that part's 2x2 table for every term, so "
        "nothing is lost, and the supra-domain FDR family is sized by the "
        "combinations left. Decided on the proteins the run tests, under "
        "every --domain-key. 'keep' tests them as well (the behaviour before "
        "the option existed).",
    )
    parser.add_argument(
        "--evidence-filter",
        default="manual",
        choices=EVIDENCE_FILTERS,
        help="GO annotation evidence filter (default: manual). 'manual' keeps "
        "the experimental, computational-analysis, author and curator codes "
        "and drops IEA, ND and the high-throughput codes; 'manual_htp' is "
        "'manual' plus the high-throughput codes HTP, HDA, HMP, HGI and HEP; "
        "'experimental' keeps EXP, IDA, IPI, IMP, IGI and IEP; 'all' does not "
        "filter. Recorded in the manifest (analysis.thresholds.evidence_filter)",
    )
    parser.add_argument(
        "--fdr-threshold",
        type=float,
        default=0.01,
        help="FDR significance threshold (default: 0.01)",
    )
    parser.add_argument(
        "--min-support",
        type=int,
        default=0,
        help="Discard associations supported by fewer than N proteins carrying "
        "both the domain and the term. Applied AFTER the FDR correction, so it "
        "never alters the hypothesis family. Default 0 (no filter): the emergent "
        "domain combinations this method exists to find sit at n = 2-8 proteins, "
        "so a non-zero default would delete them",
    )
    parser.add_argument(
        "--min-ic",
        type=float,
        default=0.0,
        metavar="FLOAT",
        help="Discard associations whose term's information content is below "
        "this floor. IC(t) = -log2(fraction of the analysed universe annotated "
        "to t), so universal terms have IC 0 and DAG roots sit at (GO: near) 0 "
        "— a floor of 1 keeps only terms carried by under half the universe. "
        "Applied AFTER the FDR correction, exactly like --min-support, so it "
        "never alters the hypothesis family — and to every deliverable: "
        "--enable-true-path cannot re-derive a floored-away ancestor into the "
        "propagated annotations file. Default 0 (no filter); the ic column is "
        "exported either way — estimated from the True-Path-propagated map "
        "when the run engages a hierarchy (any hierarchy flag, or this floor), "
        "from the direct map on a bare run (manifest thresholds.ic_source "
        "records which)",
    )
    parser.add_argument(
        "--num-cores",
        type=int,
        default=8,
        help="Retained for compatibility with existing scripts and the HPC "
        "batch file. The Fisher stage is compiled Cython and runs in-process, "
        "so this currently has no effect on runtime (default: 8)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="Output directory (default: results/)",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=50000,
        help="Batch size for Fisher tests (default: 50000)",
    )
    parser.add_argument(
        "--species",
        default="human",
        help="Species to analyze: 'human', 'mouse', or specific GOA file name (default: human)",
    )
    parser.add_argument(
        "--gaf",
        type=Path,
        default=None,
        help="GO annotation file, used when --ontology go (default: "
        "data/raw/goa_annotations/goa_<species>.gaf.gz). Point it at an archived "
        "release (e.g. data/raw/goa_archive/goa_human.gaf.205.gz) to train on a "
        "past snapshot",
    )
    parser.add_argument(
        "--interpro",
        type=Path,
        default=None,
        help="protein2ipr file defining the domain architectures (default: "
        "data/interim/protein2ipr_<species>.dat.gz). Point it at a subset cut "
        "from an archived InterPro release (extract_human_interpro.py --source "
        "... --output ...) to train on past architectures",
    )
    parser.add_argument(
        "--ontology",
        default="go",
        choices=ontology_keys(),
        metavar="NAME",
        help="Which ontology to associate domains with (default: go). The "
        "full list, with descriptions, is at the end of this help.",
    )
    parser.add_argument(
        "--xref-db",
        default=None,
        help="UniProt DR database name to harvest when --ontology xref "
        "(e.g. 'KEGG', 'BRENDA', 'GuidetoPHARMACOLOGY')",
    )
    parser.add_argument(
        "--xref-type",
        default=None,
        help="Optional DR third-field filter for --ontology xref "
        "(e.g. 'phenotype' to keep only those typed entries)",
    )
    parser.add_argument(
        "--xref-term-from-type",
        action="store_true",
        help="For --ontology xref, use the DR line's third field as the term "
        "instead of the id (for databases that key the DR line by accession "
        "and carry the vocabulary in that field)",
    )
    parser.add_argument(
        "--enzyme-dat",
        type=Path,
        default=Path("data/raw/enzyme/enzyme.dat"),
        help="Path to Expasy enzyme.dat, used when --ontology ec "
        "(default: data/raw/enzyme/enzyme.dat)",
    )
    parser.add_argument(
        "--uniprot-dat",
        type=Path,
        default=Path("data/raw/uniprot_sprot_dat/uniprot_sprot.dat.gz"),
        help="Path to the UniProt Swiss-Prot flat file, used when --ontology "
        "reactome/keyword/disease/xref "
        "(default: data/raw/uniprot_sprot_dat/uniprot_sprot.dat.gz)",
    )
    parser.add_argument(
        "--paper-model",
        action="store_true",
        help=f"Run the {PAPER_MODEL} configuration (the Fang & Gough 2013 "
        f"model): the same as passing {', '.join(PAPER_MODEL_FLAGS[:-1])} and "
        f"{PAPER_MODEL_FLAGS[-1]} together. Needs a term hierarchy. Repeating "
        "any of those three alongside it is allowed and changes nothing. It "
        "selects those three stages and nothing else: --fdr-threshold keeps "
        "its default of 0.01 (the paper used 0.001 on an all-species "
        "universe), and --min-ic, --domain-key and --species are unchanged. "
        f"Without it, and without any of the three, the run is the "
        f"{OVERALL_TEST} configuration: the overall Fisher test alone",
    )
    parser.add_argument(
        "--enable-true-path",
        action="store_true",
        help="Enable True Path Rule propagation, and only that: every "
        "association is propagated to its ancestor terms (GO via its OBO DAG, "
        "EC via its numbering, reactome/keyword via their hierarchy files; not "
        "available for disease/xref). For the parental-background test that "
        "used to run alongside this for GO, see --enable-relative-inference",
    )
    parser.add_argument(
        "--propagate-annotations",
        action="store_true",
        help="Apply the True Path Rule to the *input* protein->term map before "
        "any test is built: an annotation to a child term implies its parents. "
        "Needs a term hierarchy. Pair it with --enable-relative-inference — "
        "alone it makes every domain trivially enriched for near-root terms",
    )
    parser.add_argument(
        "--enable-relative-inference",
        action="store_true",
        help="Enable relative inference (the dcGO paper's second statistical "
        "inference): also test each association within the background of "
        "proteins annotated to its term's direct parents, and correct the "
        "larger of the two p-values. Applied before the FDR correction, so it "
        "changes which associations are significant rather than filtering them "
        "afterwards. Needs a term hierarchy; independent of --enable-true-path",
    )
    parser.add_argument(
        "--go-ontology",
        type=Path,
        default=Path("data/raw/go_ontology/go-basic.obo"),
        help="Path to GO ontology file (default: data/raw/go_ontology/go-basic.obo)",
    )
    parser.add_argument(
        "--reactome-relations",
        type=Path,
        default=Path("data/raw/reactome_relations/ReactomePathwaysRelation.txt"),
        help="Path to Reactome ReactomePathwaysRelation.txt, for --ontology "
        "reactome --enable-true-path",
    )
    parser.add_argument(
        "--keyword-list",
        type=Path,
        default=Path("data/raw/uniprot_keywlist/keywlist.txt"),
        help="Path to UniProt keywlist.txt, for --ontology keyword --enable-true-path",
    )
    parser.add_argument(
        "--subcell",
        type=Path,
        default=Path("data/raw/uniprot_subcell/subcell.txt"),
        help="Path to UniProt subcell.txt (controlled vocabulary + hierarchy), "
        "for --ontology subcellular",
    )
    parser.add_argument(
        "--chebi-obo",
        type=Path,
        default=Path("data/raw/chebi/chebi_lite.obo"),
        help="Path to the ChEBI ontology in OBO format, for --ontology "
        "ligand/cofactor --enable-true-path",
    )
    parser.add_argument(
        "--doid-obo",
        type=Path,
        default=Path("data/raw/disease_ontology/doid.obo"),
        help="Path to the Human Disease Ontology OBO, for --ontology "
        "doid/orphanet_doid (supplies both the OMIM/Orphanet cross-references "
        "used to re-key the annotations and the DAG they propagate up)",
    )
    parser.add_argument(
        "--mondo-obo",
        type=Path,
        default=Path("data/raw/mondo/mondo.obo"),
        help="Path to the Mondo Disease Ontology OBO, for --ontology "
        "mondo/orphanet_mondo (supplies both the OMIM/Orphanet cross-references "
        "used to re-key the annotations and the DAG they propagate up)",
    )
    parser.add_argument(
        "--hpo-genes-to-phenotype",
        type=Path,
        default=Path("data/raw/hpo/genes_to_phenotype.txt"),
        help="Path to HPO genes_to_phenotype.txt (NCBI GeneID → HP term), for "
        "--ontology hpo",
    )
    parser.add_argument(
        "--hpo-obo",
        type=Path,
        default=Path("data/raw/hpo/hp.obo"),
        help="Path to the Human Phenotype Ontology OBO, for --ontology hpo "
        "--enable-true-path",
    )
    parser.add_argument(
        "--gwas-associations",
        type=Path,
        default=Path(
            "data/raw/gwas_catalog/gwas-catalog-associations_ontology-annotated-full.zip"
        ),
        help="Path to the GWAS Catalog ontology-annotated association file "
        "(zip or extracted TSV), for --ontology efo",
    )
    parser.add_argument(
        "--efo-obo",
        type=Path,
        default=Path("data/raw/efo/efo.obo"),
        help="Path to the Experimental Factor Ontology OBO, for --ontology "
        "efo --enable-true-path",
    )
    parser.add_argument(
        "--civic-evidence",
        type=Path,
        default=Path("data/raw/civic/nightly-ClinicalEvidenceSummaries.tsv"),
        help="Path to CIViC's nightly clinical evidence summaries TSV, for "
        "--ontology ncit/oncotree",
    )
    parser.add_argument(
        "--ncit-obo",
        type=Path,
        default=Path("data/raw/ncit/ncit.obo"),
        help="Path to the NCI Thesaurus OBO edition, for --ontology ncit "
        "--enable-true-path",
    )
    parser.add_argument(
        "--oncotree-json",
        type=Path,
        default=Path("data/raw/oncotree/oncotree_tumortypes.json"),
        help="Path to the OncoTree tumour-types JSON (API dump; supplies "
        "both the NCI/UMLS code mapping and the tree), for --ontology oncotree",
    )
    parser.add_argument(
        "--hpa-single-cell",
        type=Path,
        default=Path("data/raw/hpa/rna_single_cell_type.tsv.zip"),
        help="Path to HPA's rna_single_cell_type table (zip or extracted "
        "TSV), for --ontology celltype",
    )
    parser.add_argument(
        "--syngo-zip",
        type=Path,
        default=Path("data/raw/syngo/syngo1.3_complete_data.zip"),
        help="Path to the SynGO bulk-release zip (annotations + ontology "
        "sheets), for --ontology syngo",
    )
    parser.add_argument(
        "--mgi-genepheno",
        type=Path,
        default=Path("data/raw/mgi_reports/MGI_GenePheno.rpt"),
        help="Path to MGI's genotype → MP phenotype report, for --ontology mp "
        "(run with --species mouse)",
    )
    parser.add_argument(
        "--mgi-marker-swissprot",
        type=Path,
        default=Path("data/raw/mgi_reports/MRK_SwissProt_TrEMBL.rpt"),
        help="Path to MGI's marker → UniProt accession report, for --ontology mp",
    )
    parser.add_argument(
        "--mp-obo",
        type=Path,
        default=Path("data/raw/mp_ontology/mp.obo"),
        help="Path to the Mammalian Phenotype Ontology OBO, for --ontology mp "
        "--enable-true-path",
    )
    parser.add_argument(
        "--wb-phenotype",
        type=Path,
        default=Path("data/raw/wormbase") / WORMBASE_PHENOTYPE_FILENAME,
        help="Path to WormBase's phenotype_association GAF (the filename "
        "carries the WormBase release), for --ontology wbphenotype "
        "(run with --species worm)",
    )
    parser.add_argument(
        "--wb-anatomy",
        type=Path,
        default=Path("data/raw/wormbase") / WORMBASE_ANATOMY_FILENAME,
        help="Path to WormBase's anatomy_association GAF (expression-based; "
        "the filename carries the WormBase release), for --ontology wbbt "
        "(run with --species worm)",
    )
    parser.add_argument(
        "--wbbt-obo",
        type=Path,
        default=Path("data/raw/wormbase_ontology/wbbt.obo"),
        help="Path to the C. elegans Gross Anatomy Ontology OBO, for "
        "--ontology wbbt --enable-true-path",
    )
    parser.add_argument(
        "--worm-idmapping",
        type=Path,
        default=Path("data/raw/uniprot_idmapping/CAEEL_6239_idmapping.dat.gz"),
        help="Path to UniProt's per-organism idmapping file for C. elegans "
        "(WBGene → accession), for --ontology wbphenotype",
    )
    parser.add_argument(
        "--wbphenotype-obo",
        type=Path,
        default=Path("data/raw/wormbase_ontology/wbphenotype.obo"),
        help="Path to the WormBase Phenotype Ontology OBO, for --ontology "
        "wbphenotype --enable-true-path",
    )
    parser.add_argument(
        "--zfin-phenotype",
        type=Path,
        default=Path("data/raw/zfin/phenoGeneCleanData_fish.txt"),
        help="Path to ZFIN's clean gene → EQ phenotype file, for --ontology "
        "zfa (run with --species zebrafish)",
    )
    parser.add_argument(
        "--zfin-uniprot",
        type=Path,
        default=Path("data/raw/zfin/uniprot.txt"),
        help="Path to ZFIN's ZDB-GENE → UniProt accession file, for --ontology zfa",
    )
    parser.add_argument(
        "--zfa-obo",
        type=Path,
        default=Path("data/raw/zfin_ontology/zfa.obo"),
        help="Path to the Zebrafish Anatomy Ontology OBO, for --ontology zfa "
        "--enable-true-path",
    )
    parser.add_argument(
        "--fb-genotype-phenotype",
        type=Path,
        default=Path("data/raw/flybase") / FLYBASE_GENOTYPE_PHENOTYPE_FILENAME,
        help="Path to FlyBase's genotype_phenotype_data table (the filename "
        "carries the FlyBase release), for --ontology fbcv/fbbt "
        "(run with --species fly)",
    )
    parser.add_argument(
        "--fbal-to-fbgn",
        type=Path,
        default=Path("data/raw/flybase") / FLYBASE_FBAL_TO_FBGN_FILENAME,
        help="Path to FlyBase's allele → gene table, for --ontology fbcv/fbbt",
    )
    parser.add_argument(
        "--fbgn-uniprot",
        type=Path,
        default=Path("data/raw/flybase") / FLYBASE_FBGN_UNIPROT_FILENAME,
        help="Path to FlyBase's FBgn → UniProt accession table, for "
        "--ontology fbcv/fbbt",
    )
    parser.add_argument(
        "--fbbt-obo",
        type=Path,
        default=Path("data/raw/flybase_ontology/fbbt.obo"),
        help="Path to the Drosophila Anatomy Ontology OBO, for --ontology "
        "fbbt --enable-true-path",
    )
    parser.add_argument(
        "--fbcv-obo",
        type=Path,
        default=Path("data/raw/flybase_ontology/fbcv.obo"),
        help="Path to the FlyBase Controlled Vocabulary OBO, for --ontology "
        "fbcv --enable-true-path",
    )
    parser.add_argument(
        "--permute-annotations",
        type=int,
        default=None,
        metavar="SEED",
        help="Calibration control: shuffle which protein carries which term set "
        "(within the analysed universe) before testing. Term and per-protein "
        "annotation marginals are preserved exactly and only the domain↔term "
        "link is broken, so a correctly calibrated run should return ~0 "
        "significant associations. Use it to check that a layer's significant "
        "count reflects signal rather than its hypothesis universe.",
    )
    parser.add_argument(
        "--enable-supra-domains",
        action="store_true",
        default=True,
        help="Include supra-domain (multi-domain) combinations in analysis (default: True)",
    )
    parser.add_argument(
        "--disable-supra-domains",
        dest="enable_supra_domains",
        action="store_false",
        help="Disable supra-domain analysis (single domains only)",
    )

    return parser


def apply_paper_model(args: argparse.Namespace) -> None:
    """Expand ``--paper-model`` into the three stage options it stands for.

    Done on the namespace, so everything downstream — the stages, the run
    manifest's parameters, the configuration name — reads the effective
    options and never has to ask how they were spelled on the command line.
    """
    if args.paper_model:
        args.propagate_annotations = True
        args.enable_relative_inference = True
        args.enable_true_path = True


def apply_supra_source(args: argparse.Namespace) -> None:
    """Replace ``--supra-source`` by the rule in force for the domain key.

    The option restricts combinations to Pfam-matched InterPro entries; under
    a signature key (``--domain-key ssf`` or ``pfam``) there is nothing to
    restrict and the run is an ``all`` run. Done on the namespace, like
    :func:`apply_paper_model`, so the parser, the run log and the manifest's
    parameters all state what the run did.
    """
    args.supra_source = effective_supra_source(args.domain_key, args.supra_source)


def parse_arguments(
    argv: list[str] | None = None,
) -> tuple[argparse.Namespace, argparse.ArgumentParser]:
    """Parse and validate *argv*, returning the values and their parser."""
    parser = build_argument_parser()
    args = parser.parse_args(argv)
    apply_paper_model(args)
    apply_supra_source(args)
    validate_arguments(args, parser)
    return args, parser


def main(argv: list[str] | None = None) -> int:
    """Run dcGO using command-line arguments from *argv* or ``sys.argv``."""
    args, parser = parse_arguments(argv)

    if args.ontology == "xref" and not args.xref_db:
        parser.error("--ontology xref requires --xref-db (a UniProt DR database name)")

    request = RunRequest.from_namespace(args)
    inputs = resolve_inputs(request)
    ontology_label = inputs.ontology_label

    # Create output directory
    args.output_dir.mkdir(parents=True, exist_ok=True)

    logger.info("=" * 70)
    logger.info(f"dcGO PIPELINE - {args.species.upper()} PROTEIN ANALYSIS")
    logger.info("=" * 70)
    logger.info("Configuration:")
    logger.info(
        f"  Name: {request.configuration} "
        f"({CONFIGURATION_DESCRIPTIONS[request.configuration]})"
    )
    logger.info(f"  Species: {args.species}")
    logger.info(f"  Ontology: {ontology_label.upper()}")
    logger.info(f"  Domain key: {args.domain_key}")
    logger.info(f"  Supra-domain mode: {args.supra_mode}")
    if args.domain_key == "interpro":
        source_note = (
            "combinations from Pfam-matched entries only"
            if args.supra_source == "pfam"
            else "combinations from every entry"
        )
    else:
        source_note = (
            f"does not apply under --domain-key {args.domain_key}: "
            "every match takes part"
        )
    logger.info(
        f"  Supra-domain source (--supra-source): {args.supra_source} ({source_note})"
    )
    logger.info(
        f"  Supra-domains repeating a part (--supra-duplicates): "
        f"{args.supra_duplicates}"
    )
    logger.info(f"  Evidence filter: {args.evidence_filter}")
    logger.info(f"  FDR threshold: {args.fdr_threshold}")
    logger.info(
        "  Input propagation (--propagate-annotations): "
        f"{'ON' if args.propagate_annotations else 'OFF'}"
    )
    logger.info(
        "  Relative inference (--enable-relative-inference): "
        f"{'ON' if args.enable_relative_inference else 'OFF'}"
    )
    logger.info(
        "  Output propagation (--enable-true-path): "
        f"{'ON' if args.enable_true_path else 'OFF'}"
    )
    logger.info(
        "  IC reporting floor (--min-ic): "
        f"{f'{args.min_ic:g}' if args.min_ic > 0 else 'none'}"
    )
    # Not "CPU cores: N". The Fisher stage is compiled Cython (fisher.pvalue_npy)
    # and runs in-process; --num-cores has no effect on it. Advertising a core
    # count the run does not use is the kind of overstatement the review flagged.
    logger.info(
        f"  CPU cores requested: {args.num_cores} (Fisher stage is single-process)"
    )
    logger.info(
        f"  Supra-domains: {'ENABLED' if args.enable_supra_domains else 'DISABLED'}"
    )
    logger.info(f"  Output directory: {args.output_dir}")

    ontology_entry = inputs.ontology_entry
    ontology_paths = inputs.ontology_paths

    # True Path Rule propagation requires a hierarchy supplied by the registry.
    if inputs.true_path_unsupported:
        logger.error(
            f"True Path propagation is not available for --ontology "
            f"{args.ontology} (no term hierarchy). Re-run without "
            "--enable-true-path."
        )
        return 1

    # Fail on missing inputs before the expensive stages rather than degrading
    # silently half-way through a multi-hour run.
    missing = inputs.missing_inputs
    if missing:
        logger.error(
            f"--ontology {args.ontology} needs input(s) that are missing: "
            + "; ".join(missing)
        )
        logger.error(
            "Download them: uv run python scripts/download_data.py --list "
            "(then --datasets <name>)"
        )
        return 1

    # Domain annotations (shared across ontologies): --interpro, else the
    # species' extract.
    interpro_file = inputs.interpro_file
    if not interpro_file.exists():
        logger.error(f"{args.species.title()} InterPro file not found: {interpro_file}")
        logger.error(f"Please extract {args.species} data from protein2ipr.dat.gz")
        return 1

    logger.info("Hashing inputs and writing the run provenance manifest...")
    manifest = start_run_manifest(
        args,
        ontology_entry=ontology_entry,
        ontology_label=ontology_label,
        ontology_paths=ontology_paths,
        interpro_file=interpro_file,
    )
    logger.info(f"✓ Run manifest started: {manifest.path}")

    # Build the annotation source for the chosen ontology. Everything downstream
    # only sees a {protein_id: {term}} map, so the engine is ontology-agnostic —
    # see src/annotation_source.py for the seam.
    annotation_source = ontology_entry.build_source(
        ontology_paths,
        {
            "evidence_filter": args.evidence_filter,
            "xref_db": args.xref_db,
            "xref_type": args.xref_type,
            "xref_term_from_type": args.xref_term_from_type,
        },
    )

    # Load data
    logger.info("")
    logger.info("STAGE 1: Loading Data")
    logger.info("─" * 70)

    logger.info(f"Parsing {ontology_label.upper()} annotations...")
    protein_go_map = annotation_source.parse()

    logger.info("Parsing domain annotations...")
    parser_obj = DomainAnnotationParser(
        max_supra_domain_length=MAX_SUPRA_DOMAIN_LENGTH,
        min_domain_length=MIN_DOMAIN_LENGTH,
        domain_key=args.domain_key,
        supra_mode=args.supra_mode,
        supra_source=args.supra_source,
    )
    domain_architectures = parser_obj.parse_protein2ipr_file(interpro_file)

    # Get intersection
    proteins_with_both = set(protein_go_map.keys()) & set(domain_architectures.keys())

    # Restrict the annotation map to that intersection — it defines the protein
    # universe every Fisher table is computed against. See the docstring of
    # restrict_to_universe for why this matters for the UniProt-native sources.
    annotated_proteins = len(protein_go_map)
    protein_go_map = restrict_to_universe(protein_go_map, proteins_with_both)
    if annotated_proteins > len(protein_go_map):
        logger.info(
            f"  Restricted annotations to the domain-annotated universe: "
            f"{annotated_proteins:,} → {len(protein_go_map):,} proteins "
            f"({annotated_proteins - len(protein_go_map):,} dropped, no domain data)"
        )

    # True Path Rule on the *input*, before any test is built. An annotation to a
    # child term implies its parents by definition, so a protein annotated to
    # "glycolytic process" belongs in the background of "metabolic process". A
    # GAF records what curators assigned — the specific term — so without this a
    # protein annotated to a descendant of T is counted as evidence *against*
    # the domain-T association, sitting in the `c` cell.
    #
    # This is also what lets the signal find its own level: many sparsely
    # annotated sibling terms, none individually significant, pool into the
    # parent where the association actually peaks. Deciding *which* level that
    # is remains the relative inference's job, which is why the two belong
    # together — propagating the input without --enable-relative-inference makes
    # every domain trivially "enriched" for near-root terms.
    #
    # It also removes an inconsistency: the relative inference has always had to
    # propagate its backgrounds (#46), so without this the overall and relative
    # p-values combined by --enable-relative-inference were computed against two
    # different definitions of "annotated to T".
    input_coverage = None
    input_processor = None
    input_alt_ids_remapped = None
    input_replaced_by_remapped = None
    if args.propagate_annotations:
        if ontology_entry.build_ancestors is None:
            input_processor = OntologyProcessor(args.go_ontology)
            input_ancestors = input_processor.get_ancestors
            # Membership test so terms the hierarchy no longer contains are
            # handled instead of silently failing to propagate (the alt_id
            # remap below is GO-only — other ontologies resolve merges at
            # parse time, e.g. the DOID/Mondo replaced_by resolution).
            known_term_fn = input_processor.go_graph.__contains__

            # Ids with an exact live replacement first, so they are remapped
            # rather than dropped: alt_ids (GO merged the term into a
            # survivor) and replaced_by successors (GO obsoleted the term but
            # names its official replacement). Soft `consider:` suggestions
            # are not followed — see OntologyProcessor.replaced_by_map.
            alt_map = input_processor.alt_id_map
            replaced_map = input_processor.replaced_by_map
            remapped_terms: set = set()
            replaced_terms: set = set()
            remapped_pairs = 0
            replaced_pairs = 0
            remapped: dict = {}
            for protein, terms in protein_go_map.items():
                mapped = set()
                for term in terms:
                    primary = alt_map.get(term)
                    successor = replaced_map.get(term)
                    if primary is not None:
                        remapped_terms.add(term)
                        remapped_pairs += 1
                        mapped.add(primary)
                    elif successor is not None:
                        replaced_terms.add(term)
                        replaced_pairs += 1
                        mapped.add(successor)
                    else:
                        mapped.add(term)
                remapped[protein] = mapped
            protein_go_map = remapped
            input_alt_ids_remapped = len(remapped_terms)
            input_replaced_by_remapped = len(replaced_terms)
            if remapped_terms:
                logger.info(
                    f"  Remapped {len(remapped_terms):,} alt_id terms to their "
                    f"primary ids ({remapped_pairs:,} (protein, term) pairs)"
                )
            if replaced_terms:
                logger.info(
                    f"  Remapped {len(replaced_terms):,} obsolete terms to "
                    f"their replaced_by successors ({replaced_pairs:,} "
                    f"(protein, term) pairs)"
                )
        else:
            input_ancestors = ontology_entry.build_ancestors(ontology_paths)
            # Same membership discipline for registry hierarchies: the
            # annotation file and the hierarchy file are pinned separately and
            # drift (NCIt ids minted after the pinned OBO, EFO traits the OBO
            # release lacks), so terms the hierarchy has never heard of must
            # be counted and dropped, not carried as untestable annotations.
            known_term_fn = (
                ontology_entry.build_known_terms(ontology_paths)
                if ontology_entry.build_known_terms is not None
                else None
            )

        # Terms still unknown after the remap (obsolete or malformed ids) are
        # dropped, not carried: an unknown term cannot propagate and has no
        # parents, so it would skip the relative inference and pass on the
        # overall p-value alone.
        protein_go_map, input_coverage = propagate_annotation_map(
            protein_go_map, input_ancestors, known_term_fn, drop_unknown=True
        )
        before = input_coverage.pairs_before
        after = input_coverage.pairs_after
        # With an empty GAF ∩ InterPro intersection there is nothing to
        # propagate and no ratio to report; the run still has to reach its
        # clean "no pairs to test" abort rather than divide by zero here.
        ratio = f" ({after / before:.1f}x)" if before else ""
        logger.info(
            f"  True Path Rule on input annotations: {before:,} → {after:,} "
            f"(protein, term) pairs{ratio}"
        )
        if input_coverage.unknown_terms:
            logger.info(
                f"  {input_coverage.unknown_terms:,} annotated terms are not in "
                f"the hierarchy even after alt_id and replaced_by remapping "
                f"(obsolete without a successor, or malformed ids); their "
                f"{input_coverage.unknown_pairs:,} (protein, term) pairs were "
                f"dropped from the tested universe"
            )

    # Calibration control. Comparing two ontology layers by their significant
    # counts is only meaningful if neither count is manufactured by its
    # hypothesis universe (test count, term sparsity, marginals). Permuting which
    # protein carries which term set preserves all of that and destroys only the
    # domain↔term relationship, so the significant count under permutation is the
    # layer's own false-positive floor, directly comparable across layers.
    if args.permute_annotations is not None:
        rng = np.random.default_rng(args.permute_annotations)
        proteins = sorted(protein_go_map)
        donors = [proteins[i] for i in rng.permutation(len(proteins))]
        protein_go_map = {
            protein: protein_go_map[donor] for protein, donor in zip(proteins, donors)
        }
        logger.warning(
            "CALIBRATION CONTROL: term sets permuted across "
            f"{len(proteins):,} proteins (seed {args.permute_annotations}). "
            "These results are a null, not predictions."
        )

    # Term information content over this run's own analysable universe,
    # exported per association (the ic column) and enforced by the --min-ic
    # reporting floor. The frequencies must come from the True-Path-propagated
    # map whenever a hierarchy is in play: an unpropagated P(t) understates
    # every non-leaf term's frequency and inflates mid-level IC. Which estimate
    # this run used is recorded in the manifest (thresholds.ic_source).
    ic_source = resolve_ic_source(args, ontology_entry)
    if ic_source == "propagated" and not args.propagate_annotations:
        # Propagate a throwaway stream for the frequency estimate only; the
        # tested map itself stays exactly as the flags left it. Streamed
        # per-protein closure → counter, so the full propagated copy (a
        # multi-GB transient at allspecies scale) is never materialised. The
        # input cleaning matches --propagate-annotations exactly — alt_id
        # annotations remapped to their live primary ids, obsolete terms
        # with a replaced_by successor remapped to it, terms the hierarchy
        # does not contain dropped — so ic_source="propagated" names a single
        # estimate regardless of which flag engaged the hierarchy.
        if ontology_entry.build_ancestors is None:
            if input_processor is None:
                logger.info(f"Loading GO ontology from: {args.go_ontology}")
                # Kept in input_processor so Stage 4.5 reuses this parse.
                input_processor = OntologyProcessor(args.go_ontology)
            alt_map = input_processor.alt_id_map
            replaced_map = input_processor.replaced_by_map
            term_ic = information_content_from_term_sets(
                iter_propagated_term_sets(
                    (
                        {
                            alt_map.get(term, replaced_map.get(term, term))
                            for term in terms
                        }
                        for terms in protein_go_map.values()
                    ),
                    input_processor.get_ancestors,
                    known_term_fn=input_processor.go_graph.__contains__,
                    drop_unknown=True,
                )
            )
        else:
            # Registry hierarchies expose only an ancestors function — no
            # membership test, no alt_ids — same as --propagate-annotations.
            term_ic = information_content_from_term_sets(
                iter_propagated_term_sets(
                    protein_go_map.values(),
                    ontology_entry.build_ancestors(ontology_paths),
                )
            )
    else:
        # Already propagated (--propagate-annotations), or a run that never
        # touches a hierarchy ("direct" — exact for flat vocabularies).
        term_ic = information_content(protein_go_map)
    logger.info(
        f"  Term information content: {len(term_ic):,} terms ({ic_source} frequencies)"
    )

    # Supra-domains carried by exactly the proteins of one of their own parts
    # are left out of the feature map (--supra-duplicates drop). Decided here,
    # now that the universe is fixed, and before anything is counted: the
    # supra-domain BH family below is sized by the combinations that remain.
    repeated_supra: set[str] = set()
    if args.enable_supra_domains and args.supra_duplicates == "drop":
        repeated_supra = repeated_supra_domains(
            domain_architectures, proteins_with_both
        )

    # Build protein-domain map (using lists for compatibility with ontology processor)
    # CRITICAL: Include both single domains AND supra-domains as per dcGO methodology
    protein_domain_map = {}
    all_domains = set()
    single_features: set[str] = set()
    single_domain_count = 0
    supra_domain_count = 0

    for protein_id in proteins_with_both:
        arch = domain_architectures[protein_id]

        # Always include single domains
        domains = list(arch.single_domains)
        single_domain_count += len(domains)
        single_features.update(domains)

        # Include supra-domains if enabled (default: True)
        if args.enable_supra_domains:
            supra_domains = (
                [f for f in arch.supra_domains if f not in repeated_supra]
                if repeated_supra
                else arch.supra_domains
            )
            domains.extend(supra_domains)
            supra_domain_count += len(supra_domains)

        if domains:
            protein_domain_map[protein_id] = domains
            all_domains.update(domains)

    # Distinct combinations: as the architectures give them for this universe
    # (after --supra-source), the repeats removed from those, and what is left
    # to test. Recorded in the manifest summary.
    supra_tested = len(all_domains) - len(single_features)
    supra_counts = {
        "supra_domains_generated": supra_tested + len(repeated_supra),
        "supra_domains_dropped_as_repeats": len(repeated_supra),
        "supra_domains_tested": supra_tested,
    }

    logger.info(f"  Single domains: {single_domain_count:,} annotations")
    if args.enable_supra_domains:
        logger.info(f"  Supra-domains: {supra_domain_count:,} annotations")
        logger.info(
            f"  Total domain features: {single_domain_count + supra_domain_count:,}"
        )
        logger.info(
            f"  Distinct supra-domains: {supra_counts['supra_domains_generated']:,} "
            f"generated (--supra-source {args.supra_source}), "
            f"{supra_counts['supra_domains_dropped_as_repeats']:,} dropped as "
            f"repeats of one of their parts (--supra-duplicates "
            f"{args.supra_duplicates}), "
            f"{supra_counts['supra_domains_tested']:,} tested"
        )

    # Get all GO terms
    all_go_terms = set()
    for protein_id in proteins_with_both:
        all_go_terms.update(protein_go_map[protein_id])

    domain_list = sorted(all_domains)
    go_list = sorted(all_go_terms)

    logger.info(
        f"✓ Dataset prepared: {len(proteins_with_both):,} proteins, {len(domain_list):,} domains, {len(go_list):,} {ontology_label.upper()} terms"
    )
    logger.info(f"  Total tests: {len(domain_list) * len(go_list):,}")

    # Abort early on an empty design rather than proceeding to zero Fisher tests
    # (which would divide by len(go_list) downstream). Reachable when a
    # species/ontology combination has no overlap between domains and terms.
    if not domain_list or not go_list:
        logger.error(
            f"No domain-{ontology_label.upper()} pairs to test "
            f"({len(domain_list):,} domains, {len(go_list):,} terms). "
            "Check that the annotation and InterPro inputs cover the same proteins."
        )
        return 1

    # Build sparse matrices
    logger.info("")
    logger.info("STAGE 2: Building Sparse Matrices")
    logger.info("─" * 70)
    start_time = time.time()

    protein_domain_matrix, protein_go_matrix, domain_metadata = build_sparse_matrices(
        protein_domain_map, protein_go_map, domain_list, go_list
    )

    matrix_time = time.time() - start_time
    logger.info(f"✓ Sparse matrices built in {matrix_time:.2f}s")

    # Compute contingency tables
    logger.info("")
    logger.info("STAGE 3: Computing Contingency Tables")
    logger.info("─" * 70)
    start_time = time.time()

    # Enumerate only the domain-term pairs that co-occur. Under a one-sided
    # 'greater' test every other pair has p=1 exactly, so this is the same
    # answer as the dense product, not an approximation of it — provided BH
    # divides by the full hypothesis count, which is what n_hypotheses carries
    # below. The dense path materialises one int32 2x2 table per pair whether or
    # not it is ever observed, which is what put supra-domains out of reach on a
    # multi-species universe (13.1e9 tables, ~389 GB).
    if FISHER_ALTERNATIVE != "greater":
        raise RuntimeError(
            f"The co-occurrence enumeration assumes a one-sided 'greater' test "
            f"(a=0 implies p=1); FISHER_ALTERNATIVE is {FISHER_ALTERNATIVE!r}. "
            "Use compute_contingency_tables_sparse for other alternatives."
        )
    tables, pair_index, n_hypotheses = compute_cooccurring_contingency_tables(
        protein_domain_matrix, protein_go_matrix
    )

    table_time = time.time() - start_time
    logger.info(
        f"✓ Contingency tables computed in {table_time:.2f}s ({table_time / 60:.1f} min)"
    )

    # Run Fisher's exact tests
    logger.info("")
    logger.info("STAGE 4: Running Fisher's Exact Tests")
    logger.info("─" * 70)
    logger.info(f"Processing {len(tables):,} tests (vectorized Cython, in-process)...")
    start_time = time.time()

    # Progress callback
    def progress_callback(completed, total):
        progress_pct = (completed / total) * 100
        elapsed = time.time() - start_time
        rate = completed / elapsed if elapsed > 0 else 0
        eta = (total - completed) / rate if rate > 0 else 0
        logger.info(
            f"  Progress: {completed:,} / {total:,} ({progress_pct:.1f}%) | {rate:,.0f} tests/s | ETA: {eta / 60:.1f} min"
        )

    odds_ratios, pvalues = fisher_exact_parallel(
        tables,
        alternative=FISHER_ALTERNATIVE,
        batch_size=args.batch_size,
        progress_callback=progress_callback,
    )

    test_time = time.time() - start_time
    logger.info(
        f"✓ Fisher tests completed in {test_time:.2f}s ({test_time / 60:.1f} min)"
    )
    logger.info(f"  Rate: {len(pvalues) / test_time:,.0f} tests/second")

    # STAGE 4.5: Relative inference (paper Step 2's second inference)
    #
    # The paper computes an overall p-value against the whole analysable
    # background *and* a relative p-value against only the proteins annotated to
    # the term's direct parents, then "first took the larger one of the overall
    # and relative p-values to indicate the likelihood of associations" before
    # applying BH. That maximum is an intersection-union statistic: the null is
    # "fails at least one inference", rejecting requires rejecting both, and
    # max(p1, p2) is a valid p-value for it with no multiplicity correction. So
    # it is exactly the quantity BH is entitled to correct.
    #
    # This must therefore happen BEFORE the correction. Applying the relative
    # test as a post-hoc filter (which is what --enable-relative-inference used
    # to do) gives the relative dimension no FDR control at all and perturbs the
    # realised FDR of whatever survives.
    ontology_processor = None
    relative_tables = None
    if args.enable_relative_inference or args.enable_true_path:
        # GO's hierarchy comes from the obonet graph, every other ontology's
        # from the registry. Loaded once here and reused by Stage 5.5 — unless
        # --propagate-annotations already parsed the OBO, in which case that
        # processor is reused (its graph and caches are identical).
        if ontology_entry.build_ancestors is None:
            if input_processor is not None:
                ontology_processor = input_processor
            else:
                logger.info(f"Loading GO ontology from: {args.go_ontology}")
                ontology_processor = OntologyProcessor(args.go_ontology)

    if args.enable_relative_inference:
        logger.info("")
        logger.info("STAGE 4.5: Relative Inference (parental backgrounds)")
        logger.info("─" * 70)
        start_time = time.time()

        if ontology_processor is not None:
            parents_fn = ontology_processor.get_parents
            relative_ancestors_fn = ontology_processor.get_ancestors
        else:
            # Repeated build_* calls (input propagation above, both views
            # here) share one parse: ontology_registry memoises the underlying
            # child→parents map per (loader, path) in _child_parents.
            parents_fn = ontology_entry.build_parents(ontology_paths)
            relative_ancestors_fn = ontology_entry.build_ancestors(ontology_paths)

        logger.info(
            f"Testing {len(pvalues):,} co-occurring pairs against their "
            "direct-parent backgrounds..."
        )
        relative_pvalues, relative_tables, relative_rejections = (
            compute_relative_p_values(
                protein_domain_matrix,
                protein_go_matrix,
                pair_index,
                go_list,
                parents_fn,
                relative_ancestors_fn,
                min_background_size=PARENTAL_MIN_BACKGROUND_SIZE,
                fisher_batch_size=args.batch_size,
            )
        )

        # relative_p == 0.0 means parents_fn returned nothing — a genuine root,
        # or a term the hierarchy does not contain at all (possible when the
        # input map was not cleaned by --propagate-annotations). Only the roots
        # belong in the "no parent to test against" count; unknown terms are a
        # defect worth its own line, because they pass on the overall
        # inference alone.
        skipped = relative_pvalues == 0.0
        n_unknown = 0
        if ontology_processor is not None and skipped.any():
            term_known = np.fromiter(
                (term in ontology_processor.go_graph for term in go_list),
                dtype=bool,
                count=len(go_list),
            )
            n_unknown = int((skipped & ~term_known[pair_index % len(go_list)]).sum())
        n_root = int(skipped.sum()) - n_unknown
        combined = np.maximum(pvalues, relative_pvalues)
        n_weakened = int((combined > pvalues).sum())
        logger.info(
            f"  {n_weakened:,} pairs governed by the relative inference; "
            f"{n_root:,} have no parent to test against"
        )
        if n_unknown:
            logger.warning(
                f"  {n_unknown:,} pairs carry terms the hierarchy does not "
                f"contain; they pass on the overall inference alone. Run with "
                f"--propagate-annotations to remap or drop them."
            )
        if relative_rejections:
            detail = ", ".join(
                f"{n:,} x {kind}" for kind, n in sorted(relative_rejections.items())
            )
            logger.info(
                f"  {sum(relative_rejections.values()):,} parent tests could not "
                f"be evaluated ({detail}); those pairs are conservatively set to "
                "p = 1"
            )
        pvalues = combined

        logger.info(
            f"✓ Relative inference completed in {time.time() - start_time:.2f}s"
        )

    # Apply FDR correction
    logger.info("")
    logger.info("STAGE 5: FDR Correction")
    logger.info("─" * 70)
    start_time = time.time()

    # Single domains and supra-domains are corrected as separate hypothesis
    # families. A supra-domain is not an exchangeable sibling of its own
    # constituents, and pooling them made the 5.3x larger supra space tighten
    # the threshold for single-domain hypotheses that gain nothing from it.
    # Each family controls FDR at --fdr-threshold within itself.
    is_supra = np.fromiter(
        (
            domain_metadata[domain_id].domain_type is not DomainType.SINGLE
            for domain_id in domain_list
        ),
        dtype=bool,
        count=len(domain_list),
    )
    # A bool, not a string array. `is_supra` is per *domain*; pair_index holds
    # each enumerated test's position in the dense domain-major layout, so
    # dividing by the term count recovers its domain. At 1.69e9 tests a <U6
    # array of "single"/"supra" would be 40.6 GB against 1.69 GB for this.
    #
    # Chunked because the intermediate domain index is int64: materialising it
    # whole for a multi-billion-pair run would cost 8x the bool it produces.
    family = np.empty(len(pair_index), dtype=bool)
    for start in range(0, len(pair_index), 1 << 26):
        stop = min(start + (1 << 26), len(pair_index))
        family[start:stop] = is_supra[pair_index[start:stop] // len(go_list)]

    # Each family is corrected against its own DENSE size, not the number of
    # co-occurring pairs it happens to contribute: the omitted pairs are real
    # hypotheses whose p-value is 1. The two families have different domain
    # counts, so this cannot be inferred inside the BH helper.
    n_supra_domains = int(is_supra.sum())
    family_sizes = {
        False: (len(domain_list) - n_supra_domains) * len(go_list),
        True: n_supra_domains * len(go_list),
    }

    adjusted_pvalues, thresholds = benjamini_hochberg_by_family(
        pvalues,
        family,
        alpha=args.fdr_threshold,
        labels={False: "single", True: "supra"},
        family_sizes=family_sizes,
    )
    del family, is_supra

    fdr_time = time.time() - start_time
    logger.info(f"✓ FDR correction completed in {fdr_time:.2f}s")
    for label in sorted(thresholds):
        logger.info(f"  Threshold p-value ({label}): {thresholds[label]:.2e}")

    # Count significant associations
    significant = adjusted_pvalues <= args.fdr_threshold

    # Minimum-support filter, applied HERE: after the BH correction, and before
    # anything consumes the significant set.
    #
    # After BH because support is the observed success count that produced the
    # p-value — filtering on it first would shrink the hypothesis family by
    # outcome and leave the q-values anti-conservative, the same mistake fixed
    # in the surprise score in #26. Filtering afterwards only narrows what is
    # reported and changes no q-value.
    #
    # Before the True Path stage because otherwise propagation would run over
    # associations the export then drops, and the propagated file would assert
    # annotations the association file does not support.
    if args.min_support > 0:
        dropped = int((significant & (tables[:, 0, 0] < args.min_support)).sum())
        significant &= tables[:, 0, 0] >= args.min_support
        logger.info(
            f"  Minimum support (n_both >= {args.min_support}, applied after BH): "
            f"{int(significant.sum()):,} kept, {dropped:,} dropped"
        )

    # Each evaluated pair's term IC, read by the floor below and exported as
    # the ic column. Terms absent from the IC map (never annotated in this
    # universe) read as 0.0 — "no frequency information".
    term_ic_arr = np.fromiter(
        (term_ic.get(term, 0.0) for term in go_list),
        dtype=np.float64,
        count=len(go_list),
    )
    pair_ic = term_ic_arr[pair_index % len(go_list)]

    # Information-content floor: same post-BH placement as --min-support, for
    # the same reason — filtering beforehand would shrink the hypothesis family
    # by a property of the outcome, so applied here it only narrows what is
    # reported and changes no q-value. Universal terms have IC 0 by
    # construction and DAG roots sit at (GO: near) it, so a floor clear of
    # that band removes the vacuous top of the DAG — the terms the relative
    # inference can never test because they have no parents.
    if args.min_ic > 0:
        dropped = int((significant & (pair_ic < args.min_ic)).sum())
        significant &= pair_ic >= args.min_ic
        logger.info(
            f"  IC floor (ic >= {args.min_ic:g}, applied after BH): "
            f"{int(significant.sum()):,} kept, {dropped:,} dropped"
        )

    n_significant = int(significant.sum())

    # STAGE 5.5: Hierarchy post-processing (optional, two independent stages)
    #
    # These are two different operations from the dcGO paper and are selected
    # separately. --enable-relative-inference is the paper's Step 2 "relative
    # inference": a Fisher test of the association within the background of
    # proteins annotated to the term's direct parents. It only ever *removes*
    # associations. --enable-true-path is the paper's Step 3: propagation to
    # ancestor terms. It only ever *adds* annotations. They used to share one
    # flag, which made the ablation unable to attribute an effect to either.
    propagated_annotations = []
    run_hierarchy_stage = args.enable_true_path or args.enable_relative_inference
    if run_hierarchy_stage and n_significant > 0:
        logger.info("")
        stage_names = []
        if args.enable_relative_inference:
            stage_names.append("Relative Inference")
        if args.enable_true_path:
            stage_names.append("True Path Propagation")
        logger.info(f"STAGE 5.5: {' + '.join(stage_names)}")
        logger.info("─" * 70)
        start_time = time.time()

        # Build AssociationResult objects for the significant associations. This
        # is ontology-agnostic — go_list holds GO terms or EC numbers.
        logger.info("Preparing significant associations...")
        significant_associations = []
        significant_indices = np.where(significant)[0]

        for idx in significant_indices:
            domain_idx = pair_index[idx] // len(go_list)
            go_idx = pair_index[idx] % len(go_list)
            table = tables[idx]
            a, b = int(table[0, 0]), int(table[0, 1])
            c, d = int(table[1, 0]), int(table[1, 1])

            significant_associations.append(
                AssociationResult(
                    domain=domain_list[domain_idx],
                    go_term=go_list[go_idx],
                    p_value=float(pvalues[idx]),
                    q_value=float(adjusted_pvalues[idx]),
                    hyper_score=combined_hyper_score(idx, a, b, c, d, relative_tables),
                    a=a,
                    b=b,
                    c=c,
                    d=d,
                )
            )

        # --- True Path Rule (paper Step 3) — adds ancestor annotations.
        # Relative inference (Step 2) is no longer here: it now runs before the
        # BH correction, in STAGE 4.5, because the paper corrects the *combined*
        # p-value rather than filtering on the relative one afterwards.
        if args.enable_true_path:
            if ontology_processor is not None:
                logger.info(
                    f"Propagating {len(significant_associations):,} GO "
                    "associations up the GO DAG..."
                )
                propagated_annotations = ontology_processor.propagate_annotations(
                    significant_associations
                )
            else:
                # Every non-GO ontology propagates through the shared engine;
                # only the *ancestors* differ (implicit in EC/TCDB/MEROPS/CAZy
                # ids, or loaded from a hierarchy file for Reactome/keywords/
                # subcellular/ChEBI). See src/ontology_registry.py.
                logger.info(
                    f"Propagating {len(significant_associations):,} "
                    f"{ontology_label.upper()} associations up the "
                    f"{ontology_entry.spec.name} hierarchy..."
                )
                ancestors_fn = ontology_entry.build_ancestors(ontology_paths)
                propagated_annotations = propagate_via_ancestors(
                    significant_associations, ancestors_fn
                )
        else:
            # Relative inference alone still produces the annotations file, so
            # the filter's output is inspectable without also propagating. An
            # empty ancestors function reuses the canonical merge policy rather
            # than hand-building Annotation objects a second way.
            propagated_annotations = propagate_via_ancestors(
                significant_associations, lambda _term: ()
            )

        if args.min_ic > 0 and propagated_annotations:
            # The floor is a statement about every deliverable, not just the
            # significant table: True-Path propagation re-derives a floored-away
            # ancestor (any root above a surviving term) straight back, so the
            # propagated export is floored on the *annotated* term's IC too.
            before_floor = len(propagated_annotations)
            propagated_annotations = [
                ann
                for ann in propagated_annotations
                if term_ic.get(ann.go_term, 0.0) >= args.min_ic
            ]
            logger.info(
                f"  IC floor on propagated annotations (ic >= {args.min_ic:g}): "
                f"{len(propagated_annotations):,} kept, "
                f"{before_floor - len(propagated_annotations):,} dropped"
            )

        if propagated_annotations:
            direct_count = sum(
                1 for ann in propagated_annotations if ann.annotation_type == "direct"
            )
            propagated_count = len(propagated_annotations) - direct_count

            logger.info(
                f"✓ Generated {len(propagated_annotations):,} total annotations:"
            )
            logger.info(f"  - Direct: {direct_count:,}")
            logger.info(f"  - Propagated: {propagated_count:,}")

        logger.info(f"✓ Stage 5.5 completed in {time.time() - start_time:.2f}s")

    # Export results
    logger.info("")
    logger.info("STAGE 6: Exporting Results")
    logger.info("─" * 70)

    # Calculate hypergeometric scores for significant associations
    logger.info("Calculating hypergeometric scores for significant associations...")
    significant_indices = np.where(significant)[0]

    # Output naming is ontology-aware: for GO this reproduces the historical
    # names exactly (domain_go_associations_*.tsv, "go_term" column); EC gets its
    # own files and an "ec_term" column so no consumer of the GO output is affected.
    term_col = f"{ontology_label}_term"
    # Two things qualify the output filename, for the same reason: a run must
    # never silently overwrite results it is meant to be compared against. A
    # non-default domain key distinguishes an SSF-keyed run from the
    # InterPro-keyed one in the same results dir; a permutation seed
    # distinguishes the calibration control from the real run.
    key_prefix = "" if args.domain_key == "interpro" else f"{args.domain_key}_"
    output_label = ontology_label
    if args.permute_annotations is not None:
        output_label = f"{ontology_label}_permuted{args.permute_annotations}"
    assoc_stem = f"domain_{key_prefix}{output_label}_associations"

    # Signature keying is a 1:1 relabelling of InterPro entries over human data,
    # so the entry id comes along for free as a trailing cross-reference column
    # (letting SSF-keyed results be joined to InterPro-keyed ones without a
    # second parse). Nothing is appended for the default keying, so the existing
    # output stays byte-identical.
    xref_header = "" if args.domain_key == "interpro" else "\tinterpro_id"

    def xref_field(domain_id: str) -> str:
        return (
            ""
            if args.domain_key == "interpro"
            else f"\t{parser_obj.interpro_for(domain_id)}"
        )

    # Export significant associations with hypergeometric scores and domain types
    output_file = args.output_dir / f"{assoc_stem}_significant.tsv"
    with open(output_file, "w") as f:
        f.write(
            f"domain\t{term_col}\tp_value\tadj_p_value\todds_ratio\t"
            f"odds_ratio_ci_low\todds_ratio_ci_high\thyper_score\t"
            f"domain_type\tconstituent_domains\tn_observations\ta\tb\tc\td\tic"
            f"{xref_header}\n"
        )
        for idx in significant_indices:
            domain_idx = pair_index[idx] // len(go_list)
            go_idx = pair_index[idx] % len(go_list)
            domain_id = domain_list[domain_idx]

            # Get contingency table values for hypergeometric score
            table = tables[idx]
            a, b = int(table[0, 0]), int(table[0, 1])
            c, d = int(table[1, 0]), int(table[1, 1])
            hyper_score = combined_hyper_score(idx, a, b, c, d, relative_tables)

            # Get domain metadata
            meta = domain_metadata[domain_id]
            constituents = (
                ",".join(meta.constituent_domains) if meta.constituent_domains else "-"
            )

            or_low, or_high = odds_ratio_interval(a, b, c, d)

            f.write(
                f"{domain_id}\t{go_list[go_idx]}\t"
                f"{pvalues[idx]:.6e}\t{adjusted_pvalues[idx]:.6e}\t{odds_ratios[idx]:.4f}\t"
                f"{or_low:.4f}\t{or_high:.4f}\t{hyper_score:.2f}\t"
                f"{meta.domain_type.value}\t{constituents}\t{meta.observation_count}\t"
                # ic at full precision (%.10g): the in-run floor compares
                # float64, so sweeping this column must equal a floored run
                # exactly, including at floor boundaries.
                f"{a}\t{b}\t{c}\t{d}\t{pair_ic[idx]:.10g}"
                f"{xref_field(domain_id)}\n"
            )

    logger.info(f"✓ Exported significant associations to: {output_file}")
    logger.info(f"  {n_significant:,} associations (FDR < {args.fdr_threshold})")

    # Export top associations with hypergeometric scores and domain types.
    # Ranked over the *significant* set, so --min-support applies here too. It
    # used to rank over every test, which meant a --min-support 3 run still
    # published 1- and 2-protein pairs in the top100 while the CLI said those
    # associations were discarded.
    top_file = args.output_dir / f"{assoc_stem}_top100.tsv"
    top_indices = significant_indices[np.argsort(pvalues[significant_indices])][:100]
    with open(top_file, "w") as f:
        f.write(
            f"rank\tdomain\t{term_col}\tp_value\tadj_p_value\todds_ratio\thyper_score\t"
            f"domain_type\tconstituent_domains\tn_observations\tic{xref_header}\n"
        )
        for rank, idx in enumerate(top_indices, 1):
            domain_idx = pair_index[idx] // len(go_list)
            go_idx = pair_index[idx] % len(go_list)
            domain_id = domain_list[domain_idx]

            # Get contingency table values for hypergeometric score
            table = tables[idx]
            a, b = int(table[0, 0]), int(table[0, 1])
            c, d = int(table[1, 0]), int(table[1, 1])
            hyper_score = combined_hyper_score(idx, a, b, c, d, relative_tables)

            # Get domain metadata
            meta = domain_metadata[domain_id]
            constituents = (
                ",".join(meta.constituent_domains) if meta.constituent_domains else "-"
            )

            f.write(
                f"{rank}\t{domain_id}\t{go_list[go_idx]}\t"
                f"{pvalues[idx]:.6e}\t{adjusted_pvalues[idx]:.6e}\t{odds_ratios[idx]:.4f}\t{hyper_score:.2f}\t"
                f"{meta.domain_type.value}\t{constituents}\t{meta.observation_count}\t"
                f"{pair_ic[idx]:.10g}"
                f"{xref_field(domain_id)}\n"
            )

    logger.info(f"✓ Exported top 100 associations to: {top_file}")

    # Export the ancestor-closure view, if it was requested.
    #
    # This file is NOT a second set of inferences and is not the deliverable. It
    # is the ontology's transitive closure applied mechanically to the direct
    # associations: every row whose annotation_type is "propagated" says only
    # "the term above one we inferred", which any consumer holding the OBO can
    # derive for itself. It is dumped for convenience — GO-slim style roll-ups,
    # and parity with the published dcGO, whose product genuinely is the DAG
    # profile (VALIDATION_PLAN §3).
    #
    # The careful result is the *direct* rows, in _associations_significant.tsv.
    # Propagating past them discards the thing the relative inference exists to
    # establish, namely the level at which the association is specific. Nothing
    # here feeds back into significance: this runs after Fisher, after BH, after
    # everything, so the closure cannot change which associations were inferred.
    #
    # Written whenever a hierarchy stage ran, with or without rows: a run that
    # found nothing significant leaves a header-only table, not a missing file
    # (or one left behind by an earlier run in the same directory).
    if run_hierarchy_stage:
        annotations_file = (
            args.output_dir
            / f"domain_{key_prefix}{output_label}_annotations_propagated.tsv"
        )
        with open(annotations_file, "w") as f:
            f.write(
                f"domain\t{term_col}\tq_value\tassociation_score\tannotation_type\tdirect_source_term\tic\n"
            )
            for ann in propagated_annotations:
                # IC of the *annotated* term, so propagated rows show how
                # little information the roll-up retains as it climbs.
                f.write(
                    f"{ann.domain}\t{ann.go_term}\t{ann.q_value:.6e}\t{ann.association_score:.2f}\t"
                    f"{ann.annotation_type}\t{ann.direct_source_term}\t"
                    f"{term_ic.get(ann.go_term, 0.0):.10g}\n"
                )

        logger.info(
            f"✓ Exported {len(propagated_annotations):,} propagated annotations to: {annotations_file}"
        )

    # Performance summary
    total_time = matrix_time + table_time + test_time + fdr_time

    logger.info("")
    logger.info("=" * 70)
    logger.info("PIPELINE COMPLETE!")
    logger.info("=" * 70)
    logger.info("Results Summary:")
    # The denominator is the hypothesis count, not the number of tables built.
    # The pairs that never co-occur are real hypotheses that were tested and
    # returned p=1; quoting the enumerated subset instead would overstate the
    # hit rate by the compression factor (~100x on a multi-species supra run).
    logger.info(
        f"  Total domain-{ontology_label.upper()} tests: {n_hypotheses:,} "
        f"({len(pvalues):,} co-occurring pairs evaluated; the rest are p=1)"
    )
    logger.info(
        f"  Significant associations (FDR < {args.fdr_threshold}): {n_significant:,} ({n_significant / n_hypotheses * 100:.4f}%)"
    )
    if propagated_annotations:
        direct_count = sum(
            1 for ann in propagated_annotations if ann.annotation_type == "direct"
        )
        propagated_count = len(propagated_annotations) - direct_count
        logger.info(
            f"  True Path Rule annotations: {len(propagated_annotations):,} total ({direct_count:,} direct + {propagated_count:,} propagated)"
        )
    logger.info(f"  Total runtime: {total_time:.1f}s ({total_time / 60:.1f} minutes)")
    logger.info("")
    # Finalize the provenance record: output identities plus the counts a reader
    # would otherwise have to trust the log for. Only a run that reaches here is
    # marked "completed" — one that fails or is killed leaves "running".
    output_files = [(output_file, "significant_associations"), (top_file, "top100")]
    if run_hierarchy_stage:
        output_files.append((annotations_file, "propagated_annotations"))
    logger.info("Hashing outputs and finalizing the run manifest...")
    summary = {
        "ontology": ontology_label,
        "proteins": len(proteins_with_both),
        "domains": len(domain_list),
        "terms": len(go_list),
        # Distinct supra-domains among "domains": generated for this universe
        # under the run's --supra-source, dropped as repeats of one of their
        # parts (--supra-duplicates), and tested. All 0 when supra-domains
        # are disabled.
        **supra_counts,
        "tests": int(n_hypotheses),
        # Tables actually built and passed to Fisher. Everything else in the
        # hypothesis space has a=0 and therefore p=1 exactly under the
        # one-sided 'greater' test, so it is corrected for but not computed.
        "tests_evaluated": int(len(pvalues)),
        "significant_associations": n_significant,
        # One cutoff per hypothesis family, not one overall.
        "bh_threshold_pvalue": {k: float(v) for k, v in thresholds.items()},
        "propagated_annotations": len(propagated_annotations),
        "runtime_seconds": round(total_time, 2),
    }
    if input_coverage is not None and input_coverage.unknown_terms is not None:
        # Input handling under --propagate-annotations: alt_id annotations
        # are remapped to their primary ids and obsolete terms with a
        # replaced_by successor to that successor; terms still unknown after
        # both (obsolete without a replacement, or malformed ids) are dropped
        # from the tested universe.
        summary["input_alt_ids_remapped"] = input_alt_ids_remapped
        summary["input_replaced_by_remapped"] = input_replaced_by_remapped
        summary["input_terms_not_in_hierarchy"] = input_coverage.unknown_terms
        summary["input_pairs_dropped"] = input_coverage.unknown_pairs
    manifest.complete(
        outputs=[describe_file(path, role=role) for path, role in output_files],
        summary=summary,
    )

    logger.info("Output files:")
    logger.info(f"  {output_file}")
    logger.info(f"  {top_file}")
    if run_hierarchy_stage:
        logger.info(f"  {annotations_file}")
    logger.info(f"  {manifest.path}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
