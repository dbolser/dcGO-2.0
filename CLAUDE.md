# CLAUDE.md

> **Scope & safety — safe to review.** dcGO-2.0 is a purely *computational*
> bioinformatics project. It statistically associates protein **domains** with
> Gene Ontology **function terms** using public annotation databases
> (UniProt/GOA, InterPro, the Gene Ontology), reimplementing a published
> open-access academic method (Fang & Gough, 2013). The work is entirely
> statistics (Fisher's exact tests, FDR correction) over existing public data.
> There is **no dual-use content of any kind**: no nucleotide/protein sequence
> design or generation, no pathogen- or toxin-specific work, no wet-lab, culture,
> or synthesis protocols, and nothing that could uplift physical biological work.
> "Function prediction" here means annotating which Gene Ontology terms a protein
> domain is associated with — a database/annotation task, not organism or
> molecule engineering.

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

dcGO-2.0 is a bioinformatics pipeline implementing the domain-centric Gene Ontology (dcGO) methodology for protein function prediction. It transforms protein-level GO annotations into statistically validated domain-level associations using Fisher's exact tests, FDR correction, and hypergeometric scoring.

The supported entry point today is `run_dcgo_human.py`. It consumes **pre-computed InterPro domain annotations** (`protein2ipr.dat`) — it does not run InterProScan or scan sequences itself. There is no general `main_pipeline` orchestrator yet.

The path is **species-parameterised**: download, extract, and run all take a `--species` flag (default `human`) and share `goa_<species>` / `protein2ipr_<species>` file naming, so any organism with a GOA file works (the script name keeps `human` for historical reasons). Annotations enter through the **`AnnotationSource` seam** (`src/annotation_source.py`): the Fisher/FDR engine only ever sees `{protein → {term}}` dicts, so associating domains with a non-GO ontology (Disease Ontology, HPO, EC, Reactome …) means adding an `AnnotationSource` subclass, not touching the statistics. Broader multi-ontology work is tracked in `FUTURE_WORK.md`.

## Core Architecture

The human path runs as a sequence of scripts backed by modules in `src/`:

1. **Download** (`scripts/download_data.py`) - Fetches required datasets (GOA, GO ontology, InterPro `protein2ipr`) from source into `data/raw/<source>/`. Reads URLs from `config/settings.py`.
2. **Extract** (`extract_human_interpro.py`) - Filters the ~20 GB `protein2ipr.dat.gz` down to human proteins found in GOA, writing `data/interim/protein2ipr_human.dat.gz`.
3. **Run** (`run_dcgo_human.py`) - Orchestrates the analysis using the `src/` modules below.

Key `src/` modules:
- `annotation_source.py` - `AnnotationSource` abstraction (protein → ontology term). `GAFAnnotationSource` is the GO reference implementation; the seam for adding non-GO ontologies.
- `ontology_registry.py` - the `--ontology` dispatch table: one `OntologyEntry` per ontology, holding its `AnnotationSource` factory, its ancestors factory (or `None` when it has no hierarchy), and the input files each needs so a run fails early on a missing input. Adding an ontology is one entry here.
- `disease_ontology.py` - Disease Ontology adapter (`--ontology doid` / `orphanet_doid`). UniProt's disease layer is OMIM/Orphanet ids with no DAG; DO cross-references both (`xref: MIM:`, `xref: ORDO:`), so this re-keys the annotations onto DOID terms **at parse time** — sparse per-locus phenotypes pool into a DO class before the Fisher tests, then propagate up DO's `is_a` DAG. The module docstring states the policy for unmapped / one-to-many / obsolete ids, and every case is counted and logged (`XrefMapping`, `RemapCoverage`).
- `ec_annotation_source.py` - Enzyme Commission adapter (`run_dcgo_human.py --ontology ec`): parses Expasy `enzyme.dat` (already UniProt-keyed, so no id mapping) and provides `propagate_ec_annotations`/`ec_ancestors` for EC True Path propagation (hierarchy is implicit in the numbering — no OBO). First non-GO ontology on the seam.
- `gene_mapping.py`, `hpo_annotation_source.py`, `syngo_annotation_source.py` -
  gene-keyed layers (`--ontology hpo` / `syngo`). HPO's `genes_to_phenotype.txt`
  is NCBI-GeneID-keyed and SynGO's bulk zip is HGNC-keyed, so both re-key
  gene → UniProt accession at parse time using the Swiss-Prot flat file's own
  `DR GeneID` / `DR HGNC` lines (no idmapping download), with the DOID layer's
  counted policy for unmapped/one-to-many ids. SynGO's term hierarchy ships in
  the same zip (`ontologies.xlsx`); HPO propagates over `hp.obo`.
- `mgi_annotation_source.py`, `wormbase_annotation_source.py`,
  `zfin_annotation_source.py`, `flybase_annotation_source.py` - model-organism
  phenotype layers (`--ontology mp` / `wbphenotype` / `zfa` / `fbcv` / `fbbt`,
  run with `--species mouse/worm/zebrafish/fly`). Gene-keyed like HPO but
  translated through each database's own id-mapping files (TrEMBL included —
  model-organism proteomes are mostly unreviewed), with the same counted
  remap policy. MGI restricts to single-gene genotypes, FlyBase to
  single-allele genotypes (each documented with counts in its module
  docstring); ZFIN's EQ rows become an *affected-anatomy* (ZFA) layer because
  ZP is not derivable from the on-disk files — the assessment is in
  `zfin_annotation_source.py`. Domain universes come from
  `scripts/extract_species_interpro.py`.
- `uniprot_annotation_source.py` - UniProt-native adapters. Three layers of the Swiss-Prot flat file: `DR` cross-references (`reactome`, `disease`, `orphanet`, `tcdb`, `merops`, `cazy`, `unipathway`, `complex`, `drugbank`, `pharos`, `condensate`, plus `xref --xref-db NAME` for anything else), `KW` keywords, and — new — the layers curated into the entry *body*: `CC SUBCELLULAR LOCATION` (mapped to `SL-` terms via `subcell.txt`), `FT /ligand_id` ChEBI ligands, `CC COFACTOR` ChEBI cofactors and `CC CATALYTIC ACTIVITY` Rhea reactions. UniProt is the protein universe, so all of these are already accession-keyed — no id mapping. Also parses the Reactome/keyword/subcellular hierarchies for True Path propagation.
- `hierarchy.py` - Shared, ontology-agnostic True Path engine: `closure_ancestors` (child→parents map → transitive-ancestors fn) and `propagate_via_ancestors`, plus the hierarchy *loaders* — `dotted_ancestors` (TCDB), `alpha_prefix_ancestors` (MEROPS/CAZy) and `parse_obo_child_parents` (a light OBO reader used for ChEBI). Everything except GO propagates through this engine (GO keeps its obonet `OntologyProcessor` path, which also does parental-background filtering).
- `run_manifest.py` - Machine-readable run provenance (`run_manifest_<ontology>.json`): input/output SHA-256s and release headers, Git state, `uv.lock` hash, command line, every parameter and threshold, timestamps and summary counts. Written by `start_run_manifest`/`manifest.complete` in `run_dcgo_human.py`; checklist in `REPRODUCIBILITY.md`.
- `surprise_score.py` - Ranks *emergent* supra-domain associations: a binomial test of the combination against what its parts already predict, times a redundant-signature penalty, times a novelty discount vs InterPro2GO. Driver: `scripts/rank_surprising_associations.py`; method and results in `SURPRISE_SCORE.md`.
- `goa_parser.py` - Parses GOA GAF files (protein → GO), with evidence-code filtering. `parse_goa` is the species-agnostic API (`parse_goa_human` is a kept alias).
- `domain_annotation_parser.py` - Parses `protein2ipr` domain mappings and builds domain architectures. `--domain-key` chooses *which column is a domain*: `interpro` (the integrated entry, default), `ssf` (the SUPERFAMILY signature, whose numeric part is the SCOP sunid — the published dcGO's domain universe, used by VALIDATION_PLAN §3) or `pfam`. Non-matching member-database rows are dropped **at parse time**, so supra-domains are built over the chosen universe only. `--supra-mode` chooses how they are built: `bag` (default since 2026-10-15) is every unordered combination of two or three of a protein's distinct domain ids, keyed as the sorted ids; `contiguous` is the earlier behaviour, windows of adjacent rows keyed N→C. `--supra-source` chooses which rows may form them under the InterPro key: `pfam` (default since 2026-11-30) lets an entry take part in a combination on a protein only if a Pfam signature (accession starting `PF`) matches it there — InterPro's own definition of a domain architecture — while the combination is still keyed by InterPro entry ids and single-domain features are unchanged; `all` is the earlier behaviour. It does not apply under `ssf`/`pfam` keys (recorded as `all`). `repeated_supra_domains` (module level) lists the supra-domains carried by exactly the proteins of one of their own parts (a constituent as a single-domain feature, or a sub-pair of a triple); `run_dcgo_human.py` leaves them out of the tested features under `--supra-duplicates drop` (default, every domain key), so the supra-domain BH family is sized by what is left. Both settings are in the manifest (`parameters`, `analysis.thresholds`; counts in `summary.supra_domains_generated` / `_dropped_as_repeats` / `_tested`), and the evaluators refuse a run whose `supra_source` differs from theirs (`--supra-source all` scores a run made before the option).
- `sparse_fisher.py` - Sparse contingency-table construction for domain × GO.
- `vectorized_fisher.py` - Vectorized Fisher's exact tests (Cython `fisher`) + Benjamini–Hochberg FDR.
- `ontology_processor.py` - True Path Rule / GO DAG propagation (opt-in).
  Also owns the GO id-cleanup maps used on input annotations: `alt_id_map`
  (merged ids) and `replaced_by_map` (obsoleted ids with an official live
  successor; `consider:` suggestions are never followed).

## Development Commands

### Environment Setup
```bash
uv sync              # runtime deps
uv sync --group dev  # + dev deps (pytest, ruff, mypy)
```

### Code Quality
CI (`.github/workflows/ci.yml`) uses ruff:
```bash
uv run ruff check src/ tests/ config/ scripts/ validation/ \
    run_dcgo_human.py extract_human_interpro.py
uv run ruff format --check
```
`mypy` is available via the dev group. `uv run mypy` reproduces CI's configured
strict fence from `pyproject.toml`; expand its `files` list as legacy annotations
are fixed. `uv run mypy src/` reports the full migration backlog.

### Testing
```bash
uv run pytest                          # all tests (1,571+, ~1.5 min)
uv run pytest tests/unit -v            # unit tests
uv run pytest tests/integration -v     # integration tests
uv run pytest --cov=src --cov-report=html
uv run pytest tests/unit/test_vectorized_fisher.py -v   # single file
```

### Pipeline Execution (human path)
```bash
uv run python scripts/download_data.py        # download required datasets
uv run python extract_human_interpro.py       # one-time human subset extraction
# Statistical inference. Every run has a configuration name (in --help, the
# run log and the manifest's analysis.configuration), set by the three
# hierarchy stages only. With no hierarchy flag, as here, it is "overall-test":
# the overall Fisher test alone (no input propagation, no relative test, no
# output propagation). Do not call it "baseline": the validation documents use
# that word for the CAFA naive predictor.
uv run python run_dcgo_human.py --num-cores 8

# "paper-model": the Fang & Gough 2013 model. --paper-model is the same as
# --propagate-annotations --enable-relative-inference --enable-true-path, and
# changes nothing else (FDR stays 0.01). Any other mix of the three is "custom".
uv run python run_dcgo_human.py --paper-model

# paper-model with the IC reporting floor: --min-ic drops terms whose
# annotation-frequency information content (the exported ic column) is below
# the floor, after BH — the fix for roots/near-universal terms dominating
# relative-inference output. --min-ic is not part of any configuration name.
# See VALIDATION_PLAN next-steps item 2.
uv run python run_dcgo_human.py --paper-model --min-ic 1

# The three stages one at a time (each of these runs is "custom"):
# True Path Rule propagation (paper Step 3 — adds ancestor annotations)
uv run python run_dcgo_human.py --enable-true-path
# The parental-background test (paper Step 2 "relative inference" — any
# ontology with a hierarchy, and it *removes* associations)
uv run python run_dcgo_human.py --enable-relative-inference

# Supra-domains (combinations of two or three domains). Default since
# 2026-11-30: built from Pfam-matched InterPro entries only, and one carried by
# exactly the proteins of one of its own parts is not tested. This line gives
# the pre-2026-11-30 combinations instead:
uv run python run_dcgo_human.py --supra-source all --supra-duplicates keep

# How the names map to older ones. Production matrix cells
# (scripts/run_production_matrix.py): <layer>_baseline = overall-test;
# <layer>_paperparity = paper-model + --min-ic 1. A layer's training species is
# in the cell name unless it is human: GO trains on all species
# (go_allspecies_*; human-only GO is go_human_*, decision D9 of 2026-12-22),
# the model-organism layers on their own organism. Ablation rungs
# (validation/ablation.py): supra = overall-test (single = the same with
# --disable-supra-domains); full = paper-model; the other six are custom.

# Other ontologies (see src/ontology_registry.py or --help for all 35)
uv run python run_dcgo_human.py --ontology subcellular --enable-true-path
uv run python run_dcgo_human.py --ontology ligand      # FT /ligand_id (ChEBI)
uv run python run_dcgo_human.py --ontology doid --enable-true-path  # OMIM re-keyed to DO

# Model-organism phenotype layers (the dcGO trick: the association is learned
# on the model organism's own proteins; domains are species-agnostic). Build
# the domain universe once with scripts/extract_species_interpro.py.
uv run python run_dcgo_human.py --species mouse --ontology mp
uv run python run_dcgo_human.py --species worm --ontology wbphenotype
uv run python run_dcgo_human.py --species zebrafish --ontology zfa   # affected anatomy, not ZP
uv run python run_dcgo_human.py --species fly --ontology fbcv        # and fbbt

# Calibration control: shuffle protein↔term-set assignment; a well-behaved layer
# returns ~0 significant associations. Writes domain_<ontology>_permuted<seed>_*.
uv run python run_dcgo_human.py --ontology doid --permute-annotations 7

# Key domains by SCOP superfamily instead of InterPro entry (VALIDATION_PLAN §3)
uv run python run_dcgo_human.py --domain-key ssf --output-dir results_ssf

# Rank the emergent domain-combination predictions
uv run python scripts/rank_surprising_associations.py --ontology go

# Compare against the published dcGO (needs --group dcgo-reference downloaded)
uv run python scripts/download_data.py --group dcgo-reference
uv run python validation/compare_original_dcgo.py \
    --associations results_ssf/domain_ssf_go_associations_significant.tsv

# Component ablation + permutation null + paired bootstrap CIs (VALIDATION_PLAN §4).
# Needs one pipeline run per rung under --run-dir; see validation/ablation.py.
uv run python validation/ablation.py \
    --t0-gaf data/raw/goa_archive/goa_human.gaf.205.gz \
    --t1-gaf data/raw/goa_annotations/goa_human.gaf.gz \
    --run-dir results/ablation --n-bootstrap 1000 --n-permutations 200

# The t0 ablation cell end to end (train nine rungs on InterPro 85.0, score).
# --fdr-threshold 1e-3 makes the FDR sensitivity cell in its own directories
# (run 2026-12-01: validation/ablation_cells/ipr_manual_t0interpro_v3_fdr0.001).
uv run python scripts/run_t0_interpro_ablation.py --dry-run
uv run python scripts/run_t0_interpro_ablation.py --fdr-threshold 1e-3 --dry-run
# D6: train on all species (GOA UniProt 2021-04-08 with its human rows
# replaced by the t0 GAF's, + InterPro 85.0), evaluate exactly as the human
# cell (--match-cell: same inputs, budget). D7: train with the high-throughput
# codes (--evidence-filter manual_htp). Both run 2026-12-21 (…_v3_allspecies,
# …_v3_manual_htp). Evaluations now default to …_v4[…]: the v3 rungs (reused,
# not retrained) scored with precision_at_budget ranked by q then h-score on
# direct rows (TODO.md P0); a v3 cell is refused as a destination. The
# committed cells also pass the InterPro2GO endpoint:
# --eval-arg=--interpro2go-t0 --eval-arg=data/raw/interpro_archive/85.0/interpro2go
# --eval-arg=--interpro2go-t1 --eval-arg=data/raw/interpro2go/interpro2go
uv run python scripts/run_t0_interpro_ablation.py --species allspecies --dry-run
uv run python scripts/run_t0_interpro_ablation.py --evidence-filter manual_htp --dry-run

# HPC batch script
sbatch scripts/run_dcgo_hpc.sh
```

## Data Flow

**External inputs** (downloaded by `scripts/download_data.py`):
- GOA annotations — protein → GO mappings (GAF 2.2)
- GO ontology — `go-basic.obo` (`--ontology go` only: needed for `--enable-true-path` or `--enable-relative-inference`; other ontologies read their own hierarchy files)
- InterPro mappings — pre-computed `protein2ipr.dat.gz` domain annotations

**Internal flow:**
```
download_data.py → extract_human_interpro.py → run_dcgo_human.py
    goa_parser + domain_annotation_parser
        → sparse_fisher → vectorized_fisher (+ hierarchical_inference)
        → ontology_processor (optional)
        → results TSV
```

## Configuration System

`config/settings.py` centralizes dataset URLs and parameters. Note that the
supported `run_dcgo_human.py` path takes most parameters via CLI flags rather
than from `Config`. Key defaults:
- `FDR_THRESHOLD = 0.01` - False discovery rate cutoff. Decided 2026-11-30:
  0.01 stays; the paper's 1e-3 is a sensitivity check only (the human-only
  universe is far smaller than the paper's all-species one, so 1e-3 costs more
  power; 0.01 was pre-registered and every committed run uses it).
- `MIN_PROTEINS_PER_ASSOCIATION = 3` - **not applied by the supported path.**
  `run_dcgo_human.py` keeps an association on FDR significance alone unless
  `--min-support N` is passed. The default is deliberately no filter: the
  emergent domain combinations this method exists to find sit at n = 2-8
  proteins, so a non-zero default would delete them. `--min-support` is applied
  *after* the BH correction, so it never alters the hypothesis family.
- `MAX_SUPRA_DOMAIN_LENGTH = 3` - Maximum number of domains in a supra-domain
  (a combination of a protein's distinct domains; see `--supra-mode`,
  `--supra-source` and `--supra-duplicates`)
- `NUM_CORES = 8` - Parallel processing default

## Performance Considerations

For the human path (single machine):
- **Extraction**: streams the ~20 GB `protein2ipr.dat.gz` once (~10 min). This is
  now the dominant cost of a first run.
- **Inference**: seconds, not minutes. The Fisher stage enumerates only the
  domain–term pairs that actually co-occur; every other pair has p=1 exactly
  under the one-sided `greater` test, so it is skipped and BH corrects against
  the full hypothesis count. Human single-domain is 318,749,661 hypotheses of
  which 655,659 are evaluated (**1.6 s**, was 323 s dense); human supra-domain is
  1,690,803,963 / 3,008,670 (**5.4 s**, was 2,123 s). The supra-domain figures
  were measured under the earlier `contiguous` mode; `bag` mode (the default
  since 2026-10-15) makes more combinations. The human GO run of 2026-10-16 in
  bag mode records 6,514,663,950 hypotheses over the single and supra families
  together (397,575 features × 16,386 terms), 12,147,980 of them evaluated, and
  a run time of 16.65 s (`summary.tests`, `tests_evaluated` and
  `runtime_seconds` in
  `results/production_2026-10-15/interpro/go_baseline/run_manifest_go.json`).
  That run predates the supra-domain rule of 2026-11-30 (`--supra-source pfam
  --supra-duplicates drop`, now the default). Under the rule the same run is
  373,060,062 hypotheses (22,767 features × 16,386 terms: 19,421 single and
  3,346 supra), 762,616 evaluated, `runtime_seconds` 2.38 (the production
  cell of 2026-12-01,
  `results/production_2026-12-01/interpro/go_baseline/run_manifest_go.json`;
  a verification run of the same day gave the same counts in 2.41 s).
  `results/production_2026-12-01/` is git-ignored and kept only on outsee4,
  like the earlier production directories.
- **Bottleneck**: the sparse product and the BH sort, both proportional to the
  *co-occurring* pair count rather than the dense product.

Multi-organism runs are implemented — see `MULTISPECIES_BACKGROUND.md`. The
all-species supra design is 13.1e9 hypotheses, unrunnable densely (~389 GB of
tables); enumerating co-occurring pairs makes it 9.5M tables and 268 s. Those
figures are also from `contiguous` mode. In bag mode the all-species GO run of
2026-10-16 records 46,709,512,352 hypotheses over both families, 41,184,963
evaluated, 529.5 s
(`results/production_2026-10-15/interpro/go_allspecies_baseline/run_manifest_go.json`).
That run also predates the supra-domain rule of 2026-11-30. The production
matrix of 2026-12-01 repeated it under the rule: 2,258,417,605 hypotheses
(80,345 features), 2,723,597 evaluated, `runtime_seconds` 150.8; 866,124
significant associations, of which the 532,646 single-domain ones are
unchanged and 333,478 are supra-domain (14,541,186 before)
(`results/production_2026-12-01/interpro/go_allspecies_baseline/run_manifest_go.json`).

## Known Limitations

- No local domain scanning — only pre-computed InterPro annotations are consumed.
- **Current component ablation (§4, 2026-10-05).** A from-scratch
  nine-configuration factorial on current `main` separates input annotation
  propagation, relative inference, and output propagation. Supra-domains have
  little protein-centric effect; output propagation is mostly neutral-to-helpful;
  relative inference lowers both F_max and AUPRC in most cells when
  added directly to supra. Input propagation substantially rescues configurations
  containing relative inference. No configuration wins every aspect and IC
  floor. The pattern is unchanged under SCOP-superfamily domain keys and
  IEA-inclusive training (`validation/ablation_cells/`). See
  `VALIDATION_PLAN.md` §4 and the committed ablation TSVs. The t0 cells were
  retrained on 2026-12-01 under the supra-domain rule of 2026-11-30
  (`ipr_manual_t0interpro_v3`, `ipr_manual_t0interpro_v3_fdr0.001`,
  `ssf_manual_t0interpro_v2`): the single-domain primary endpoint is
  unchanged; at IC ≥ 2 for BP and MF, supra-domains still do not change
  F_max significantly and the relative test added to input propagation still
  lowers it (InterPro key, intervals excluding zero).
  On these human-only cells the pre-registered decision rule picks no
  configuration (rescored 2026-12-22 as `ipr_manual_t0interpro_v4`: still
  inconclusive). On the t0 cell trained on all species
  (`ipr_manual_t0interpro_v4_allspecies`) it ties `single`, `supra`
  (`overall-test`) and `supra_output` on the single-domain endpoint, and
  F_max does not separate them; the owner kept supra-domains, whose
  associations predict later curation 18.5× [16.4, 20.7] the terms' base
  rate, so `overall-test` was chosen (decision D6, 2026-12-22). Both the choice to look at all species and the
  scorer fix of 2026-12-22 came after results were read, so the choice is
  post hoc. See `VALIDATION_PLAN.md` §5.
- **The default run is not the paper's model, by decision (2026-11-30).** The
  no-flag run is the `overall-test` configuration: the overall Fisher test
  alone. The paper's model is the `paper-model` configuration, selected by
  `--paper-model` (input propagation, relative test, output propagation). Any
  other mix is `custom`. FDR is 0.01 in both; the paper's 1e-3 is a
  sensitivity check, run on 2026-12-01
  (`validation/ablation_cells/ipr_manual_t0interpro_v3_fdr0.001`). It
  supports keeping 0.01: at 1e-3 the `overall-test` rung recovers fewer of
  the newly added InterPro2GO pairs (recall 0.132 against 0.172) and its
  F_max is unchanged within the bootstrap interval. `overall-test` stays the
  default (D6, 2026-12-22, post hoc): on the all-species t0 cell it has the
  highest temporal precision at the fixed budget (its top 3,937 direct
  single-domain associations are extended to their GO ancestors and
  deduplicated; of those pairs on domains that later gained an InterPro2GO
  pair, the share that are pairs curators added: 0.157 [0.111, 0.211]), above `paper-model` by +0.068 [+0.007, +0.124]; `paper-model` is
  also below the `single` rung on protein-level MF F_max at IC ≥ 2 (−0.068
  [−0.105, −0.032]).
  `paper-model` stays available.
- True Path Rule is opt-in (`--enable-true-path`), not part of the default run;
  it errors out for ontologies with no hierarchy instead of silently
  skipping. **It is propagation and nothing else.** The parental-background
  filter it used to run alongside for GO is the paper's separate *relative
  inference* (Step 2, vs. the true-path rule at Step 3) and is now
  `--enable-relative-inference`, available for all 25 ontologies with a
  hierarchy, and it *removes* associations rather than adding them.
- **h-score and protein-level transfer.** `hyper_score` is the raw, unclipped
  hypergeometric z-score of the 2013 methods paper, the smaller of the overall
  and relative scores; it is deliberately not rescaled to the 1–100 range the
  2023 dcGO paper describes. The p-score transfer in
  `validation/temporal_benchmark.py` takes one score per domain per term (the
  largest among the domain's significant descendants), sums over the protein's
  domains and supra-domains, and min-max scales within the protein. Since
  2026-11-30 the score summed is the h-score (the paper's Eq. 1). The t0
  ablation cells committed before that summed −log10(q); the change was made
  after they were read, so h-score numbers are post hoc. Two cells have been
  re-scored (`validation/ablation_cells/*_hscore`): the h-score sum gives a
  slightly lower F_max than −log10(q) (`TODO.md`, "Phase A status
  (2026-11-30)"). The same holds in the cell retrained under the
  supra-domain rule (`ipr_manual_t0interpro_v3`): F_max is lower with the
  h-score in 53 of 81 paired comparisons (19 with an interval excluding
  zero) and higher in 28 (4).
- **Supra-domains are built from Pfam-matched entries only, by decision
  (2026-11-30); the numbers made before that date describe the earlier
  combinations.**
  Under the InterPro key several entries describe one region (a family with
  the domain inside it, a domain with its homologous superfamily): on the
  human GO `overall-test` run 65.1% of the 604,124 significant supra-domain
  associations contained such an overlapping pair and 89.2% were carried by
  exactly the proteins of one of their own parts. The rule adopted is the
  commonest published practice and InterPro's own definition of a domain
  architecture: `--supra-source pfam` (an entry takes part in a combination
  only where a Pfam signature matches it) plus `--supra-duplicates drop` (a
  combination carried by exactly the proteins of one of its own parts is not
  tested). No positional test is used. The same run then tests 3,346
  combinations instead of 378,154 and reports 6,832 significant supra-domain
  associations; the 44,442 single-domain ones are unchanged. What remains:
  (i) entries with no Pfam signature never form a combination, which loses
  the documented SH3 + P-loop NTPase example; (ii) two different
  combinations carried by the same proteins are both tested (the 6,832 are
  4,628 distinct protein-set/term results); (iii) the rule is post hoc with
  respect to the t0 ablation cells. (iv) Rerun under the rule on 2026-12-01:
  the t0 ablation cells (above), the production matrix, the surprise ranking
  (GO: 6,811 ranked, 185 emergent), the published-dcGO comparison and the
  release tables. The scored cells are in `validation/ablation_cells/`; the
  rest is in `results/production_2026-12-01/` (git-ignored, on outsee4).
  On the t0 InterPro cell, supra-domain associations predict later curation
  at 20.2× [13.8, 29.7] the terms' own acquisition rate, on 2,644 scored
  associations, against 15.0× [14.5, 15.6] on 200,751 under the earlier
  combinations (not like for like). Still from the earlier definition:
  `results/final` (the 2026-09-11 build), the committed comparison tables
  and the older ablation cells; the evaluators need `--supra-source all` to
  score those runs. See `VALIDATION_PLAN.md` §5 and `TODO.md`, "Phase A
  status (2026-11-30)".
- **The `manual` evidence filter is an allow-list.** It excludes IEA and ND,
  and also the high-throughput codes (HTP, HDA, HMP, HGI, HEP). Decided
  2026-12-21: train with and without the high-throughput codes and compare;
  the preset is `manual_htp` (`manual` plus those five codes). Run
  2026-12-21 (`ipr_manual_t0interpro_v3_manual_htp`): no material difference
  in BP or MF, so `manual` stays the default (`TODO.md`, D7).
- **Relative inference (`--enable-relative-inference`, opt-in) needs the
  `--min-ic` floor to be usable.** The combination matches the paper — BH
  corrects `max(overall_p, relative_p)`, h-score is `min(overall, relative)`,
  the parental background is the union of a term's direct parents, and the
  input map is true-path propagated (`--propagate-annotations`). But
  parentless terms skip the test entirely and pass on the overall inference
  alone, so the DAG roots dominate the output. `--min-ic` is the fix for that
  specific defect: a *reporting* floor on the term's annotation-frequency IC
  (shared convention in `src/information_content.py`, exported as the `ic`
  column, always estimated from the propagated map when a hierarchy is in
  play), applied after BH exactly like `--min-support` — and to every
  deliverable: `--enable-true-path` cannot re-derive a floored-away ancestor
  into the propagated annotations file. `--min-ic 1` (keep
  terms carried by <50% of the universe) removes the three GO roots and the
  near-universal band ("biological regulation", "cytoplasm", "organelle") for
  1.2% of associations; it does not resolve the residual ancestor-chain
  cascade (52.7% → 50.2% of single-domain associations on a chain), for which
  `elim`-style decorrelation remains the open idea. Sweep and numbers in
  `VALIDATION_PLAN.md` next-steps item 2; metric via
  `validation/specificity_metrics.py`.
- The surprise score re-ranks associations that already passed the dcGO FDR
  filter, using the same proteins — it measures internal consistency of the
  evidence, not out-of-sample performance. It is also **not a total order**: on
  the held-out t0 GO run under the earlier combinations 9,923 of 10,136
  evaluated associations score exactly 0.000 (1,222 of 6,811 on the
  2026-12-01 production GO ranking), so any
  comparison reaching deeper than its ~213 scored associations is comparing an
  arbitrary tie-break. `validation/temporal_surprise.py` detects this and refuses
  to quote an interval rather than reporting one — see `SURPRISE_SCORE.md`.
- Validation covers InterPro2GO coverage (§1, ~65%), a temporal CAFA-style
  benchmark (§2, `validation/temporal_benchmark.py`), the multi-ontology breadth
  test (§2, `validation/temporal_breadth.py`), the published-dcGO comparison
  (§3, `validation/compare_original_dcgo.py`: precision 0.54–0.63 on the shared
  SCOP superfamily space in the committed human-only table of 2026-08-04,
  0.53–0.62 in the human-only rerun of 2026-12-01, a change from the
  2026-10-15 method fixes; **human-only recall against them is not
  interpretable** — they are all-species and 2016, while the 2026-12-22 D9
  rerun compares all-species against all-species), and the §4 ablation
  with bootstrap CIs and a permutation null (`validation/ablation.py`,
  `validation/resampling.py`). dcGO clears a 100–200-permutation random-domain
  null in every cell at the attainable p-floor, and beats the naive **F_max**
  baseline on informative terms — but **loses to naive on AUPRC** at IC≥0 in all
  aspects. Still open: score calibration (§5), an untouched evaluation interval.
  See `VALIDATION_PLAN.md`.
- **GO production trains on all species (D9, 2026-12-22); everything else
  keeps its own species.** `run_dcgo_human.py --species` still defaults to
  `human` for every ontology; the production matrix passes `--species
  allspecies` for GO (cells `go_allspecies_*`, release tables
  `domain2-go_allspecies_*`) and keeps human-only GO as `go_human_*`.
  Production rerun under D9: `results/production_2026-12-22/` (on outsee4;
  GO `overall-test` 866,124 significant associations; numbers in
  `TODO.md`, D9). The
  UniProt, disease, HPO and other human layers stay human (Swiss-Prot is
  all-species, but no held-out test covers those layers trained on all
  species); model-organism layers train on their organism. Runtime is
  minutes, not seconds (150.8 s `overall-test`, 813 s `paper-model` in the
  2026-12-01 manifests). Evidence, t0 cells v4 against v4_allspecies (same
  evaluation): at the same budget of 3,937 single-domain associations,
  `overall-test` precision against the InterPro2GO pairs curators added
  later is 0.157 [0.111, 0.211] against 0.084 [0.036, 0.143], and recall
  0.132 against 0.045 (unbudgeted recall, 72.5% against 17.2%, comes from
  970,929 predicted pairs against 123,526 on the 7,066 eligible domains,
  at lower precision over the predictions on domains that gained a pair,
  0.049 against 0.084). Protein-level F_max at IC ≥ 2, point estimates with no
  paired test across the cells: BP 0.159 → 0.202, MF 0.301 → 0.332, CC
  0.142 → 0.206; higher in 25 of 27 rung × aspect comparisons (the two
  exceptions are MF with input propagation plus the relative test). See
  `MULTISPECIES_BACKGROUND.md`. `--species allspecies` runs a
  1,464,355-protein (1,446,274 in the production manifests of 2026-10-15
  and 2026-12-01),
  9,074-taxon universe. On the held-out 2021→2026 split, with the evaluation
  fixed and only the training universe changed, it wins 8/9 F_max and 9/9 AUPRC
  cells; under `--evidence-filter experimental` it wins 9/9 and 9/9. Two caveats
  belong with any number taken from it: the `manual` universe is **75.8%
  projected** annotation, of which 55.2% of the non-human part cites a human
  protein, and support is **inflated ~2.44×** by orthology with half the
  associations resting on ≤3 UniRef50 clusters. Neither touches the held-out
  result; both bear on the significant counts and their FDR.

## Conventions

The codebase targets Python 3.12 and uses dataclasses, type hints, pathlib, and context managers throughout.
