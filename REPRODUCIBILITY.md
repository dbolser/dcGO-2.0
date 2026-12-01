# Reproducibility checklist

Use this checklist for any result intended for a report, release, or paper. A
run is reproducible only when its code, exact inputs, parameters, environment,
and outputs can all be identified.

## Before the run

- [ ] Start from a clean Git checkout and record the commit or release tag.
- [ ] Install from the committed `uv.lock`: `uv sync --frozen`.
- [ ] Record the Python and uv versions: `python --version` and `uv --version`.
- [ ] Prefer dated upstream releases over `current_release` URLs.
- [ ] Preserve the raw downloaded files; do not replace them in place.
- [ ] Record licenses and citation requirements for every upstream dataset.
- [ ] Choose a new output directory so an older manifest cannot be overwritten.
- [ ] Record the complete command, including defaults that affect the analysis.

## Run and verify

```bash
uv run python run_dcgo_human.py \
  --species human \
  --ontology go \
  --enable-true-path \
  --output-dir results/reproduction_run
```

The run writes `run_manifest_<ontology>.json` (e.g. `run_manifest_go.json`) in
its output directory — one manifest per ontology, so parallel runs sharing a
directory do not clobber each other's provenance. Check that:

- [ ] `status` is `completed`; `running` means the run did not finalize.
- [ ] `git.commit` is the intended revision and `git.dirty` is `false`
      (`git.dirty` covers tracked modifications only; `git.untracked_files`
      counts everything else in the checkout).
- [ ] `software.dependency_lock.sha256` matches the `uv.lock` you installed from.
- [ ] Every input has a SHA-256 digest and byte size.
- [ ] Release headers are present under `release_metadata` when the format
      supplies one (GAF `!gaf-version`/`!date-generated`, OBO `data-version`,
      UniProt vocabulary `Release:`, Expasy `Release of`).
- [ ] Each mutable upstream URL is paired with the hash of the exact local file.
- [ ] `analysis.ontology` names the ontology actually resolved, whether True Path
      propagation ran, and which files supplied the term hierarchy.
- [ ] `analysis.configuration` is the intended configuration name:
      `overall-test` (no hierarchy stage on; the no-flag run), `paper-model`
      (input propagation, relative test and output propagation, as selected by
      `--paper-model`) or `custom` (any other mix). Manifests written before
      2026-11-30 do not have this field; read the three stage flags in
      `parameters` instead (`propagate_annotations`,
      `enable_relative_inference`, `enable_true_path`).
- [ ] `analysis.thresholds` matches the intended method (evidence filter, FDR
      threshold and method, Fisher alternative, supra-domain mode
      (`supra_mode`: `bag` or `contiguous`), supra-domain length and minimum
      domain length, the information-content floor and its source,
      parental-background test settings).
- [ ] The supra-domain rule is the intended one. Runs made from 2026-11-30
      record two more settings, in `parameters` and in `analysis.thresholds`:
      `supra_source` (`pfam`: under the InterPro key a combination is formed
      only from entries a Pfam signature matches on the protein; `all`: every
      entry, and always the value under the `ssf` and `pfam` keys) and
      `supra_duplicates` (`drop`: a combination carried by exactly the
      proteins of one of its own parts is not tested; `keep`). `summary` then
      has `supra_domains_generated`, `supra_domains_dropped_as_repeats` and
      `supra_domains_tested`. A manifest without the two settings is read as
      `all` and `keep`, which is what such a run did, and one without
      `supra_mode` as `contiguous`. The evaluators refuse a run whose
      `supra_source` is not the one they were given (`--supra-source`, default
      `pfam`), and the resumable drivers do not reuse a run whose two settings
      differ from today's.
- [ ] The h-score scale is the intended one. Runs made from 2026-11-30 record
      it (`analysis.h_score` is `hypergeometric_z`, the unclipped z-score).
      Earlier manifests have no such field: runs made before 2026-10-15 wrote
      `hyper_score` on a clipped 1–100 scale, so for those check `git.commit`.
      The evaluation code reads the field when the manifest lists the file by
      SHA-256, otherwise detects the old scale from the data, and refuses it
      in either case.
- [ ] For an ablation cell, `ablation_provenance.tsv` names the transfer score
      (`score`, `score_column`) and the FDR threshold the rungs were trained
      at (`fdr_threshold`); the evaluation refuses rungs trained at different
      thresholds. Tables written before 2026-11-30 were scored on −log10(q)
      and are reproduced with `--score q`.
- [ ] `parameters` and `command` match the intended invocation.
- [ ] Output hashes match the files submitted for analysis or publication.
- [ ] `summary` counts agree with the log and the manuscript tables.

Hashing is intentionally part of the run. For large inputs it adds sequential
I/O, but prevents a mutable filename from silently referring to different data.
The species-specific InterPro file is a derived input: its own hash identifies
what was analyzed, while `derived_from` records the upstream mapping source.
Inputs passed with `--gaf`/`--interpro` (archived snapshots for the temporal
benchmark) are hashed and header-read the same way but carry no
`source_url`/`derived_from`: the species' current-release URL would name
different bytes. A subset's own `.provenance.json` sidecar names the archive it
was cut from, the GAFs (path and SHA-256) and the evidence filter that
selected it;
`scripts/run_t0_interpro_ablation.py` copies it into the evaluation's
`manifests/` so it is committed with the results. With `--fdr-threshold X`
that script trains and scores a separate cell in directories named for the
threshold (`..._fdr<X>`); the threshold of a cell is `parameters.fdr_threshold`
in its copied rung manifests. The two sidecars committed
under `validation/ablation_cells/ipr_manual_{t0interpro,selctrl}/` predate
the `evidence_filter` and `selection_sha256` fields; their extraction logs
record `Evidence codes: ALL` (`VALIDATION_PLAN.md` §4).

The inputs recorded are exactly those the selected ontology declares in
`src/ontology_registry.py` (`needs`, plus `hierarchy_needs` when
`--enable-true-path` is set), so every registered ontology is covered and a
newly added one is covered without editing the manifest code.

## Validate the software checkout

Run these commands independently from a clean checkout:

```bash
uv run ruff check src/ tests/ config/ scripts/ validation/ \
    run_dcgo_human.py extract_human_interpro.py
uv run ruff format --check
uv run pytest
```

- [ ] Record pass/fail, test count, operating system, and Python version.
- [ ] Retain CI links for the exact commit.
- [ ] If a release artifact is used, install that artifact in a fresh environment
      and smoke-test `dcgo --help` rather than relying on an editable checkout.

## Archive a result

- [ ] Archive the completed manifest with the result tables and figures.
- [ ] Archive raw-input hashes and release headers even if raw files cannot be
      redistributed.
- [ ] Archive the environment lock file and analysis scripts.
- [ ] Give the archive an immutable version or DOI.
- [ ] Cite dcGO using `CITATION.cff` and cite GO, GOA, InterPro, UniProt, Expasy,
      Reactome, ChEBI, or whichever other data sources the run actually used.
- [ ] Document exclusions, evidence filters, ontology propagation, score
      transfer, FDR threshold, and any post hoc analyses in the manuscript.

## Known limitations

- Most configured download URLs point to mutable `current_release` locations.
  The manifest makes the consumed file identifiable, but it does not make that
  upstream file permanently retrievable. Publication runs should archive or use
  dated source releases (`scripts/download_data.py --goa-archive` fetches dated
  GOA snapshots).
- Not every source embeds a machine-readable release identifier — the UniProt
  flat file and the Reactome relations file do not. Missing `release_metadata`
  means "not present or not recognized", not "current". Do not infer a release
  from file modification time.
- `analysis.thresholds.min_proteins_per_association` is `null` on purpose: the
  pipeline keeps an association on FDR significance alone and applies no
  minimum-support or effect-size floor. Introducing one is an open item in
  `ENGINEERING_SCIENTIFIC_REVIEW_TODOS.md`.
- The manifest covers the supported `run_dcgo_human.py` analysis path. The
  downstream tools that consume its output — `scripts/rank_surprising_associations.py`
  and the `validation/` benchmarks — do not yet emit equivalent manifests, so
  their commands and inputs must be archived separately.
