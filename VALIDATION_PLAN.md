# Validation & Benchmarking Plan

This document defines what must be done to turn dcGO-2.0 from a working codebase
into a defensible methods contribution. It is the "(b)" companion to the
engineering cleanup: the code runs; this is about showing the results are
*reliable*.

## Status snapshot (2026-07-09)

| Item | State |
|------|-------|
| §0 Pipeline correctness | ✅ done — 4 correctness bugs found & fixed with tests |
| §1 Reframe InterPro2GO comparison | ✅ done (#14, #15) — ~65% coverage at FDR<0.01 |
| **§2 Temporal held-out benchmark (CAFA-style)** | ✅ **done (#8)** — 2021→2026 CAFA split; see results below |
| §3 Compare to original dcGO | ✅ **done (2026-08-04)** — SSF re-keying + published-dcGO join; precision 0.54–0.63, recall uninterpretable (see §3.1); rerun 2026-12-01: single-domain precision 0.53–0.62 (the change comes from the 2026-10-15 method fixes; the supra-domain rule does not touch single domains) |
| **§4 Current component ablation + uncertainty** | ✅ **done (2026-10-05)** — nine current-code configurations, 1,000 paired bootstraps, 200 permutations; rerun with the `replaced_by` input remap + SSF/IEA robustness cells |
| **§5 Pre-paper method decisions** | 🟡 partly done (2026-08-05) — shrinkage removed, True Path background fixed, BH families split, `--min-support` added; minimum-support *policy* still open |
| **Untouched evaluation axis** | ✅ **done (2026-08-05)** — mouse, matched 2021→2026 window; performance improves in all 9 cells. Nested human split (205→215→current) in progress |
| §6 Reproducibility | 🟡 partly done — run manifests (`src/run_manifest.py`) & `REPRODUCIBILITY.md` in place; downstream tool manifests & Zenodo snapshot archive still open |

**Where §2 landed:** with the calibrated **p-score** predictor (default) and a
leak-free no-knowledge gate, dcGO **beats the CAFA naive baseline on F_max at face
value in BP (0.248 vs 0.115) and CC (0.380 vs 0.343)**, and beats it in **every
aspect on informative terms** (IC-filtered), while staying **1.3–25× above the
random-domain null**. MF is the one aspect naive leads at IC≥0 (0.360 vs 0.464),
because its truth is dominated by `protein binding` (84.6% of experimental MF
annotation *lines*, and carried by 87.7% of proteins with any experimental MF
term — 34.5% have nothing else; `validation/protein_binding_dominance.py`) — and dcGO overtakes it decisively the moment that
noise is excluded (IC≥2: 0.365 vs 0.053). This confirms the concern that a
temporal CAFA benchmark rewards recovery of the popularity-weighted curation
frontier; **on informative function, and measured by F_max, dcGO is ahead**.

**All of that is F_max.** AUPRC, computed in the same run, points the other way
at IC≥0 in every aspect (naive BP 0.314 vs 0.137, MF 0.325 vs 0.195, CC 0.513
vs 0.240) and keeps pointing the other way in CC at IC≥2 and IC≥4. So the
claim above is about one metric at one operating point, and the metric was
chosen after both were computed. The defensible summary is the external
review's: domain-derived associations contain predictive signal for later human
GO annotations and outperform simple baselines in several retrospective
settings, particularly for higher-information GO terms. See the AUPRC note in
§2.

> **Update (2026-08-04, §4).** Those §2 numbers now carry uncertainty, a real
> null and a component ablation. Three things changed how they should be read:
> (a) the random-domain null is now 100–200 seeded permutations, and dcGO clears
> it in every aspect × IC × metric cell at the attainable floor of the empirical
> p-value; (b) the F_max advantage over naive is confirmed by a **paired**
> bootstrap, but the **AUPRC** advantage is not — naive wins AUPRC at IC≥0 in all
> three aspects and at every floor in CC; (c) the hierarchy stages separate cleanly: **relative inference is the main
> negative component, output propagation is mostly neutral-to-helpful, and input
> propagation rescues relative-inference configurations.** See §4.
>
> **Correction (2026-10-07, §4 evaluator cross-check).** Every naive number in
> this section, and (b) above, came from a threshold sweep that left the top
> of naive's score range unsampled, so naive's F_max was understated — by
> 0.25 on the §4 cohort, by up to 0.32 in its robustness cells
> (`validation/ablation_cells/`). Rerun on the current §4 cohort with the
> sweep fixed, naive's F_max at IC≥0/2/4 is BP 0.245/0.139/0.047, MF
> 0.719/0.076/0.075, CC 0.593/0.272/0.104. Against it, the supra model is
> significantly ahead on F_max only in BP and MF at IC≥2 and IC≥4; naive is
> significantly ahead at IC≥0 in MF and CC and in CC at IC≥2, and BP at
> IC≥0 and CC at IC≥4 are ties. "Beats naive on F_max on informative terms"
> therefore holds for BP and MF, not for CC. Naive's AUPRC is inflated
> by our AUPRC convention, which closes the area at the origin (§4, "AUPRC"):
> by up to 0.13 (MF IC≥0) against at most 0.03 for any dcGO configuration.
> Without that, naive still leads on AUPRC at IC≥0 in all three aspects, by
> less. The §2 tables below were not regenerated.

### Next steps (as of 2026-07-09, after the §2 benchmark + method audit)

Done this round: temporal CAFA benchmark (`temporal_benchmark.py`), the paper's
two missing pieces — relative inference (`apply_relative_inference.py`) and the
per-target p-score (`--transfer pscore`, now default) — and a domain-centric
evaluation (`domain_centric_eval.py`). Both baselines cleared on informative
terms. (`apply_relative_inference.py` was retired on 2026-10-15; superseded by
the pipeline's `--enable-relative-inference`.) Remaining, in rough priority:

1. **Temporal domain-centric test.** The domain-centric eval currently scores
   against the *current* InterPro2GO. Fetch a dated (~2021) `interpro2go` and pass
   it as `--reference` so it becomes a true held-out temporal test (mirrors §2 on
   the domain side). Small.
2. **Relative inference (paper Step 2).** Implemented; usable **with the
   `--min-ic` floor** (see the sweep below), still opt-in.

   Matching the paper: the parental-background p-value is computed for every
   candidate pair *before* the correction, BH corrects
   `max(overall_p, relative_p)` (an intersection-union statistic, so a valid
   p-value without further adjustment) and the h-score is
   `min(overall, relative)`; the background is the **union** of a term's direct
   parents' proteins, per the Figure 1 caption's `N_pa`; and the input
   protein→term map is true-path propagated, which the paper states explicitly.

   **The defect (now floored away): parentless terms skip the test.** They
   score `relative_p = 0` and pass on the overall inference alone, so the DAG
   roots dominate the output — `biological_process` is the single most
   frequent term on an allspecies run (9,623 domains). Nothing in Steps 1–3
   prevents it; `--min-ic` removes it at reporting time.

   The stated purpose is to report each domain at the most specific level it
   supports. It currently does the opposite (human GO single domains, FDR<0.01):

   | configuration | significant | mean #ancestors | on an ancestor chain |
   |---|---:|---:|---:|
   | overall only | 44,453 | 11.8 | 28.6% |
   | + relative + input propagation | 33,185 | 6.8 | 55.2% |

   **Ruled out:** a wider universe (allspecies is *worse* — 82.4% of
   associations on a chain, the three GO roots as the top three results); the
   attainable-p floor (binds only below ~100-protein backgrounds); degenerate
   parents whose propagated protein set equals their child's (6.3% of
   (term, parent) pairs). The per-parent-maximum background was also wrong and
   is fixed, which improved specificity but not the cascade.

   **Done (2026-08-17): the information-content floor** — dcGO's own
   IC/"meta-GO" analysis (their Figure 3) is plausibly where level selection
   actually happens. `--min-ic` floors reported terms on the shared
   annotation-frequency IC (`src/information_content.py`, estimated from the
   propagated map, exported as the `ic` column), applied after BH exactly like
   `--min-support` so the hypothesis family is untouched. Sweep on human GO
   single domains, paper-parity config (`--propagate-annotations
   --enable-relative-inference --enable-true-path`, post-regulates-fix;
   computed with `validation/specificity_metrics.py`, which makes the ad hoc
   chain numbers above reproducible; re-derived unchanged from a
   full-precision `ic` export after the column moved from 4 decimals to
   `%.10g`, so no row sits on a rounding boundary):

   | --min-ic | significant | mean #ancestors | on an ancestor chain | GO roots |
   |---:|---:|---:|---:|---|
   | 0 (off) | 30,655 | 6.0 | 52.7% | all three |
   | 1 | 30,302 | 6.1 | 50.2% | none |
   | 2 | 28,348 | 6.3 | 46.4% | none |
   | 3 | 26,401 | 6.4 | 42.8% | none |
   | 5 | 18,888 | 7.3 | 33.3% | none |

   The GO roots sit at IC 0.09–0.17 (each aspect covers most but not all of
   the universe), so any floor ≥ 0.2 removes them; **IC ≥ 1** — keep terms
   carried by under half the universe — also removes the near-universal band
   just above them ("biological regulation" ×84, "cytoplasm" ×70, "organelle"
   ×57, "cellular process", "binding") at a cost of 353 associations (1.2%).
   That is the recommended setting: the floor's job is killing vacuous terms,
   not making the method conservative. What it does *not* fix is the residual
   cascade — half the surviving associations still sit on an ancestor chain —
   so the remaining idea if that matters is `elim`-style decorrelation (Alexa
   et al. 2006): test specific terms first, remove their proteins, retest
   ancestors on the residue.

   *(The p-score protein-prediction path is deliberately **not** pursued: the
   deliverable is domain→term annotation, not protein-centric prediction.)*

   *(Note, 2026-11-30: `TODO.md` P1 says the opposite, "Make the calibrated
   p-score protein-prediction path reproducible". Both statements stand until
   the owner chooses; the conflict is flagged in `TODO.md`. The p-score
   transfer is in any case the scoring step of the pre-registered secondary
   endpoint.)*

3. **§4 ablation** — now that the yardstick is trusted, run the temporal benchmark
   per pipeline config (single-domain / +supra / +shrinkage / +TPR).
4. ~~**§3 original-dcGO comparison**~~ — **done** (2026-08-04), see §3.1.
   `--domain-key ssf` re-keys on the SUPERFAMILY/SCOP signature; the remaining
   §3 work is the `pfam` key and the non-GO reference tables.
5. **§5 method decisions** — TPR default on/off; species scope (human-only vs
   multi-species); minimum-evidence / effect-size floor; Haldane-corrected odds
   ratio. **§6 reproducibility** — pin GOA/InterPro/GO versions, one-command
   repro, archive the exact input snapshots.

Report BP/MF as the headline (as the original did; CC is least domain-relevant),
and keep **both** protein-centric and domain-centric evaluations.

---

## 0. Pipeline correctness (done — the results can now be trusted)

Before any validation number means anything, the underlying associations have to
be computed correctly. Four correctness bugs were found and fixed (each with a
regression test), so this section is now **closed**:

1. **Fisher-tail vs. hypergeometric disagreement** was the symptom that exposed
   three contingency-table bugs (#17):
   - **int8 overflow** — overlap counts computed as an int8 sparse matmul wrapped
     at 127 (true `a=300` → `44`).
   - **Non-binary matrices** — a `(protein, InterPro)` pair is listed once per
     member signature in `protein2ipr`, so duplicates were summed (matrix cells
     reached 125), inflating overlaps and driving the `d` cell negative.
   - **occurrence-vs-protein counts** — `observation_count` counted domain
     occurrences, not proteins (reported `n_observations` exceeded the proteome).
2. **True Path Rule DAG direction** (#15) — `OntologyProcessor` traversed the GO
   graph the wrong way (obonet emits child→parent), so `get_ancestors` returned
   descendants and the optimal-level filter tested against children.

These were caught by adversarial code review (Gemini + Codex) on the first
results PR, *after* an initial run reported an inflated ~79% coverage. Lesson
retained: sanity-check the extreme rows (`odds_ratio`/`hyper_score`/`p` triples)
before quoting any number.

**Why the naive InterPro2GO comparison was also misleading** (the original §0,
now addressed by §1): it treated the deliberately-incomplete, positive-only
InterPro2GO map as complete ground truth, without GO-DAG propagation, across
domains InterPro2GO does not even cover — so "absence" was miscounted as "wrong"
and precision was meaningless. §1 fixed the *comparison*; §0 fixed the *pipeline*.

---

## 1. Fix and reframe the InterPro2GO comparison  *(quick win)*

Treat InterPro2GO as an **incomplete positive reference**, and report only what
it can legitimately support.

- [x] De-duplicate the threshold sweep; verify each threshold changes the
      prediction set (the current file has identical rows — a bug).
- [x] **Propagate both** predictions and the reference to their GO ancestor
      closure before intersecting (use `ontology_processor` + `go-basic.obo`).
- [x] Report **recall / coverage of InterPro2GO** as the headline (what fraction
      of curated pairs we recover), and explicitly label "novel" pairs as
      *not-in-reference* rather than *false*.
- [x] Restrict the comparison to the **domains actually present in both** sets
      (a domain absent from InterPro2GO contributes only noise).

**Status: done** (PRs #14, #15). Implemented in `validation/validate_results.py`
with unit tests in `tests/unit/test_validation_metrics.py`.

### Results — first human run (2026-07-08, after the contingency-table fixes #17)

> An earlier version of this run reported ~79% coverage over 457,939 significant
> associations. That was **corrupted** by three contingency-table bugs (int8
> overflow, non-binary matrices, occurrence-vs-protein counts) caught in review
> and fixed in #17. The numbers below are the corrected run.

Full human pipeline: 165,823 significant associations (FDR<0.01). InterPro2GO
reference: 30,190 curated pairs → 47,393 after propagation, on the 2,747 domains
shared with our predictions.

| Threshold | Reference coverage (recall) | Recovered / 47,393 |
|-----------|-----------------------------|--------------------|
| p ≤ 1e-10 | 29.3% | 13,881 |
| p ≤ 1e-8  | 42.3% | 20,051 |
| p ≤ 1e-6  | 64.7% | 30,673 |
| **FDR < 0.01 (significance)** | **64.7%** | 30,673 |

**Headline:** at the FDR<0.01 significance cutoff dcGO recovers ~65% of curated
InterPro2GO associations (on shared domains, propagated) — versus the old,
misleading "3–4% precision" that treated InterPro2GO as complete truth without
propagation. This is the reframing working, not a new result about accuracy.

**Caveats (do not oversell):**
- `precision_lower_bound` ≈ 22–26% is a *floor*, not precision. The ~107k
  "candidate" pairs are curation-gap candidates (InterPro2GO is incomplete), not
  errors. Real precision needs the §2 temporal/CAFA benchmark.
- The loose end of the sweep plateaus because the input is already FDR<0.01
  filtered; the informative signal is the *tightening* end (1e-4 → 1e-10).

---

## 2. Temporal held-out benchmark (CAFA-style)  *(core evidence — DONE)*

This is the single most important addition. It measures whether dcGO predicts
annotations that were **later** confirmed — a real, precision-capable test.

**Status: done.** Implemented in `validation/temporal_benchmark.py` (pure metric
functions, unit-tested in `tests/unit/test_temporal_benchmark.py`); dated GOA
snapshots fetched via `scripts/download_data.py --goa-archive <version>`.

- [x] Obtain two dated GOA snapshots — **t0 = release 205 (2021-04-21)**,
      **t1 = current (2026-06)**, a ~5-year gap. EBI dated GOA archive.
- [x] Train domain→GO associations using only annotations available at `t0`
      (ran the standard pipeline on the 2021 GOA → 164,549 significant
      associations at FDR<0.01).
- [x] Define the benchmark as **no-knowledge proteins per aspect**: proteins with
      *no annotation known to training in that aspect at t0* that gained
      experimental annotation by t1. Score against their **full** propagated t1
      experimental terms. The gate uses the **same evidence filter the pipeline
      trains on** (`manual`/non-IEA), not experimental-only — gating on anything
      narrower leaks already-seen labels into the held-out set (a bug caught in
      review; fixed). (An earlier delta-only truth — `t1 minus t0` — was also
      wrong: it scored correct predictions of already-known terms as
      misinformation. Both fixed before any number was quoted — the §0 lesson.)
- [x] Score with the **CAFA protein-centric metric**: transfer predicted GO terms
      to each protein via its domains, then **F_max** over a threshold sweep,
      plus **S_min** (marginal-IC weighted, IC from t0) and **AUPRC**. The
      results below ranked by −log10(p), because the `hyper_score` of the time
      (a clipped transform of the p-value, `min(100, max(1, −10 log10 p))`)
      put 37% of associations at exactly 100 and collapsed the sweep. Default
      transfer is the **p-score** (Fang & Gough: sum of scores, min-max
      normalised per protein); `--transfer max` for the simpler variant.
      *Since then:* `hyper_score` has been the unclipped hypergeometric
      z-score since 2026-10-15 and no longer saturates, and from 2026-11-30
      the p-score sums it, as the paper's Eq. 1 does
      (`temporal_benchmark.py` reads the h-score column unless
      `--score-column` names another). The tables in this section were not
      regenerated; the ranking they used is now selected with
      `--score-column p_value`, and h-score numbers for this split would be
      post hoc (§5, "Phase A decisions").
- [x] Report separately for BP / MF / CC.
- [x] Sweep an **information-content floor** (`--min-ic`) that excludes
      near-universal, low-IC terms from truth and all methods alike — the fair,
      principled way to stop rewarding base-rate recovery of terms like
      GO:0005515 `protein binding`, near-zero IC. Quantified by
      `validation/protein_binding_dominance.py` (metrics:
      `validation/protein_binding_dominance.tsv`): it is **84.6%** of
      experimental MF annotation *lines*, but the measure that explains the
      benchmark is protein coverage — **87.7%** of the 15,260 proteins with any
      experimental MF term carry it, and **34.5%** carry nothing else, so a
      baseline that always predicts it is right about the entire truth for a
      third of the cohort.

### Results — 2021→2026 temporal split (2026-07-09, p-score transfer)

> **Correction (2026-10-07).** The naive F_max and AUPRC columns below are
> wrong: the threshold sweep that produced them left the top of naive's score
> range unsampled (see §4, "Evaluator cross-check against CAFA-evaluator").
> Corrected naive numbers on the current cohort are in the correction under
> "Where §2 landed" above; the read-out below about naive is superseded. The
> dcGO columns carry both §4 evaluator bugs too: the same sweep, and
> predictions on retired GO ids dropped (the §2 model trains without input
> cleanup, and `temporal_benchmark.py`'s driver applies neither retired-id
> remap). On the §4 cohort the equivalent configuration (`supra`) moved by at
> most +0.005 F_max from the sweep fix and by −0.001 to +0.017 from the
> retired-id fix.

No-knowledge benchmark sizes (IC≥0): **BP 324 / MF 418 / CC 572** proteins (a
leak-free gate on training evidence — much smaller and cleaner than the earlier
experimental-only gate, which wrongly admitted proteins whose t0 computational
labels the model had already seen).

**dcGO (p-score) beats the naive baseline at face value on BP and CC, and beats
it in every aspect once uninformative terms are excluded**, staying well above the
random-domain null throughout:

| Aspect | IC floor | dcGO F_max | naive F_max | random F_max | dcGO / random | dcGO AUPRC | naive AUPRC |
|--------|:--------:|-----------:|------------:|-------------:|--------------:|-----------:|------------:|
| BP | ≥0 | **0.248** | 0.115 | 0.158 | 1.6× | 0.137 | **0.314** |
| BP | ≥2 | **0.170** | 0.071 | 0.053 | 3.2× | **0.069** | 0.049 |
| BP | ≥4 | **0.115** | 0.031 | 0.019 | 6.1× | **0.032** | 0.012 |
| BP | ≥6 | **0.077** | 0.010 | 0.003 | 24× | **0.017** | 0.003 |
| MF | ≥0 | 0.360 | **0.464** | 0.262 | 1.4× | 0.195 | **0.325** |
| MF | ≥2 | **0.365** | 0.053 | 0.088 | 4.2× | **0.227** | 0.025 |
| MF | ≥4 | **0.337** | 0.045 | 0.072 | 4.7× | **0.210** | 0.011 |
| MF | ≥6 | **0.217** | 0.018 | 0.009 | 25× | **0.121** | 0.006 |
| CC | ≥0 | **0.380** | 0.343 | 0.291 | 1.3× | 0.240 | **0.513** |
| CC | ≥2 | **0.239** | 0.153 | 0.072 | 3.3× | 0.073 | **0.117** |
| CC | ≥4 | **0.134** | 0.099 | 0.031 | 4.3× | 0.029 | **0.038** |
| CC | ≥6 | **0.124** | 0.044 | 0.015 | 8.1× | **0.025** | 0.012 |

(IC in bits; IC≥2 ⇒ term in ≤25% of proteins, IC≥6 ⇒ ≤1.6%. Full table with
S_min in `validation/temporal_benchmark_metrics.tsv`.)

> **The AUPRC columns disagree with the F_max columns, and that has to be said
> up front.** At IC≥0 the naive baseline has the higher AUPRC in *all three*
> aspects — including BP and CC, the two where dcGO wins F_max — and in CC it
> keeps the higher AUPRC at IC≥2 and IC≥4 as well, where dcGO's F_max lead is
> otherwise clear. Only in BP and MF does dcGO take AUPRC once the IC floor
> rises. So "dcGO beats naive" is a statement about F_max at a chosen operating
> point, not a statement about the whole precision-recall curve, and CC is the
> aspect where the two metrics most persistently disagree. The primary endpoint
> was never pre-specified (a P0 item in
> `ENGINEERING_SCIENTIFIC_REVIEW_TODOS.md`), so choosing F_max after seeing both
> is exactly the freedom that review objects to. These AUPRC numbers were
> present in `temporal_benchmark_metrics.tsv` from the start but were not
> surfaced in any summary until 2026-08-04.

**Read-out:**
- **dcGO beats naive on F_max at IC≥0 in BP (0.248 vs 0.115) and CC (0.380 vs
  0.343)**; MF is the only aspect where naive leads at IC≥0 (0.360 vs 0.464) —
  because MF truth is dominated by `protein binding`. At IC≥2 dcGO wins MF
  decisively (0.365 vs 0.053) and every aspect thereafter.
- **naive is a base-rate mirage.** Its F_max collapses toward the random null as
  informative terms are required (BP 0.115→0.010, MF 0.464→0.018, CC 0.343→0.044
  over IC 0→6): all it ever had were high-frequency generic terms.
- **dcGO stays 1.3–1.6× the random null at IC≥0, rising to 8–25× at IC≥6** — it
  degrades gracefully because its predictions are specific. On MF it even holds
  flat 0→2 (0.360→0.365) as protein-binding noise is removed.
- This confirms Julian's point: a temporal CAFA benchmark rewards recovery of the
  **popularity-weighted** curation frontier, so raw F_max flatters a frequency
  baseline. On informative terms — what a domain→function method is for — dcGO is
  clearly ahead. The calibrated p-score (default) is what lifts it above naive
  even at IC≥0.

**Acceptance: met on F_max, qualified on AUPRC.** dcGO clears both mandatory
baselines (random null and naive) on F_max across all three aspects on
informative terms, and beats naive at face value on 2 of 3 aspects. It does
*not* clear naive on AUPRC at IC≥0 in any aspect, nor in CC at IC≥2 or ≥4. The
defensible summary is the review's: domain-derived associations contain
predictive signal for later human GO annotations and outperform simple
baselines in several retrospective settings, particularly for higher-information
GO terms — not that the method is generally superior.

### Method audit vs the original dcGO Predictor (2026-07-09)

Read of Fang & Gough 2013, *A domain-centric solution to functional genomics via
dcGO Predictor* (BMC Bioinformatics 14(S3):S9 — the CAFA paper) and the database
paper (`gks1080.pdf`). **Their validation is protein-centric CAFA PR-RC**
(per-target precision/recall, averaged over targets), so our protein-centric
choice matches theirs. But three concrete divergences likely explain our raw
gap to naive — and two of them are *method*, not metric:

| Dimension | Original (Fang & Gough) | Ours (§2 run) | Likely impact |
|-----------|-------------------------|---------------|---------------|
| Aspects scored | **BP + MF only** (found MF > BP; CC not scored — least domain-relevant) | BP + MF + CC | report BP/MF as headline, CC secondary |
| Gold-standard evidence | newly-added **EXP + TAS + IC** | strict experimental set | minor |
| **Statistical inference** | **two tests**: *overall* (background = all UniProt) **and** *relative* (background = only proteins with all direct-parent terms); keep the **larger p / smaller h-score** | **overall only** | **big** — the relative/parental test is what enforces specificity; omitting it lets generic low-IC associations through |
| **Prediction transfer / score** | **sum** of h-scores over supporting domains, then **min-max normalised _per target_** to 0–1 | **max** over domains, ranked by global −log10(p) | **big** — per-target normalisation is the per-protein calibration we lacked |
| Propagation / true-path | always on | opt-in, **off** in the run | medium |
| Domain universe | SCOP/SUPERFAMILY (+Pfam) | InterPro entries | see §3 |
| FDR threshold | < 1e-3 | < 0.01 | minor |
| Score saturation | **explicitly noted**: FDR-based p-scores "collapse to FDR=0" for top hits → switched to h-score | we hit the same with `hyper_score` (37% at 100) → switched to −log10(p) | corroborates our fix |

> **Status of this table at 2026-11-30.** The "Ours" column describes the
> §2 run of 2026-07-09. Three rows have since changed. *Prediction transfer /
> score:* the transfer is the per-target p-score, with one contribution per
> domain per term since 2026-10-15 and summing h-scores since 2026-11-30.
> *Score saturation:* the saturating score was our own clipped transform of
> the p-value, not the paper's h-score; `hyper_score` is now the paper's
> z-score, unclipped, so the switch to −log10(p) is no longer needed. *FDR
> threshold:* decided 2026-11-30, 0.01 stays, with 1e-3 as a sensitivity
> check not yet run (§5, "Phase A decisions"). The relative test and input
> propagation exist as options; the default run still uses neither.

**Method-piece experiment (2026-07-09, leak-free gate).** We restored both
missing pieces and measured each (`apply_relative_inference.py` — retired
2026-10-15, superseded by `--enable-relative-inference`;
`temporal_benchmark.py --transfer`). dcGO F_max / AUPRC at IC≥0 (naive: BP
0.115/0.314, MF 0.464/0.325, CC 0.343/0.513):

| Config | BP F_max | MF F_max | CC F_max | BP AUPRC | MF AUPRC | CC AUPRC |
|--------|:--------:|:--------:|:--------:|:--------:|:--------:|:--------:|
| A base (max, overall) | 0.218 | 0.234 | 0.349 | 0.083 | 0.106 | 0.201 |
| B **+ p-score transfer** | **0.248** | 0.360 | **0.380** | **0.137** | 0.195 | **0.240** |
| C + relative inference | 0.219 | 0.273 | 0.356 | 0.065 | 0.164 | 0.180 |
| D both | 0.224 | **0.385** | 0.356 | 0.100 | **0.217** | 0.196 |

> **Historical (2026-10-15).** Rows C and D, the MF gain credited to relative
> inference below, and the domain-centric 0.218 → 0.253 that follows all came
> from the retired post-hoc `apply_relative_inference.py` filter (intersection
> of parents, alpha 0.05), not from the pipeline's
> `--enable-relative-inference` (union of parents, combined before BH). They
> are not evidence for the pipeline option; its effect is measured by the §4
> ablation rungs. Rows A and B are unaffected.

**The per-target p-score (2) is the main lever; the relative inference (1) helps
MF.** Per-protein calibration (B) lifts F_max/AUPRC across the board (BP
0.218→0.248, MF 0.234→0.360, CC 0.349→0.380). The relative inference (C) helps
MF (F_max 0.234→0.273, AUPRC 0.106→0.164) and is ~neutral on BP/CC F_max; the two
together (D) give the best MF (0.385). So (2) is the broad protein-centric win and
(1) adds specificity that shows up most in MF — complementary, as their
domain-centric result below confirms.

**Correction to an earlier claim:** the relative inference is *not* equivalent to
the evaluation-time IC filter. The IC filter changes the *scoring universe* (only
informative terms count, so naive collapses); the relative inference only prunes
dcGO's *predictions* while the evaluation still scores every term — a different
operation with a much smaller effect. Its clearest payoff is association-set
quality — best seen in the **domain-centric** evaluation below, not protein-centric
F_max. Recommended default: **p-score transfer** (now the default).

### Domain-centric evaluation — where the relative inference earns its keep

> **Retired evidence (2026-10-15); kept as history.** The `+ relative
> inference` row, the 0.218 → 0.253 precision gain and the conclusions drawn
> from them in this subsection came from the post-hoc filter
> `validation/apply_relative_inference.py` (intersection of the parents'
> protein sets, alpha 0.05, applied after the correction). That script is
> deleted. The pipeline's `--enable-relative-inference` is a different test
> (union of the parents, combined with the overall p-value before the
> correction), so these numbers are not evidence about it, and no confidence
> interval or paired test was ever computed for the difference
> (`paper/EVIDENCE_LEDGER.md` rows B8 and B9, both retired). The `base` row
> is unaffected. The pipeline option is measured by the §4 ablation.

`validation/domain_centric_eval.py` scores the **(domain, GO) associations
directly** against InterPro2GO (propagated, shared single-domain space — the §1
frame). This is the right instrument for the relative inference, whose job is
association-set specificity. On the 2021 t0 associations:

| Config | pairs | precision (lb) | recall | F1 |
|--------|------:|---------------:|-------:|---:|
| base (overall only) | 134,610 | 0.218 | 0.631 | 0.324 |
| **+ relative inference** | 69,206 | **0.253** | 0.430 | 0.319 |

The relative inference **raises domain-level precision 0.218 → 0.253** (a real
gain — these are curated-pair rates) while halving the set (recall 0.63 → 0.43).
So the two restored pieces earn their keep on **different** metrics, and are
complementary: **(1) relative inference** cleans the *associations* (domain-centric
precision ↑), **(2) p-score transfer** calibrates the *protein* predictions
(protein-centric F_max/AUPRC ↑). Keep both evaluations; keep both method pieces.

(Caveat: precision here is a *lower bound* vs the incomplete, *current*
InterPro2GO — good for comparing configs, not an absolute precision. A dated
2021 InterPro2GO would make this a fully temporal domain-centric test — a small
follow-up: fetch an archived `interpro2go` and pass it as `--reference`.)

### Baselines
- [x] **Naive baseline**: predict each GO term at its (propagated) t0 frequency
      (CAFA's standard `Naive`).
- [x] **Random-domain null — now a distribution, not one draw** (2026-08-04).
      See "Permutation null" immediately below.
- [ ] **BLAST/annotation-transfer baseline** *(optional, still open)*: transfer
      GO terms from the most similar annotated protein.
- [ ] **Full-pipeline shuffle** *(stronger null, still open)*: shuffle labels and
      re-run Fisher end-to-end to confirm the FDR itself is calibrated (the
      current shuffle is at the association level, not the whole pipeline).

### Permutation null (2026-08-04) — replaces the single shuffle

The published "dcGO ÷ random" ratios came from **one** seeded shuffle. That is an
anecdote: it gives no spread, no interval and no p-value, and a single draw can
land anywhere in the null. `validation/temporal_benchmark.py` now takes
`--n-permutations` (default 100; permutation 0 uses `--seed`, so the old
`random_domain` row is the first draw of the reported distribution) and writes
`validation/temporal_benchmark_permutation_null.tsv`.

**What is permuted, and the exchangeability assumption.** The null hypothesis is
*"a domain's identity carries no information about the functions of the proteins
that carry it"*. The randomisation that hypothesis licenses is a permutation of
the labels of the domain→GO map, and nothing else. It **preserves** every
protein's real architecture, the multiset of GO-sets (so each GO term's marginal
frequency across the table is exactly preserved — the null still predicts
`protein binding` as often as the real method does), the number of domains making
any prediction, and therefore the set of proteins that receive any prediction at
all. It **destroys** the pairing between a domain and its terms, and with it the
correlation between a domain's prevalence and the size/specificity of its term
set. It is a *base-rate-preserving* null, which is why it scores in the same
range as the naive baseline at IC≥0 rather than at zero.

**What it does not test — stated plainly.** It permutes the *surviving,
FDR-significant* table, so it inherits the real pipeline's decisions about which
domains are predictive at all and how many terms each gets. It is a null for the
**transfer step**, not for the whole method, and it cannot say whether Fisher+BH
is calibrated. The end-to-end label shuffle above is still open and would be a
harder null, because permuted training labels would yield far fewer significant
associations rather than the same number of scrambled ones.

F_max, 100 permutations, seeds 0–99, `--transfer pscore`:

| Aspect | IC | observed | null mean ± sd | null 95% pct | obs ÷ null mean | *z* | empirical *p* |
|---|--:|--:|--:|--:|--:|--:|--:|
| BP | ≥0 | 0.2484 | 0.1552 ± 0.0086 | [0.140, 0.173] | 1.6× | 10.8 | 0.0099 |
| BP | ≥2 | 0.1701 | 0.0536 ± 0.0070 | [0.042, 0.068] | 3.2× | 16.7 | 0.0099 |
| BP | ≥4 | 0.1153 | 0.0167 ± 0.0050 | [0.009, 0.027] | 6.9× | 19.9 | 0.0099 |
| BP | ≥6 | 0.0774 | 0.0057 ± 0.0031 | [0.002, 0.013] | 13.7× | 23.4 | 0.0099 |
| MF | ≥0 | 0.3597 | 0.2010 ± 0.0198 | [0.166, 0.240] | 1.8× | 8.0 | 0.0099 |
| MF | ≥2 | 0.3654 | 0.0488 ± 0.0120 | [0.032, 0.077] | **7.5×** | 26.3 | 0.0099 |
| MF | ≥4 | 0.3367 | 0.0373 ± 0.0102 | [0.023, 0.060] | **9.0×** | 29.2 | 0.0099 |
| MF | ≥6 | 0.2168 | 0.0097 ± 0.0053 | [0.003, 0.022] | 22.3× | 39.0 | 0.0099 |
| CC | ≥0 | 0.3796 | 0.2758 ± 0.0149 | [0.242, 0.299] | 1.4× | 7.0 | 0.0099 |
| CC | ≥2 | 0.2385 | 0.0708 ± 0.0102 | [0.058, 0.096] | 3.4× | 16.5 | 0.0099 |
| CC | ≥4 | 0.1345 | 0.0302 ± 0.0078 | [0.017, 0.047] | 4.5× | 13.3 | 0.0099 |
| CC | ≥6 | 0.1245 | 0.0176 ± 0.0070 | [0.006, 0.032] | 7.1× | 15.3 | 0.0099 |

(AUPRC in the same file; its ratios are larger still — 1.5× to 500×.)

**Read-out.**
- **The result holds, and holds strongly.** In all 24 aspect × IC × metric cells,
  *no* permutation out of 100 ever reached the observed value, so every empirical
  *p* is at the attainable floor of 1/(n+1) = 0.0099. With 100 permutations that
  is the smallest p obtainable; it is a limit of the design, not a measurement of
  0.0099, and is reported as such.
- **Two published ratios were understated by a single unlucky draw.** The one
  shuffle behind `RESULTS.md` gave MF IC≥2 random = 0.088 and MF IC≥4 = 0.072 —
  both in the *upper tail* of the null (95th percentiles 0.077 and 0.060; maxima
  0.098 and 0.088). Against the null **mean** the correct ratios are **7.5× and
  9.0×**, not the reported 4.2× and 4.7×. BP ≥0 (1.6×) and CC ≥0 (1.3× → 1.38×)
  were essentially unaffected. **`RESULTS.md`'s "1.3–25×" range should be read as
  "1.4–22× against the null mean, with the low end at IC≥0 and the high end at
  IC≥6"; the individual per-cell ratios in that table are single draws and the
  table above supersedes them.**
- The null is **not** trivially weak. At IC≥0 it scores 0.155–0.276 F_max,
  because it preserves each term's marginal frequency even though it destroys
  every domain→term pairing. In **BP** it is *above* the naive baseline (0.155
  vs 0.115); in MF and CC naive is still ahead (0.201 vs 0.464, 0.276 vs
  0.343). dcGO's margin over the null grows with the IC floor exactly as the
  specificity argument predicts.

  That BP row is worth stating plainly, because it is the sharpest available
  measurement of what a CAFA-style F_max actually rewards: a shuffle carrying
  **no domain information whatsoever** outscores the standard baseline, purely
  by reproducing how often each term is annotated. Any method evaluated this
  way is being graded substantially on base-rate recovery.

### Implementation sketch (concrete next steps)

**Data.** EBI keeps dated GOA archives at
`https://ftp.ebi.ac.uk/pub/databases/GO/goa/old/HUMAN/` (files like
`goa_human.gaf.<version>.gz`, plus a `submitted/` history). Pick `t0` and `t1`
≥ ~2 years apart (e.g. a 2021 release vs the current one) so enough newly-curated
annotations accumulate. Extend `scripts/download_data.py` with a `--goa-archive
<version>` option and record exact versions (feeds §6).

**Split.** Domain architectures come from `protein2ipr` and are *not* time-
varying in our data, so hold them fixed; only the GOA annotations move in time.
- Train set: `(protein, GO)` present at `t0`, EXP/curated evidence.
- Eval set: `(protein, GO)` present at `t1` but **not** at `t0` (newly curated),
  EXP evidence, propagated to ancestor closure. Exclude proteins with zero
  domains (unpredictable by any domain method).

**Predict.** Run the (now-correct) pipeline on `t0` to get domain→GO
associations, then transfer to each eval protein via its domains: a protein's
predicted GO set = union over its domains of that domain's associations, scored
by the max `hyper_score` (or min FDR) across contributing domains.
*(This was the plan. As implemented, the default transfer is the p-score:
each domain contributes its largest h-score for the term or the term's
descendants, the contributions are summed over the protein's domains and
supra-domains, and the sums are min-max scaled within the protein. `--transfer
max` is the variant sketched here.)*

**Score (protein-centric CAFA).** For a sweep of score thresholds τ, compute
per-protein precision/recall against the eval set (propagated), average over
proteins, then take **F_max** = max over τ of the harmonic mean. Also compute
**S_min** (information-content weighted, IC from `t0` term frequencies) and
**AUPRC**. Report per aspect (BP/MF/CC) separately — mixing them is misleading.

**Where it lives.** New `validation/temporal_benchmark.py` reusing
`ontology_processor.get_ancestors` (propagation) and the `validate_results.py`
helpers; new `tests/unit/test_temporal_benchmark.py` for the metric maths on a
synthetic split (mirror the §1 test approach — pure functions, tiny fixtures).

**Reuse note.** The propagation + shared-space logic from §1 is already on
`main`; the CAFA metric (F_max/S_min) is the genuinely new code here.

---

### Breadth: does the predictive signal hold beyond GO? (2026-08-04, corrected) — DONE

> **These numbers replace the 2026-07-28 table, which was wrong.** The earlier
> run scored association tables built before `restrict_to_universe` (#26), when
> a `--species human` run of a UniProt-native ontology built its contingency
> tables over the whole of Swiss-Prot rather than the human proteome —
> `protein2ipr` is extracted per species, `uniprot_sprot.dat` is not. The
> t0 universes were inflated 3–70×, and every non-GO association set was
> substantially wrong:
>
> | Ontology | t0 universe before | after | t0 associations before | after |
> | --- | ---: | ---: | ---: | ---: |
> | reactome | 35,849 | 10,736 | 93,172 | 59,426 |
> | keyword | 555,986 | 18,797 | 166,924 | 83,739 |
> | subcellular | ~362k | 16,750 | 22,106 | 10,867 |
> | complex | — | — | 4,482 | 1,385 |
> | cofactor | ~124k | 1,801 | 2,284 | 1,725 |
> | disease | — | — | 53 | 53 |
> | **go** (anchor) | 18,735 | 18,382 | 164,549 | 163,277 |
>
> **The contamination was suppressing the signal, not creating it.** Every
> enrichment below is *higher* than the superseded figure. GO is the control
> that shows the correction is real rather than a change of protocol: GOA is
> already species-specific, so its universe moves 1.9% and its enrichment does
> not move at all (11.3× → 11.5×).

`validation/temporal_breadth.py` applies the §2 split to the ontologies added in
`src/ontology_registry.py`. One archived Swiss-Prot release (**2021_02**,
07-Apr-2021 — the same month as GOA release 205) supplies t0 for every
UniProt-native layer at once, so seven ontologies are trained and scored under
one protocol. Metrics: `validation/temporal_breadth_metrics.tsv`,
`validation/temporal_breadth_go.tsv`.

Statistic as in §2: predictions are proteins carrying a feature that lacked the
term at t0; hits are those carrying it at t1; enrichment is the hit rate over the
term's own acquisition rate. GO is included **under the identical protocol** as
the anchor — without it, "weaker than GO" could not be said, because the 12.5×
figure came from a different subset (supra-domains only) and a stricter truth
(experimental evidence only).

| Ontology | assoc. | predictions | hits | hit rate | expected | enrichment (95% CI) | superseded |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| **go** (anchor) | 91,830 | 3,106,234 | 106,224 | 3.42% | 0.30% | **11.5× [11.1, 12.0]** | 11.3× |
| reactome | 34,397 | 760,073 | 1,430 | 0.19% | 0.02% | **11.4× [8.9, 14.6]** | 8.0× |
| cofactor | 291 | 1,404 | 235 | 16.74% | 4.72% | **3.5× [2.1, 4.5]** | 3.2× |
| subcellular | 6,340 | 172,679 | 3,798 | 2.20% | 0.59% | **3.7× [3.5, 3.9]** | 2.9× |
| keyword | 35,981 | 889,117 | 13,140 | 1.48% | 0.44% | **3.4× [3.2, 3.6]** | 1.7× |
| complex | 958 | 9,904 | 2 | 0.02% | ~0% | *artefact, see below* | 265× |
| disease | 27 | 90 | 0 | 0% | ~0% | *undefined* | undefined |
| ligand | — | — | — | — | — | *not testable, see below* | — |

(In-scope universe where it differs from all-domains; keyword and GO annotate
essentially every protein, so the two coincide.)

**The signal generalises, and Reactome is no longer behind GO.** Every ontology
with enough data enriches above 1 with the interval excluding it — dcGO's
association-finding is not a GO artefact. The correction changes one conclusion
outright: Reactome at **11.4× [8.9, 14.6]** now overlaps GO at **11.5×
[11.1, 12.0]**, so the earlier "GO remains strongest and Reactome follows" is
not supported. Reactome's interval is much wider (1,430 hits against GO's
106,224), so the honest statement is that the two are *indistinguishable at this
power*, not that Reactome matches GO.

The remaining ordering — subcellular 3.7×, keyword 3.4×, cofactor 3.5× — is a
band well clear of 1 but well below the two pathway/function vocabularies.
Keywords are no longer the outlier they appeared to be (1.7× → 3.4×): that gap
was contamination, not a property of the vocabulary. Their base rate is still
the highest of any layer (0.44%), which is what caps the achievable ratio.

**Three results that must not be quoted at face value:**

- **`complex` was an artefact, and the correction exposed it.** The superseded
  run reported 265× on 24 hits and an interval excluding 1, which was already
  flagged as a degenerate ratio (ComplexPortal averages ~1.5 proteins per
  complex, so the base rate rounds to zero and any hit divides by nearly
  nothing). With the contaminating proteins removed it falls to **2 hits** on
  9,904 predictions and the interval becomes **[0.00, 130.93]** — it now
  includes zero. There is no demonstrated signal in this layer at all. The
  earlier "detectable, magnitude meaningless" was too generous: it was not
  detectable either.
- **`disease` scored 0 hits on 369 predictions** — no signal, and enrichment is
  undefined because expected hits ≈ 0 as well. This is the 53-association t0 run
  playing out as predicted: 6,904 OMIM phenotypes over 5,029 proteins is too thin
  for contingency tables. The queued Disease-Ontology re-keying (see `TODO.md`)
  is the concrete fix — pool sparse OMIM terms into DO classes *before* testing.
- **`ligand` cannot be tested at this split at all.** UniProt introduced the
  structured `FT /ligand_id="ChEBI:…"` qualifier *after* 2021; the April 2021
  release used free-text `/note="ATP"`. The layer is therefore entirely post-2022
  annotation. Testing it needs a later t0 (2022_05 or 2023_01), which would be a
  shorter, non-comparable split.

**Controls and caveats.**

- **In-scope control.** A sparse ontology could enrich merely because its
  proteins are the ones that get curated at all, so every ontology is also
  scored against only the proteins it reaches by t1. `cofactor` is the sharp
  case: the hit rate rises 1.24% → 12.67% while enrichment holds at ~3× with the
  interval still excluding 1, so that signal is term-specific rather than
  scope-driven.
- **No evidence filter exists off GO.** GO trains on non-IEA and scores against
  experimental only; the UniProt layers have no such split, so an automated
  annotation added between snapshots counts as a hit. The anchor row bounds how
  much that matters: GO scores **11.5×** under the loose protocol against
  **12.5×** under the strict one, i.e. the looser truth did not inflate GO — but
  that is one ontology's worth of reassurance, not a general guarantee.
- Same look-ahead caveat as §2: architectures come from the current
  `protein2ipr`, so this is annotation-temporal, not prospective.

- [ ] **Open:** re-test `ligand`/`cofactor` at a 2023 t0, once the structured
      binding annotation exists in both snapshots.
- [ ] **Open:** repeat with `--supra-only` to isolate the emergent claim per
      ontology (the numbers above pool single domains and supra-domains).

---

## 3. Comparison to the original dcGO  *(reproducibility)*

A method claiming to implement dcGO must relate its output to the published one.

**What the original did** (from `docs/gks1080.pdf`, `docs/1471-2105-14-S3-S9.pdf`):
all completely-sequenced genomes (2,414 genomes + UniProt, >80M sequences);
**SCOP superfamily/family** domains via SUPERFAMILY HMMs, plus Pfam — *not*
InterPro directly; hypergeometric ≈ Fisher with BH-FDR at **FDR < 1e-3**
(stricter than our default 0.01); true-path propagation. Our run is human-only,
InterPro-entry-keyed, FDR<0.01.

**The identifier mapping is easier than it looks.** InterPro *integrates* both
SUPERFAMILY (SCOP-based) and Pfam as member databases, and `protein2ipr` column 4
carries the member signature (`SSFxxxxx` = SUPERFAMILY/SCOP, `PFxxxxx` = Pfam)
for every match. So this is not a disjoint domain universe.

**Resource check (2026-07-28).** Both dcGO websites are live, so this task is
unblocked:

| Resource | Status |
| --- | --- |
| `http://www.protdomainonto.pro/dcGO` (2023 site) | up — faceted search, hierarchy browser, enrichment tool. HTTP only, no HTTPS |
| `https://supfam.org/SUPERFAMILY/dcGO/` (original) | up — bulk downloads still served by `cgi-bin/dcdownload.cgi` (incl. `?outer=PFAM`) |
| `github.com/hfang-bristol/dcGO` | exists, last pushed 2023-05-01 |

There is also a **third dcGO paper** we had not been comparing against:
`docs/EMS185259.pdf` — Bao *et al.*, *The dcGO Domain-Centric Ontology Database
in 2023* (JMB 435:168093). It supersedes the 2013 database paper and changes what
"the original" means for this comparison:

* **Domains.** 2023 adds Pfam and InterPro alongside SCOP superfamily/family —
  so an InterPro-keyed comparison is now possible without re-keying. But the
  paper reports only *~1,000 Pfam and ~800 InterPro domains* against our 19,449
  InterPro entries in human; **verify that figure against the actual download
  before citing it**, since it may be an increment rather than a total.
* **Ontologies.** The 2023 set both grew and shrank. Added: MONDO, EFO, KEGG,
  Reactome, PANTHER, WikiPathways, MitoCarta, DGIdb, Open Targets tractability
  buckets, ENRICHR/TRRUST transcription factors, MSigDB hallmarks. **Dropped**
  from the 2013 set: EC, UniPathway, UniProt keywords, DrugBank ATC codes.
* **Consequence for §3.** Compare against 2023 for GO/Reactome, but the 2013
  release is the only comparator for EC / UniPathway / keywords. Our
  chemistry-level layers (`ligand`, `cofactor`, `rhea`) and `subcellular`,
  `tcdb`, `merops`, `cazy`, `complex`, `condensate` have **no counterpart in any
  dcGO release**, so for those the InterPro2GO-style and temporal tests are the
  only available validation.

- [x] Download the original dcGO / SUPFAM domain–GO associations.
      (`scripts/download_data.py --group dcgo-reference`; SHA-256 pinned in
      `config/settings.py`.)
- [x] Re-key our domain parser on the `SSF` signature
      (`run_dcgo_human.py --domain-key ssf`).
- [x] Report agreement on the shared domain space and characterize the deltas.

**Acceptance:** a table quantifying overlap with the original dcGO on mappable
domains, with a written explanation of the deltas.

---

### 3.1 Result (2026-08-04) — done, with the confounds stated first

Driver: `validation/compare_original_dcgo.py`. Metrics:
`validation/dcgo_comparison_{metrics,variants,by_aspect,by_domain,supra}_{manual,iea}.tsv`.

#### Read the confounds before the numbers

They are large, they are quantified, and they push in one direction — **against
recall**. Anyone reading "recall 0.07" as a statement about method quality has
been misled by the experiment, not by the method.

| # | Confound | Quantified |
|---|---|---|
| 1 | **Vintage.** Their tables are stamped 3 Apr 2016; our GOA is 2026. | **1,795** of the 18,666 GO terms they scored are now obsolete in GO. **4,518** of our 14,517 terms appear nowhere in their table, so 792 of our 6,829 significant pairs (11.6%) are not comparable in either direction. |
| 2 | **Species scope.** They used 2,414 genomes + all UniProt (>80M sequences); we use human only. | **69.4%** of the pairs they call significant and we do not (30,485 / 43,946) have **zero co-occurring human proteins** — no threshold, method or statistic could recover them. This is the single largest driver of the recall figure. |
| 3 | **Evidence policy.** Their IEA/evidence-code policy is **not stated** in any paper available to us. We do not know it; we did not assume it. | Bracketed by running both ways. `--evidence-filter manual` → precision 0.537, recall 0.069; `--evidence-filter all` (IEA included) → precision 0.552, recall 0.082. The unknown is worth ~1.5 precision points, so it does not change any conclusion. |
| 4 | **Reachable domain space.** InterPro integrates SUPERFAMILY at superfamily level only; there is no `fa`. | Only **1,561 of their 4,355** domains (**35.8%**) are reachable at all. The 2,794 SCOP-family entries are structurally out of scope. |
| 5 | **Their table is not a full test matrix.** `GO_mapping` covers 1.9% of the shared sunid × GO space. | Absence from their table is reported as its own category (`extra_not_in_their_table`), never folded into "they disagree". |

Two further confounds surfaced while building the comparison. Neither is in the
plan, and a naive implementation would have got both wrong.

**(a) Their published set is not `all_score < 1e-3`.** At the `sf` level they
score 404,288 pairs, of which 134,665 sit below their 1e-3 threshold — but they
*ship* 108,612 direct + 85,683 inherited. Every direct row bar one is below 1e-3
(direct ⊂ significant); **26,054 significant pairs (19.3%) are not shipped at
all**, removed by the further filtering their method applies on top of the FDR
(the relative/parental-background test and most-specific-level selection); and
**none** of the inherited rows is itself below 1e-3 — they are pure true-path
propagation onto ancestors. The comparison therefore uses **what they
published**, split direct vs. inherited, as the primary comparator, and reports
the naive re-threshold as one variant among three.

**(b) 80,826 of their 404,288 `sf` rows (20%) carry `all_score` exactly 1.0**,
which is the column's SQL `DEFAULT`. Those are indistinguishable from "never
actually tested". The clearest illustration is that P-loop NTPase
(`SSF52540`) → ATP binding (`GO:0005524`) — about as canonical as
domain–function associations get, and one we call at p = 2e-31 — carries
`all_score = 1.0` on their side and is not shipped, while its parent
`GO:0016887` (ATPase activity) *is* shipped as inherited. This caps how much any
rank correlation against their FDR column can mean, and it is reported rather
than worked around.

#### The two keyings, run end to end

`uv run python run_dcgo_human.py [--domain-key ssf] --num-cores 8`, human, GO,
`--evidence-filter manual`, FDR < 0.01:

| | `--domain-key interpro` (default) | `--domain-key ssf` |
|---|---:|---:|
| Proteins in the universe | 18,908 | **12,316** (−34.9%) |
| Distinct single domains | 19,449 | **911** (−95%) |
| Domain features (single + supra) | 103,167 | 3,553 |
| GO terms | 16,389 | 14,517 |
| Fisher tests | 1,690,803,963 | 51,578,901 |
| Significant (FDR < 0.01) | 165,618 | 13,771 |
| BH raw-p cutoff | 9.79e-07 | 2.66e-06 |
| Wall clock (Fisher / BH / total) | 15.2 / 50.5 / **68.8** min | 0.5 / 1.3 / **1.8** min |

(Side observation, not part of §3: at 1.69 B tests the run is dominated by
`benjamini_hochberg_correction`, which walks a Python loop over every p-value —
50 of the 69 minutes. It is 3× the cost of the 1.7 M tests/s Fisher stage and is
the obvious next optimisation. It affects the default keying only.)

The trade is exactly the one the original made: **breadth collapses ~20×, depth
per domain rises** (median 4 proteins per superfamily vs 1 per InterPro entry).
SSF keying is the right lens for this comparison and the wrong default for the
pipeline. SSF↔InterPro is a 1:1 bijection over human data (911 ↔ 911, no
many-to-one either way), so every SSF-keyed row carries its InterPro entry in a
trailing `interpro_id` column for cross-referencing.

#### Agreement, single domains

Shared space: **904 / 911 (99.2%)** of our superfamilies are in their table
(the 7 absentees are small superfamilies they never associated with any GO term
— CENP-B dimerisation, HBS1-like, GTP cyclohydrolase I feedback regulatory
protein, …; listed in full in `dcgo_comparison_metrics_manual.tsv`);
9,999 shared GO terms.

Primary comparison — ours at FDR < 0.01 vs **their published direct** set:

| | value |
|---|---:|
| Our significant pairs (in shared space) | 6,037 |
| Their significant pairs (in shared space) | 47,189 |
| Shared | 3,243 |
| **Precision (ours also called by them)** | **0.537** |
| Recall (theirs also called by us) | 0.069 |
| Jaccard | 0.065 |

All six threshold × definition variants, none selected after the fact:

| our threshold | their definition | ours | theirs | shared | precision | recall |
|---|---|---:|---:|---:|---:|---:|
| FDR<0.01 | published, direct | 6,037 | 47,189 | 3,243 | 0.537 | 0.069 |
| FDR<0.001 | published, direct | 4,478 | 47,189 | 2,530 | 0.565 | 0.054 |
| FDR<0.01 | published, direct+inherited | 6,037 | 77,652 | 3,591 | 0.595 | 0.046 |
| FDR<0.001 | published, direct+inherited | 4,478 | 77,652 | 2,799 | 0.625 | 0.036 |
| FDR<0.01 | `all_score` < 1e-3 | 6,037 | 58,529 | 3,561 | 0.590 | 0.061 |
| FDR<0.001 | `all_score` < 1e-3 | 4,478 | 58,529 | 2,724 | 0.608 | 0.047 |

Precision sits in a narrow **0.54–0.63** band across every variant, and tightening
our threshold to theirs moves it by ~3 points. Per aspect (primary variant):
CC 0.623 > MF 0.544 > BP 0.496. Per domain, over the 190 superfamilies where we
make ≥10 calls, median precision is 0.549 (IQR 0.455–0.634); only 2 have zero
agreement and 7 exceed 0.8 — disagreement is spread, not concentrated in a few
pathological families.

*Rerun of 2026-12-01* (production matrix from commit `511e525`, SUPERFAMILY
key, `manual` evidence;
`results/production_2026-12-01/dcgo_comparison/dcgo_comparison_*_manual.tsv`,
git-ignored, on outsee4). The single-domain input is not the one above: the
method fixes of 2026-10-15 changed it to 7,556 significant single-domain
pairs, 6,632 of them in the shared space. Primary variant: theirs 46,789,
shared 3,488, precision 0.526, recall 0.075, Jaccard 0.070. Across the six
variants precision runs from 0.526 (FDR < 0.01, published direct) to 0.619
(FDR < 0.001, direct + inherited), so the low end now falls below the 0.54
quoted above. Per aspect (primary variant): CC 0.611, MF 0.531, BP 0.487.
The committed tables (`validation/dcgo_comparison_*_manual.tsv`) are still
those of 2026-08-04.

*Rerun of 2026-12-22, trained on all species* (D9; SUPERFAMILY key,
`manual` evidence, `results/production_2026-12-22/` (git-ignored, on outsee4;
SUPERFAMILY cells from commit `40ae888`, Pfam and InterPro from `1551c1a`,
which differ only in the matrix's resume check), evaluated against the
all-species universe of 995,426 proteins and 1,261 shared superfamilies;
`recomputation_max_relative_deviation = 4.62e-07`). Our single-domain
associations in the shared space rise from 6,632 to 54,167, so the comparison
now sets two all-species sets side by side (theirs is still 2016). Primary
variant: theirs 61,593, shared 16,171, precision 0.299, recall 0.263, Jaccard
0.162. Across the six variants precision runs from 0.299 to 0.402 (FDR <
0.001, theirs FDR < 0.001). Per aspect: MF 0.348 / recall 0.374, CC 0.326
/ 0.358, BP 0.275 / 0.218. Supra-domains: 9,650 observed, 981 shared
(architecture precision 0.102); over the 964 compared architectures,
association precision 0.288 / recall 0.188 (7,276 / 25,231). Precision falls
because we now report roughly eight times as many associations in the shared
space; the shared count rises nearly fivefold and recall more than threefold.

#### Where the disagreement actually is

This is the part a set intersection cannot tell you, and it is why the
per-pair FDR in `Domain2GO.sql.gz` was worth parsing.

**Pairs they call and we do not (43,946)** — our Fisher p recomputed for each,
on the same universe the run used (recomputation verified against the pipeline's
own p-values to 4.9e-7 relative):

| bucket | n | share |
|---|---:|---:|
| Zero co-occurring human proteins — unreachable | 30,485 | 69.4% |
| Supported, p < 0.05 but above our BH cutoff (2.66e-6) | 9,096 | 20.7% |
| Supported, p ≥ 0.05 — we genuinely see nothing | 4,365 | 9.9% |

So **90% of our "misses" are explained by the species-scope confound plus
sub-threshold signal in the right direction** (median p for supported misses:
0.015). Only ~10% are pairs where human data is available and shows nothing.

**Pairs we call and they do not (2,794):**

| bucket | n |
|---|---:|
| Never scored by them (absent from `GO_mapping`) | 735 |
| They published it, but as a true-path-**inherited** annotation | 348 |
| They scored it below 1e-3 but did not ship it | 318 |
| They scored it in 1e-3 … 0.05 ("nearly called it too") | 586 |
| They scored it > 0.5 | 569 |

#### Calibration (threshold-independent)

Spearman of our −log10(p) against their −log10(FDR), our p recomputed for every
pair they scored in the shared space:

| population | n | ρ |
|---|---:|---:|
| All pairs they scored | 171,006 | 0.127 |
| … with ≥1 co-occurring human protein (drops the a=0 mass confound 2 makes invisible to us) | 48,034 | **0.467** |
| … and excluding their `all_score = 1.0` column default (confound b) | 41,065 | 0.398 |

So on pairs where both sides genuinely have a number, our ranking and theirs
correlate at ρ ≈ 0.4–0.47: clearly related, far from interchangeable. Against
their `all_hscore_max`: ρ = 0.019 all / 0.224 supported — but that column is a
max over the GO subtree on published rows only, not the same quantity as a
p-value, so little should be read into it.

#### Supra-domains — the novel part

Nothing else in this plan gives our supra-domain machinery an external
reference. `SP2GO.txt` does.

| | value |
|---|---:|
| Supra-domain architectures we observe in human | 2,642 |
| … with ≥1 significant association | 1,107 |
| Their supra-domain architectures | 7,163 |
| Shared, exact N→C order | 1,335 (precision 0.505) |
| Shared, order-insensitive | 1,267 (precision 0.539) |
| Architectures compared (both sides, shared GO terms) | 709 |
| Our associations on those / theirs (direct) | 4,320 / 41,574 |
| Shared associations | 2,226 |
| **Supra precision (ours in theirs, direct)** | **0.515** |
| Supra recall | 0.054 |
| Supra precision vs their direct + inherited | 0.553 |

Order convention on their side is undocumented, so both the exact-order and
order-insensitive variants are reported; the difference is small (0.505 vs
0.539), which suggests our N→C convention broadly matches theirs. **Our
supra-domain associations agree with the published ones at essentially the same
rate as our single-domain ones (0.515 vs 0.537)** — the supra-domain machinery
is not producing a different quality of output from the single-domain path.

*Rerun of 2026-12-01, supra-domains under the rule of 2026-11-30* (§5, "D2";
the exact-repeat rule is the only part that applies under the SUPERFAMILY
key). 1,327 combinations observed, 537 of them with a significant
association; 527 of the 1,327 are also theirs (architecture precision
0.397); 278 compared on shared GO
terms, ours 1,711 associations, theirs 14,851, shared 753: **supra precision
0.440** (0.473 against their direct + inherited), recall 0.051. These are not
like for like with the 0.515 above, which was computed on the earlier
contiguous combinations of the 2026-08-04 run, and the comparison of 2026-12-01
counts 5,534 of their architectures where the table above counts 7,163. On
the rerun, supra-domain associations agree with theirs less often than
single-domain ones (0.440 against 0.526).

#### Verdict: §3 is closed for GO, on the `sf` half of their domain space

What is now established: the domain universes join cleanly (99.2% of our
superfamilies), our associations agree with the published ones at ~54–63%
precision on every reasonable definition of "their significant set", the
disagreement is diagnosed rather than merely counted (90% of misses are
species-scope or sub-threshold), and the supra-domain machinery is externally
corroborated for the first time.

What is **not** established, and should not be claimed:

* **Nothing about recall.** The comparison cannot measure it — a human-only
  universe cannot reach 69% of their calls at any threshold.
* **Nothing about the SCOP-family (`fa`) half** of their release, or about the
  Pfam-keyed release. Reachable only by adding a `pfam` domain key (the parser
  seam now supports it: add one entry to `SIGNATURE_PREFIXES`).
* **Nothing about the 2023 dcGO release.** It publishes no bulk download; only
  the 2013 tables are comparable at scale.
* **Nothing about the non-GO ontologies.** `Domain2EC.txt`, `Domain2KW.txt`,
  `Domain2UP.txt` exist and are the only comparator for our EC / keyword /
  UniPathway layers; they were not used here.
* The surprise score's **novelty discount is InterPro2GO-based** and reports
  `no-reference` for every SSF-keyed candidate. `scripts/rank_surprising_associations.py
  --domain-key ssf` runs, but its novelty factor is inert.

- [ ] **Open:** extend to `--domain-key pfam` and to `Domain2EC` / `Domain2KW` /
      `Domain2UP` for the non-GO layers.

---

## 4. Current component ablation *(2026-10-05 runs, 2026-10-06 evaluation)*

This section reports the ablation rerun of 2026-10-05, made after the input
cleanup gained the `replaced_by` remap (obsoleted GO ids with an official
successor are now remapped instead of dropped: 417 terms, 4,497 training
pairs rescued; held-out AUPRC improved in 36/36 rung × cell comparisons and
no conclusion changed). It supersedes the 2026-09-01 run from commit
`3f37558`, which itself replaced earlier measurements of an implementation
that no longer exists. The committed `validation/ablation_*.tsv` and
`validation/ablation_manifests/` reflect the current run; the same ladder
rerun under `--domain-key ssf` and/or `--evidence-filter all` lives in
`validation/ablation_cells/` (see `RELATIVE_INFERENCE_REPORT.md` §4.2).
The evaluation was regenerated on 2026-10-06: `validation/ablation.py` now
applies the training's retired-id cleanup (`alt_id`, `replaced_by`) to both
GAFs, and takes `--evidence-filter` so the no-knowledge cohort and IC are
built from the evidence each cell trained on (it refuses to run if a rung's
manifest disagrees). Both gaps had let proteins with 2021 knowledge into the
cohort. It was regenerated again on 2026-10-07, after the CAFA-evaluator
cross-check (end of this section) found that the threshold sweep left the
sparse top of the score range unsampled; every number below is from that run.

### Design

Training uses archived human GOA release 205; evaluation uses the current human
GOA with experimental evidence only and the CAFA no-knowledge cohort. All
inference configurations were rerun from scratch. The experiment is a factorial
over the three independent hierarchy stages on the supra-domain model:

| rung | input annotations propagated | relative inference | inferred associations propagated |
|---|---:|---:|---:|
| `supra` | no | no | no |
| `supra_input` | yes | no | no |
| `supra_relative` | no | yes | no |
| `supra_output` | no | no | yes |
| `supra_input_relative` | yes | yes | no |
| `supra_input_output` | yes | no | yes |
| `supra_relative_output` | no | yes | yes |
| `full` | yes | yes | yes |

A separate `single` rung measures the effect of adding supra-domains. Every
hierarchy combination is a complete pipeline run; no post-hoc legacy rung is
constructed. Scores are `-log10(q)` for every primary comparison in the tables
of this section. (From 2026-11-30 `validation/ablation.py` transfers every
rung on the h-score and reports `-log10(q)` beside it as `<rung>__q`; that
change was decided after these tables had been read. See §5, "Phase A
decisions".) Results cover
BP, MF and CC at IC floors 0, 2 and 4, with 1,000 paired protein bootstraps.
The supra rung also uses 200 seeded domain-label permutations.

The scored cohorts contain 298 BP, 406 MF and 436 CC proteins before IC
filtering. Run manifests are in `validation/ablation_manifests/`; machine-readable
results are:

- `validation/ablation_metrics.tsv`
- `validation/ablation_paired_bootstrap.tsv`
- `validation/ablation_permutation_null.tsv`
- `validation/ablation_selection_counts.tsv`
- `validation/ablation_provenance.tsv`

### Results

The domain signal is real: the supra model beats all 200 shuffled mappings for
both F_max and AUPRC in all nine aspect × IC cells (18/18 empirical
`p = 1/201`).

Supra-domains themselves have little protein-centric effect. Relative to single
domains, their F_max change is significant in none of nine cells; AUPRC
improves significantly in two.

The three hierarchy stages do not behave as one component:

- **Input propagation is context-dependent.** Added directly to supra it
  is mixed: F_max rises in six of nine cells (one significant); AUPRC rises
  in seven (one significant) and falls in two (one significant). Added to
  relative inference plus output propagation, it improves F_max and AUPRC
  in all nine cells (eight significant each).
- **Relative inference is the main negative component on this benchmark.**
  Added directly to supra, it lowers F_max and AUPRC in all nine cells,
  significantly in seven and nine. Added to input plus output propagation, it lowers
  F_max in eight of nine cells (five significant) and AUPRC in eight of nine
  (all eight significant).
- **Output True Path propagation is not uniformly harmful.** Added directly to
  supra, both metrics are mixed: each rises in five of nine cells (two
  significantly) and falls in four (one significantly). Added after input
  propagation and relative inference, it raises F_max and AUPRC in six of nine
  cells, significantly in two and three respectively.

**Caveat on the rungs with relative inference but no input propagation**
(`supra_relative`, `supra_relative_output`, and so every contrast above that
involves them). Those runs skip the pipeline's input cleanup, so their tables
keep 2021 GO ids. An id the 2026 DAG no longer contains has no parents, and a
parentless term skips the relative test (`src/relative_inference.py` gives it
relative p = 0, as for a root). `supra_relative` keeps 8,544 retired-id
associations, 79% as many as `supra` (10,816), against 19% of all associations
(30,700 of 163,153), so they make up 28% of its table. Since the 2026-10-07
retired-id fix (below) those associations are scored. So these contrasts
measure a relative stage that more than a quarter of the scored table never
went through, and they probably understate its cost. The input-propagated
contrasts (`supra_input` → `supra_input_relative`, `supra_input_output` →
`full`, the report's) are not affected: those runs clean their input before
testing.

There is no single winning configuration across all cells. The full
paper-parity pipeline is best only for MF at IC 0. Input plus output
propagation is best for BP and CC at IC 0 on both metrics, and on AUPRC in seven
of nine cells; input propagation alone has the best F_max for BP at IC 2/4 and
MF at IC 4. Single domains remain best for CC at IC 4 on F_max (output
propagation alone, narrowly, on AUPRC).

### Decision

Do not describe “True Path” as beneficial or harmful as a unit. Input
propagation, relative inference and output propagation are separate operations
with different effects. On this temporal benchmark, relative inference requires
the strongest justification and should not be enabled by default merely for
paper parity. The primary configuration must be pre-specified against an
untouched final evaluation rather than selected from these cells.

### Evaluator cross-check against CAFA-evaluator (2026-10-07)

Our protein-centric metrics are home-grown (`temporal_benchmark.py` +
`resampling.py`), so they were checked against the reference implementation,
CAFA-evaluator (`cafaeval` 1.3.0, Piovesan et al. 2024; in the `dev`
dependency group). `validation/check_evaluator_cafaeval.py` rebuilds the
committed `ipr_manual` cell with `ablation.py`'s own functions — same cohort,
truth, p-score transfer and IC floor — exports all 15 scored methods to CAFA
format and scores them with `cafaeval` on the same `go-basic.obo` (sha256
checked against `validation/ablation_manifests/`): 15 methods × 3 aspects ×
3 IC floors = 135 cells, in `validation/evaluator_crosscheck.tsv` (ours,
cafaeval, difference).

**What cafaeval recomputes itself.** It gets the *unpropagated* 2026 truth and
propagates it over its own parse of the ontology (`is_a` + `part_of`, obsolete
terms dropped). It max-propagates our predictions again. Our IC goes in as its
information-accretion weights. It has no IC floor, so the floor is applied
through its `Graph.toi` (the term set its `-no_orphans` option restricts),
and each floor gets its own ground-truth file holding only that floor's
cohort.

**It found two bugs in our evaluator, both fixed, with every §4 table
regenerated:**

1. **The threshold sweep missed the top of the score range.** It took 51
   quantiles of the pooled scores. The naive baseline gives every protein the
   same term frequencies, nearly all near zero, so no cutoff fell between
   ~0.03 and the top term. Naive's F_max was read off the wrong operating
   point (IC≥0: BP 0.093, MF 0.472, CC 0.368; now 0.245, 0.719, 0.593).
   The sweep now adds 101 evenly spaced values. Against the exact curve
   (every distinct score a threshold) the largest error over the 90
   non-sensitivity cells fell from 0.247 to 0.004 in F_max, 0.086 to 0.0007
   in AUPRC and 3.2 to 0.12 in S_min (`validation/metric_conventions.tsv`,
   columns `*_exact` and `*_quantile_sweep`; the 135 cells with the
   sensitivity variants: 0.0045, 0.0010, 0.12). The rungs barely moved
   (F_max ≤ +0.005 here); the naive comparison did — see the correction
   under §2.
2. **Predictions on retired GO ids were dropped.** Runs trained without
   input propagation skip the pipeline's input cleanup, so five rungs
   (`single`, `supra`, `supra_relative`, `supra_output`,
   `supra_relative_output`) still carry 2021 ids: 6.6% of `supra`'s
   associations. Scoring dropped them, after they had already taken part in
   the p-score's per-protein scaling; cafaeval maps merged ids to the live
   term. They are now mapped (alt_id, then replaced_by) before transfer, as
   the GAFs already were. None of the report's four configurations is
   affected.

**After the fixes, the implementations agree:**

| check | result (135 cells) |
|---|---|
| propagated truth, term by term | 0 mismatches |
| predictions after cafaeval's propagation, term by term | 0 mismatches |
| cohort size per cell | identical |
| precision / recall / coverage / S curves, at our own thresholds and on a 0.001 grid | max \|Δ\| 5.7 × 10⁻⁹ |

**Reported metrics** (cafaeval run as `cafa_eval` runs it: `th_step` 0.001,
ten times finer than its default, zero-coverage thresholds dropped) differ only
through the threshold set:

- **F_max:** max |Δ| 0.0027 in the 118 cells whose optimum is at τ ≥ 0.001 —
  threshold-sampling noise, in both directions (cafaeval higher in 68, ours in
  28). In the other 17 the optimum is below 0.001 (8 of them at exactly 0),
  which a CAFA grid cannot reach, and ours is higher by up to 0.026 (CC IC≥2,
  `supra_input`). That cell is the report's Base in the one aspect × IC cell
  where relative inference raises F_max, so the convention decides a
  conclusion there — see "How much the conventions matter" below.
- **S_min:** within 0.8% everywhere (max |Δ| 0.26 bits on values of 12–89).
- **Coverage at F_max:** identical wherever the two pick the same τ.
- **AUPRC:** cafaeval computes none; our trapezoid on its curve is lower in
  129 of 135 cells, by up to 0.134 (naive, MF IC≥0). Nearly all of that is
  our predict-nothing point, not the τ < 0.001 range: our sweep ends at a
  sentinel above every score, where no protein predicts anything (recall 0,
  precision 0), and the trapezoid runs from there to the strictest real
  cutoff, adding r_top × p_top / 2. cafaeval's curve has no zero-coverage
  row, so it has no such point. With that point dropped from ours
  (`auprc_no_anchor` in `validation/metric_conventions.tsv`), the two agree
  within 0.008 in all 135 cells (0.0004 for naive).

**Convention differences, kept and documented rather than "fixed":**

- **τ = 0 and the range below `th_step`.** The p-score's per-protein min-max
  scaling gives each protein's weakest term exactly 0, and when one
  association dominates a protein, most of its terms land below 0.001. Our
  sweep starts at the minimum score, so "predict every transferred term" is an
  operating point; in CAFA format a zero score means "not predicted" and the
  grid starts at `th_step`.
- **S weights.** Ours are marginal IC (−log₂ of a term's propagated t0
  frequency); CAFA's S_min uses information accretion (IA, conditional on the
  parents). Handing our IC to cafaeval as IA reproduces our S exactly, which
  checks the arithmetic, not the choice. Marginal IC counts an ancestor
  chain's information again at every level, so our S_min values are larger
  than and not comparable to published CAFA S_min.
- **cafa_eval's own best-S table** (1.3.0) minimises the *unweighted*
  (term-count) S even when an IA file is given; the comparison above uses its
  IA-weighted `s_w` column.
- **Precision, recall and coverage** follow CAFA exactly: precision averaged
  over the proteins with ≥ 1 prediction at τ, recall over the whole cohort
  (unpredicted proteins count as zero), coverage the share with a prediction.
- **AUPRC:** trapezoid over (recall, precision) points, the higher precision
  kept at tied recall, no interpolated precision, nothing extrapolated towards
  recall 1. Towards recall 0 the predict-nothing point (recall 0, precision
  0) closes the area at the origin, a triangle of r_top × p_top / 2 below
  the strictest real cutoff. This was not stated before 2026-10-07 (the old
  wording said "no extrapolation to recall 0"), and it is in every AUPRC
  `temporal_benchmark.py` and `resampling.py` have produced since §2. It is
  worth up to 0.133 for
  naive (MF IC≥0), up to 0.033 for a rung (`single`, MF IC≥2) and up to
  0.016 for the report's four configurations (`auprc_anchor`). It differs
  between rungs, so it moves contrasts — see below. The alternatives move
  them too: with no point at recall 0 the range below r_top earns nothing,
  and an average-precision step would credit it with the full r_top × p_top.
  The convention is kept here and stated; which one the paper reports is an
  open decision (TODO.md).
- **The IC floor changes the cohort.** It restricts truth and predictions to
  terms with IC ≥ the floor; proteins left with no truth leave the cohort
  (proteins left with no prediction stay, as misses). Cohorts at IC 0/2/4 are
  BP 298/298/292, MF 406/159/151, CC 436/298/210, so floors are not compared
  on the same proteins.

**How much the conventions matter.** `validation/check_metric_conventions.py`
re-scores the committed cell under the two conventions above — F_max only at
τ ≥ 0.001 (CAFA's grid floor) and AUPRC without the predict-nothing point —
and reruns every committed paired contrast on the same 1,000 bootstrap
resamples (it refuses to write unless it first reproduces the committed
metrics and intervals). Output: `validation/metric_conventions_paired.tsv`.
Over the 207 contrast cells per metric (23 comparisons × 9 cells):

- **F_max at τ ≥ 0.001:** significance changes in 5 cells, all gains, four
  of them CC IC≥2, where `supra_input` and `supra_relative` have their best
  cutoff below 0.001 (τ = 0.00007 and 0). One of them is the report's:
  **`supra_input` → `supra_input_relative` (Base → Base + relative) in CC
  IC≥2 goes from +0.011, not significant, to +0.039, significant** (95% CI
  +0.012 to +0.056; on cafaeval's own 0.001 grid, +0.035). Relative
  inference added to supra then lowers F_max significantly in eight of nine
  cells rather than seven. No significant contrast changes sign.
- **AUPRC without the anchor:** significance changes in 9 cells (4 gained,
  5 lost), and 10 non-significant contrasts change sign. For the report's
  two contrasts the counts hold (`supra_input` → `supra_input_relative`:
  lower in 8 of 9, 5 significantly, 1 significant gain;
  `supra_input_output` → `full`: unchanged), but cells move: MF IC≥2 goes
  from −0.048 (significant) to −0.031 (CI −0.060 to +0.000), and CC IC≥0
  from −0.006 to −0.009 (significant). Naive still leads every dcGO
  configuration on AUPRC at IC≥0 in all three aspects without its anchor
  (BP 0.141 vs at most 0.124, MF 0.286 vs 0.213, CC 0.470 vs 0.245), but by
  less (with it: 0.155 vs 0.130, 0.419 vs 0.217, 0.541 vs 0.248).

**Found on the way, not changed here:** in the runs without input
propagation, retired GO ids skip the relative test, so 28% of
`supra_relative`'s table never went through it (the caveat under Results).
A training-side question for the non-input rungs; it does not touch the
report's configurations.

Regenerate (≈ 50 min on 8 × 2 cores, then ≈ 7 min on 9). These are the
commands that made the committed tables. The current checkout refuses them:
the runs under `results/ablation-replacedby/` were trained before 2026-10-15
(supra-domains from adjacent rows, h-score on the old 1–100 scale), and the
evaluators now rebuild supra-domains as unordered combinations only. Run them
from the revision the tables were committed at:

```bash
uv run python validation/check_evaluator_cafaeval.py \
    --t0-gaf data/raw/goa_archive/goa_human.gaf.205.gz \
    --t1-gaf data/raw/goa_annotations/goa_human.gaf.gz \
    --run-dir results/ablation-replacedby/ipr_manual \
    --work-dir results/ablation-cafaeval/ipr_manual
uv run python validation/check_metric_conventions.py \
    --t0-gaf data/raw/goa_archive/goa_human.gaf.205.gz \
    --t1-gaf data/raw/goa_annotations/goa_human.gaf.gz \
    --run-dir results/ablation-replacedby/ipr_manual
```

### Regenerating a cell, and the t0 InterPro rerun

Each rung is the command its manifest records, with the training GAF passed
explicitly (the committed runs read it through a link at the default GAF path,
which is why their `gaf` input carries the current-release `source_url`; the
SHA-256 `69ae7d90…` is the identity). That path now holds the 2026 GAF — the
held-out labels — so a replay without `--gaf` trains on them; the evaluator
refuses such a run, because it checks each manifest's GAF SHA-256 against
`--t0-gaf`:

```bash
uv run python run_dcgo_human.py --num-cores 8 \
    --output-dir results/ablation-replacedby/ipr_manual/<rung> <rung flags> \
    --gaf data/raw/goa_archive/goa_human.gaf.205.gz
uv run python validation/ablation.py \
    --t0-gaf data/raw/goa_archive/goa_human.gaf.205.gz \
    --t1-gaf data/raw/goa_annotations/goa_human.gaf.gz \
    --run-dir results/ablation-replacedby/ipr_manual --output-dir <eval dir>
```

These cells still read **current** domain architectures
(`protein2ipr_human.dat.gz`, cut from InterPro `current_release` as downloaded
2026-07-07) in training and in the transfer step — temporal look-ahead on the
domain side (TODO.md P0). `scripts/run_t0_interpro_ablation.py` reruns the
`ipr_manual` cell on InterPro 85.0 (2021-04-08, the last release before GOA
205): it cuts a human subset of the archived `protein2ipr` selected by the t0
*and* t1 GAFs, runs the nine recorded rung commands with `--gaf`/`--interpro`
added, and evaluated into `validation/ablation_cells/ipr_manual_t0interpro/`
(since 2026-11-30 its default destination is a new cell,
`ipr_manual_t0interpro_v3`, and it refuses the committed ones).
The evaluation keeps the committed cell's cohort (`--cohort-interpro`): a
no-knowledge protein with no InterPro 85.0 domain is scored as a miss, not
dropped, so the cell pays for coverage it lacked in 2021
(`ablation_selection_counts.tsv` counts those proteins). `validation/ablation.py`
refuses to score a rung whose manifest records a different `protein2ipr` than
its `--interpro`, or a different GAF than its `--t0-gaf`.

The rerun is domain- and annotation-dated, **not** free of look-ahead. Seven of
the nine rungs (all but `single` and `supra`) read `go-basic.obo` 2026-06-15
during training — for input or output propagation and the parental
background — and the input-propagation rungs remap t0 terms obsoleted since
2021 to their 2026 successors (74 alt_id and 417 replaced_by terms in the
committed cell). The residual favours the hierarchy stages the ablation
compares, so the results must not be called prospective. Results in the next
subsection.

### t0 InterPro architectures: three arms (2026-10-07)

**Design.** Three arms of the `ipr_manual` cell. Each is the nine committed
rung commands trained on GOA release 205 (`--gaf`); they differ only in the
protein2ipr subset read in training and in the transfer step:

| arm | protein2ipr | proteins selected by | subset: proteins / InterPro entries | eval tables |
|---|---|---|---|---|
| baseline (committed) | current (downloaded 2026-07-07) | t1 GAF, non-IEA | 18,909 / 19,534 | `validation/ablation_*.tsv` |
| control | current | t0 ∪ t1 GAFs, any evidence | 19,523 / 19,771 | `validation/ablation_cells/ipr_manual_selctrl/` |
| t0 | InterPro 85.0 (2021-04-08) | t0 ∪ t1 GAFs, any evidence | 19,394 / 17,061 | `validation/ablation_cells/ipr_manual_t0interpro/` |

So control − baseline isolates the protein selection, and t0 − control
isolates the InterPro release: the domain-architecture look-ahead. The t0
arm learns fewer associations (`supra_input`: 436,620 over 23,379 features,
against 491,823 over 27,457 for control). All three are scored on the
committed cell's cohort (`--cohort-interpro data/interim/protein2ipr_human.dat.gz`):
298 BP, 406 MF and 436 CC proteins. Of these, 19 / 16 / 14 have no
InterPro 85.0 domain. They get no t0 prediction and count as misses (0 in
the control arm). The naive baseline is therefore identical in every arm.
`validation/compare_t0_interpro.py` pairs the arms on those proteins: one
1,000-replicate paired bootstrap per aspect × IC cell, over the
four configurations of `RELATIVE_INFERENCE_REPORT.md` and naive, drawn from
the same resamples as the per-arm cells. Output:
`validation/ablation_cells/t0_interpro_comparison.tsv`. It refuses to write
unless every arm reproduces its committed `ablation_metrics.tsv` and the arms
share one cohort, one IC table and one naive baseline. Both checks passed.

**Base (`supra_input`) per arm**, and the InterPro-release contrast
(\* = paired 95% CI excludes 0):

| cell | F_max: baseline / control / t0 | t0 − control (95% CI) | AUPRC: baseline / control / t0 | t0 − control (95% CI) |
|---|---|---:|---|---:|
| BP 0 | 0.243 / 0.244 / 0.238 | −0.006 (−0.018, +0.005) | 0.120 / 0.120 / 0.113 | −0.007 (−0.017, +0.002) |
| BP 2 | 0.193 / 0.193 / 0.187 | −0.006 (−0.015, +0.006) | 0.076 / 0.076 / 0.069 | −0.007 (−0.016, +0.001) |
| BP 4 | 0.135 / 0.138 / 0.138 | +0.000 (−0.006, +0.007) | 0.036 / 0.036 / 0.035 | −0.001 (−0.005, +0.002) |
| MF 0 | 0.363 / 0.366 / 0.360 | −0.005 (−0.014, +0.003) | 0.175 / 0.176 / 0.172 | −0.004\* (−0.008, −0.001) |
| MF 2 | 0.356 / 0.357 / 0.335 | −0.022\* (−0.038, −0.004) | 0.218 / 0.218 / 0.208 | −0.010\* (−0.019, −0.002) |
| MF 4 | 0.338 / 0.338 / 0.325 | −0.013\* (−0.027, −0.000) | 0.200 / 0.199 / 0.193 | −0.007 (−0.015, +0.000) |
| CC 0 | 0.371 / 0.370 / 0.366 | −0.004 (−0.013, +0.002) | 0.207 / 0.207 / 0.200 | −0.007\* (−0.013, −0.003) |
| CC 2 | 0.194 / 0.193 / 0.190 | −0.004 (−0.010, +0.002) | 0.058 / 0.058 / 0.054 | −0.004\* (−0.008, −0.001) |
| CC 4 | 0.128 / 0.128 / 0.126 | −0.001 (−0.012, +0.005) | 0.036 / 0.036 / 0.031 | −0.005\* (−0.010, −0.001) |

- **Protein selection barely moves the estimates.** Control − baseline is
  within ±0.003 for Base, and within −0.003 to +0.008 (F_max) and −0.001 to
  +0.005 (AUPRC) across all four configurations. A few of these differences
  are significant only because the two arms are almost identical, so the
  intervals are very narrow. It does move borderline significance calls:
  9 of the control arm's 414 paired calls differ from the committed cell's
  (22 for the t0 arm), none with a change of sign. Two are supra − single
  F_max, a significant loss in the control arm at MF IC 0 (−0.012, 95% CI
  −0.022 to −0.001) and CC IC 2 (−0.004, −0.010 to −0.001); no supra − single
  F_max cell is significant in the baseline or t0 arm. A single cell's
  significance call is that fragile; the patterns below are what the arms
  support.
- **Dating the architectures costs a little, mostly in MF.** Across the four
  configurations, t0 − control is lower in 32 of 36 F_max comparisons
  (11 significant, none significantly higher). It is lower in 36 of 36 AUPRC
  comparisons (18 significant). The largest drops are 0.023 F_max and 0.018
  AUPRC. Some of the cost is coverage: 14–19 cohort proteins per aspect had no
  2021 domain. Scored instead on its own cohort (no-knowledge proteins with an
  InterPro 85.0 domain: 280 / 392 / 422), t0 Base is within 0.011 of the
  committed cell. That comparison is not paired, because the cohorts differ
  (`validation/ablation_cells/ipr_manual_t0interpro_owncohort/`). In short,
  current architectures inflated the committed absolute numbers by up to
  about 0.02.
- **No conclusion changes.** In the t0 arm, the supra model beats all 200
  shuffled mappings in 18/18 cell × metric tests (`p = 1/201`), as in the
  other two arms. Supra-domains do not change F_max significantly in any cell.
  Relative inference, added directly to supra, lowers both metrics in all nine cells
  (eight significant on each). Added to input + output propagation it lowers
  F_max in 8 of 9 (5 significant) and AUPRC in 8 of 9 (7 significant; the MF
  IC 0 gain stays). Input propagation rescues the relative rungs: `full` vs
  `supra_relative_output` is higher in 9/9 cells on both metrics (6 and 8
  significant). Base → Base + relative, the report's spine, keeps its
  significance pattern. F_max is lower in 7 of 9 cells (5 significant, none
  significantly higher); AUPRC is lower in 8 of 9 (5 significant, with MF IC 0
  significantly higher). These are the same significant cells, in the same
  direction, as the committed cell. The only sign change is CC 0 F_max (−0.004 →
  +0.002, neither significant). The best rung still varies by cell. Input +
  output is best on both metrics for BP 0, BP 2 and CC 2. Input alone is best
  on both for BP 4, MF 2 and MF 4. `full` is best for MF 0, output alone for
  CC 0. At CC 4, single domains have the best F_max and output alone the best
  AUPRC.

**What this does and does not remove.** It removes the domain-side look-ahead
from training and transfer in this one cell: both read InterPro 85.0, released
13 days before GOA 205. Which proteins are scored still depends on the current
release, because the cohort is the committed cell's (a domain in the 2026
`protein2ipr`). That biases against t0 (its 19 / 16 / 14 misses); the
own-cohort run is free of it and makes the same significance calls for
Base → Base + relative in 9/9 cells on both metrics. It does **not** remove
the vocabulary look-ahead described above. Seven of the nine rungs still train
with `go-basic.obo` 2026-06-15 for propagation and the parental background,
and retired t0 ids are remapped to their 2026 successors. The evaluator also
uses that ontology for truth propagation, IC and aspects, as CAFA does. The
other temporal analyses (§2 headline benchmark, multi-ontology breadth,
surprise-score held-out test, all-species and mouse arms) still read current
`protein2ipr`.

Regeneration. The two new arms' runs are the runbook's. Their 18 rung
manifests record commit `ac7485a`, the pre-rebase twin of `613ead2`, which is
on no branch. `run_dcgo_human.py`, `src/` and `config/` are byte-identical
between the two; `uv.lock` differs only by #74's dev-group `cafaeval` entry,
so the manifests' `uv.lock` hash (`57e605…`) is `ac7485a`'s. Since then the
only changes there are a comment in `config/settings.py` and the extract
sidecar's `evidence_filter` field, which training does not read.

```bash
# As run for the committed cells, from the revision their manifests record.
# On the current checkout the first line trains a new cell under today's
# supra-domain rule (default --eval-dir ipr_manual_t0interpro_v3), and the
# runbook refuses the two committed cells as --eval-dir.
uv run python scripts/run_t0_interpro_ablation.py               # t0 arm
uv run python scripts/run_t0_interpro_ablation.py \
    --source data/raw/interpro_mappings/protein2ipr.dat.gz \
    --subset data/interim/protein2ipr_human_t0t1sel_current.dat.gz \
    --run-dir results/ablation-t0interpro/ipr_manual_selctrl \
    --eval-dir validation/ablation_cells/ipr_manual_selctrl    # control arm
uv run python validation/compare_t0_interpro.py \
    --t0-gaf data/raw/goa_archive/goa_human.gaf.205.gz \
    --t1-gaf data/raw/goa_annotations/goa_human.gaf.gz
```

The committed tables were scored by running the runbook's `eval` step
(`validation/ablation.py ... --interpro <subset> --cohort-interpro
data/interim/protein2ipr_human.dat.gz`) on the existing runs. Their subset
sidecars predate the marker's `evidence_filter` field: the extraction logs
record `Evidence codes: ALL`. A runbook rerun would therefore cut the subsets
and retrain again. The own-cohort sensitivity is the same command
without `--cohort-interpro` and with `--n-permutations 0`.

FDR sensitivity (added 2026-11-30; **run 2026-12-01**, results below). The runbook takes
`--fdr-threshold X` and then trains every rung at that threshold in its own
directories, so the cell neither replaces the 0.01 cell nor resumes from it:

```bash
uv run python scripts/run_t0_interpro_ablation.py --fdr-threshold 1e-3 --dry-run   # print the commands
uv run python scripts/run_t0_interpro_ablation.py --fdr-threshold 1e-3
# trains in  results/ablation-t0interpro/ipr_manual_v3_fdr0.001
# scores to  validation/ablation_cells/ipr_manual_t0interpro_v3_fdr0.001
```

The cell is a rerun and not a cut of the 0.01 files. Cutting a run's
significant table at adjusted p ≤ 1e-3 gives exactly the 1e-3 table, for all
nine rungs. Cutting the propagated file does not: its rows and q-values
survive, but `association_score`, `annotation_type` and `direct_source_term`
are merged over the whole significant set. On the 2026-10-16 runs, of the
rows that survive the cut, `association_score` differs in 1.2–5.9% and
`annotation_type` in 0.2–8.4%, across the four output-propagation rungs.
The h-score transfer reads `association_score` for those rungs. The 0.01 cell
it is compared with should come from the same code revision: it is
`ipr_manual_t0interpro_v3`, trained from the same commit (`511e525`, clean
tree) on the same day.

*Result (2026-12-01).* At 1e-3 fewer associations pass (single domains
27,431 against 37,511; `overall-test` with supra-domains 31,152 against
43,304), and the primary-endpoint budget falls from 3,937 to 3,003. Recall
here is the share of the newly added InterPro2GO pairs a rung recovers;
precision is the share of its predicted pairs, on domains that gained at
least one pair, that are among the added pairs.

| rung | recall, 1e-3 / 0.01 | precision, 1e-3 / 0.01 | precision at the budget, 1e-3 / 0.01 | hits, 1e-3 / 0.01 |
|---|---|---|---|---|
| `supra` (`overall-test`; equal to `single`) | 0.132 / 0.172 | 0.089 / 0.084 | 0.098 / 0.084 | 272 / 354 |
| `supra_input` | 0.134 / 0.171 | 0.082 / 0.075 | — | — |
| `supra_input_relative` (= `full` except at the budget, where `full` is 0.028 / 0.024) | 0.040 / 0.052 | 0.071 / 0.079 | 0.100 / 0.105 | 82 / 106 |

F_max of `supra` (h-score transfer) moves by at most 0.012 at IC 0 and
IC ≥ 2 (IC ≥ 2: BP 0.162 [0.133, 0.198] against 0.159, MF 0.303 [0.250, 0.369]
against 0.301; IC 0: CC 0.322 against 0.333). Supra-domain emergence
enrichment is 18.0× [11.9, 28.2] on 1,655 scored associations, against
20.2× [13.8, 29.7] on 2,644. Adding the relative test to input propagation
still lowers F_max at IC ≥ 2 with intervals excluding zero (BP −0.038
[−0.059, −0.019], MF −0.048 [−0.082, −0.013]). So 1e-3 loses about a
quarter of the recovered pairs and gains nothing measurable; it supports
keeping 0.01 (§5, D4).

Supra-domain rule (added 2026-11-30; **rerun 2026-12-01**, results below). The runbook's
rung commands name neither `--supra-source` nor `--supra-duplicates`, so a
rerun trains every rung under today's defaults (combinations from
Pfam-matched entries, exact repeats dropped; §5, "D2"). Rungs trained before
are treated as stale and retrained in place. With no directories given the
runbook trains in `results/ablation-t0interpro/ipr_manual_v3` and scores to
`validation/ablation_cells/ipr_manual_t0interpro_v3`. It refuses to score into a cell whose rungs were made under other
supra-domain settings, which is every committed cell, and `--eval-arg` may
not redirect the evaluator's `--run-dir` or `--output-dir`. To score an
existing InterPro-key run as it was trained, pass `--supra-source all` to the
evaluator.

*Cells retrained under the rule (2026-12-01).* Three cells, each nine rungs
trained on GOA 205 + InterPro 85.0 from commit `511e525` with a clean tree,
`manual` evidence, 1,000 bootstrap replicates. Every rung manifest records
`supra_duplicates drop` and `supra_source` `pfam` (InterPro key) or `all`
(SUPERFAMILY key, where the Pfam clause does not apply). The cells they
replace, scored with the same h-score transfer, are given beside them; the
supra-domain figures were made under the earlier combinations and are not
like for like.

| cell | key, FDR | combinations formed → tested | replaces |
|---|---|---|---|
| `validation/ablation_cells/ipr_manual_t0interpro_v3` | InterPro, 0.01 | 11,333 → 2,826 | `ipr_manual_t0interpro_v2_hscore` |
| `validation/ablation_cells/ipr_manual_t0interpro_v3_fdr0.001` | InterPro, 1e-3 | 11,333 → 2,826 | — (FDR sensitivity, above) |
| `validation/ablation_cells/ssf_manual_t0interpro_v2` | SUPERFAMILY, 0.01 | 2,244 → 1,251 | `ssf_manual_t0interpro_hscore` |

- *Primary endpoint (single domains).* Unchanged: the rows of
  `ipr_manual_t0interpro_v3` equal those of `ipr_manual_t0interpro_v2_hscore`
  exactly (budget 3,937; 2,054 added pairs on 232 of 7,066 eligible
  domains), and `ssf_manual_t0interpro_v2` again has 15 added pairs on 2
  domains and 0 hits. Input propagation plus the relative test against input
  propagation alone: precision +0.004 [−0.027, +0.041], precision at the
  budget +0.001 [−0.061, +0.100], recall −0.119 [−0.166, −0.079].
- *Supra-domain endpoint, emergence enrichment* (hits among carriers
  unannotated at t0, divided by the number expected from each term's own
  acquisition rate; scored associations are those with at least one such
  carrier), `supra` rung: InterPro key **20.2× [13.8, 29.7]** on 2,644 scored
  of 5,793 significant, against 15.0× [14.5, 15.6] on 200,751 of 443,972;
  SUPERFAMILY key **9.3× [6.4, 14.0]** on 1,643 of 2,751, against 13.5×
  [10.2, 17.8] on 2,804. The `full` rung: 3.9× [3.3, 4.4] (InterPro) and
  2.2× [1.9, 2.6] (SUPERFAMILY), against 3.2× and 2.7×.
- *F_max at IC ≥ 2, `supra` minus `single`* (paired bootstrap over proteins):
  InterPro BP −0.002 [−0.007, 0.004], MF 0.000 [−0.001, 0.006];
  SUPERFAMILY BP 0.003 [−0.004, 0.013], MF −0.005 [−0.015, 0.013]. None
  excludes zero, as in the cells replaced.
- *F_max at IC ≥ 2, relative test added to input propagation*: InterPro BP
  −0.026 [−0.047, −0.007], MF −0.045 [−0.079, −0.014], both excluding zero
  as before; SUPERFAMILY BP −0.009 [−0.036, 0.013], MF −0.020 [−0.069,
  0.013], neither excluding zero.

The decision these cells feed is in §5, "Owner's decisions of 2026-12-21";
its outcome, from the cells rescored as `…_v4` and `…_v4_allspecies`, is in
"Owner's decisions of 2026-12-22".

## 5. Decisions to settle before writing the paper

### Held-out validation of the surprise score (2026-07-28) — DONE

`validation/temporal_surprise.py` re-uses the §2 split (t0 = GOA 205, 2021-04;
t1 = 2026-06) to ask whether the emergent-combination ranking predicts *future
curation*. For each t0 association, the proteins carrying the combination that
lacked the term at t0 are its predictions; hits are those annotated by t1; the
control is the term's own acquisition rate over all domain-carrying proteins
that lacked it. Metrics in `validation/temporal_surprise_metrics.tsv`, outcomes
per association in `validation/temporal_surprise_associations.tsv`.

- [x] **The supra-domain associations predict future curation: 12.5×
      enrichment** over the terms' own acquisition rates (2,181 hits on 170,416
      predictions vs ~175 expected), 95% percentile CI [10.87, 14.39]. These
      strata are fixed sets, so this is an ordinary bootstrap and the interval is
      sound. This is the out-of-sample evidence the domain-combination claim was
      missing.
- [x] **The surprise ranking is *not* demonstrably better than ranking by the
      dcGO q-value — and at these budgets the comparison is not resolvable at
      all.** The score assigns exactly 0.000 to 9,923 of the 10,136 evaluated
      associations (`q_emergence` saturates at 1), so a slice sized by prediction
      budget is mostly an arbitrary tie-break: 63% of it at 10,000 predictions,
      85% at 40,000. Re-breaking the tie at random moves the observed +7.96 at
      the 10,000 budget to +0.12 [−5.53, +7.57] — the observed value is the 98th
      percentile of its own tie-break spread. At 2,000 predictions only 17 dcGO
      associations fit, and the percentile and basic intervals disagree about the
      *sign*. Report it as "no demonstrated ranking advantage"; the score's
      contribution is interpretability (redundant-signature and curated-novelty
      filtering) and a bias toward rarer, higher-IC terms, not ranking power.
      Re-running the head-to-head needs a graded emergence score first.
- [ ] **Open: the emergence/testability tension.** The most emergent
      associations leave the fewest standing predictions (emergence requires
      that carriers are already nearly all annotated), so the sharp end of the
      ranking cannot be validated this way — `surprise top-25` yields 117
      predictions against an expected 0.09 hits (`117 × 0.0008`). A revised score should weigh
      emergence against how many predictions it leaves outstanding.
- [ ] **Open: same look-ahead caveat as §2.** Domain architectures come from the
      current `protein2ipr`, so this is annotation-temporal, not prospective.


- [x] **True Path Rule default.** The original dcGO makes TPR central; here it is
      opt-in. Decide: make it default (recommended, with `--disable-true-path`
      escape) or justify keeping it optional. Whatever is chosen, benchmark both.
      *Decided 2026-11-30 (D3 below): the no-flag default stays as it is and is
      named `overall-test`; the paper's three stages are selected together by
      `--paper-model`. Both are rungs of the §4 ablation (`supra` and `full`).*
- [x] **Species scope.** Human-only reduces statistical power. State this as a
      deliberate scope choice, or extend to a multi-species run for the paper.
      *2026-12-21 (D6, end of §5): the production configuration is to be
      chosen from a t0 ablation cell trained on all species.* *Done
      2026-12-22 (D6 outcome and D9, end of §5): the all-species t0 cell was
      run and rescored (`…_v4_allspecies`); GO production now trains on all
      species (`go_allspecies_*`), human-only GO is kept as `go_human_*`,
      and the other layers keep their own species.*
- [ ] **Significance vs. effect size.** The human run does ~1.7 B domain×GO tests
      and keeps 165,823 at FDR<0.01 — many on thin evidence (low `n_observations`).
      Decide and document a minimum-evidence / effect-size floor
      (`MIN_PROTEINS_PER_ASSOCIATION`, odds-ratio bounds). Note `odds_ratio`
      prints `0.0000` when `d=0` and `inf` when `b*c=0` — cosmetic artifacts of
      `a*d/(b*c)`, not the ranking signal (`hyper_score`/FDR are); consider a
      Haldane correction so the reported odds ratio is interpretable.

### Phase A decisions (2026-11-30)

`REVIEW_2026-10-15.md` §5 lists six method fixes ("Phase A"). Their state is
in `TODO.md`, "Phase A status (2026-11-30)". The owner's decisions of
2026-11-30, with the reason for each:

- **D1, transfer score.** The protein-level p-score sums h-scores, as the
  paper's Eq. 1 does, not −log10(q) or −log10(p). Every t0 ablation cell
  committed before this date summed −log10(q), and the §2 table summed
  −log10(p). The change was decided after those cells had been read, so every
  number produced under it is post hoc and is to be reported as such. The two
  committed cells whose runs carry the z-score h-score
  (`ipr_manual_t0interpro_v2`, `ssf_manual_t0interpro`) were re-scored on
  2026-11-30 into `ipr_manual_t0interpro_v2_hscore` and
  `ssf_manual_t0interpro_hscore`: the h-score sum gives a slightly lower F_max
  than −log10(q) (table in `TODO.md`, "Phase A status"). The cell retrained
  under the supra-domain rule on 2026-12-01 (`ipr_manual_t0interpro_v3`)
  shows the same: F_max lower with the h-score in 53 of 81 paired
  comparisons (19 with an interval excluding zero), higher in 28 (4). The
  runs behind the other six cells and the top-level `validation/ablation_metrics.tsv` carry
  the old 1–100 score, which the evaluator refuses.
- **D2, overlapping InterPro entries in supra-domains.** Under the InterPro
  key a combination is formed only from entries that a Pfam signature matches
  on the protein, and a combination carried by exactly the proteins of one of
  its own parts is not tested. Decided after the first measurements below;
  the practice it follows, the other rules measured and what it loses are in
  "D2: published practice, the rules compared, and the decision". Post hoc
  with respect to the t0 cells already read. Everything that counts or
  scores supra-domains was rerun under it on 2026-12-01 (§4, "Cells
  retrained under the rule"; "Effect in the pipeline" below).
- **D3, default run.** The no-flag default is kept and named. A configuration
  name depends only on the three hierarchy stages: `overall-test` (none on:
  the overall Fisher test alone), `paper-model` (input propagation, relative
  test and output propagation, selected by `--paper-model`), `custom` (any
  other mix). `--min-ic` is a reporting floor and is part of no name. The
  no-flag run is not called "baseline", which in this document means the CAFA
  naive predictor. Production-matrix cells keep their names: `<layer>_baseline`
  is `overall-test`, `<layer>_paperparity` is `paper-model` plus `--min-ic 1`.
  Ablation rungs: `supra` is `overall-test`, `single` is the same without
  supra-domains, `full` is `paper-model`, and the other six are `custom`.
- **D4, FDR.** 0.01 stays the threshold; 1e-3, the paper's value, is run as a
  sensitivity check. Reason: the human-only universe is far smaller than the
  paper's all-species one, so 1e-3 costs more power here; 0.01 was
  pre-registered and every committed run uses it. The 1e-3 ablation cell was
  run on 2026-12-01 and supports keeping 0.01: it recovers about a quarter
  fewer of the newly added InterPro2GO pairs and gains nothing measurable
  (§4, "FDR sensitivity"). D4 stands. (§3.1 already
  reports the published-dcGO comparison at both thresholds.)
- **D5, h-score scale.** `hyper_score` is the raw, unclipped hypergeometric
  z-score of the 2013 methods paper (`docs/1471-2105-14-S3-S9.pdf`). The 2023
  dcGO paper (`docs/EMS185259.pdf`, p. 3) describes its score as "rescaled
  into the 1–100 range". We do not rescale: a bounded score is what saturated
  before (our earlier clipped score put 37% of significant associations at
  exactly 100), and the sum in the transfer needs an unbounded score.

**D2: what was measured first (2026-11-30), before a rule was adopted.**

The question: under the InterPro key, a "combination" is often two entries
that describe the same stretch of the protein (a family entry and the domain
inside it, or a domain and its homologous superfamily). The owner's
direction: "InterPro has a hierarchy that we can use to select the canonical
domain from any region."

All figures are the human GO run in the `overall-test` configuration
(378,154 combinations tested, 604,124 significant combination associations),
rebuilt in scratch scripts that reproduce the committed run exactly, and
recounted independently. Two entries "overlap" when their matches share more
than half the shorter match, on most of the proteins that carry both.

*What the hierarchy covers.* InterPro's tree file
(`ParentChildTreeFile.txt`) links only Family to Family and Domain to Domain
entries: 8,227 links in release 109.0, covering 10,980 of 54,190 entries
(20.3%). It has no cross-type link in release 109.0, 85.0 or 69.0, and no
Homologous-superfamily, Repeat or site entry is in it. The older cross-type
relations (`contains`, `found_in`) exist in the 69.0 XML but were gone by
85.0; the current "overlapping entries" relation is in InterPro's web API
only, for the current release only.

*How much of the problem that is.* 392,989 of the 604,124 significant
combination associations (65.1%) contain an overlapping pair. Of the 623,575
overlapping pairs inside them, by the relation between the two entries:

| relation between the two entries | pairs | share |
|---|---:|---:|
| parent and child (or deeper) in the tree | 39,542 | 6.3% |
| same tree, not ancestor and descendant | 2,476 | 0.4% |
| Family with Domain | 161,771 | 25.9% |
| Homologous superfamily with Domain | 140,804 | 22.6% |
| Homologous superfamily with Family | 115,653 | 18.5% |
| same type, not related in the tree | 50,850 | 8.2% |
| a site or Repeat entry with anything | 112,479 | 18.0% |

A second, separate finding: 539,078 of the 604,124 (89.2%) are on a
combination carried by exactly the same proteins as one of its own parts, so
the test repeats that part's test under another name. For 165,056 of those
the repeated part overlaps nothing: the domain simply occurs only in that
architecture in the human universe. The 604,124 rows hold 45,956 distinct
(protein set, term) results.

*Rules tried.* Each was re-run through the Fisher tests and the correction.
"Left overlapping" and "repeat a part" are shares of the associations that
remain.

| rule | combinations tested | significant | left overlapping | repeat a part |
|---|---:|---:|---:|---:|
| as now | 378,154 | 604,124 | 65.1% | 89.2% |
| no ancestor and descendant in one combination | 343,558 | 566,079 | 62.7% | 88.7% |
| one entry per region from the tree, most specific kept | 297,908 | 438,621 | 62.2% | 86.4% |
| one entry per region from the tree, most general kept | 237,612 | 463,581 | 61.9% | 88.1% |
| no two entries that overlap on the protein, and no ancestor and descendant | 147,089 | 201,082 | 0 (by construction) | 76.9% |
| drop combinations carried by exactly the proteins of a part | 26,245 | 70,661 | 27.8% | 0 |
| the last two together | 22,941 | 50,741 | 0 (by construction) | 0 |

What the table does not show:

- The hierarchy on its own resolves about 6% of the overlap, because the
  cross-type pairs are not in it. Keeping the most specific entry also loses
  two of the three documented emergent examples (Rho-GAP + SH3 falls from 14
  to 4 carrier proteins, SH3 + P-loop from 26 to 9; neither stays
  significant). Keeping the most general entry keeps all three.
- Dropping exact repeats loses nothing: all 45,956 distinct results are still
  reported, by a single entry or by a surviving combination.
- The positional rule is where results are lost: with the last rule, 10,648
  of the 45,956 distinct results (23%) are no longer reported, and 43 of 342
  previously surprise-ranked associations are lost. All three emergent
  examples are kept.
- The last rule does not leave a duplicate-free set. 42,146 of its 50,741
  significant associations (83.1%) have an identical twin under another
  combination name (same proteins, same term); there are 16,972 distinct
  results. Summing h-scores (D1) still adds the same evidence once per name.
- Inside the last rule the tree clause changes 41 combinations and 50
  associations.
- "0 (by construction)" means the rule only forms a combination on proteins
  where its entries do not overlap. Measured the way the first table measures
  overlap, 581 of the 50,741 (1.1%) still rest on a pair that overlaps on
  most of the proteins carrying both.
- Under the Pfam and SUPERFAMILY keys matches rarely overlap (0.4% and 8.0%
  of significant combination associations), so there the reduction is almost
  all exact repeats: Pfam 34,105 → 6,239 significant, SUPERFAMILY 5,551 →
  3,017 under the last rule. The §3 comparison on combinations would move for
  that reason.
- Not measured: any of this under `paper-model`, or in the all-species
  universe, where "carried by exactly the same proteins" will hold less
  often.

For the owner to decide: whether a rule based on match positions is
acceptable in place of the hierarchy-based one asked for; whether to drop
exact repeats; whether the loss of 23% of distinct results to the positional
rule is acceptable; and what to do about the remaining identical twins before
D1 is re-scored. Whatever is chosen is post hoc with respect to the t0 cells
already read, and every committed combination count changes.

**D2: published practice, the rules compared, and the decision (2026-11-30).**

*What others do.* None of the sources checked builds domain combinations
from raw InterPro entries. Each uses a vocabulary with one label per region:

- Pfam matches only. This is the commonest practice and InterPro's own
  definition of a protein's domain architecture (InterPro documentation,
  "Domain architectures"; Paysan-Lafosse et al. 2023, "InterPro in 2022",
  Nucleic Acids Res. 51:D418).
- SCOP superfamilies. The original dcGO built combinations only at the
  superfamily level (Fang & Gough 2013, Nucleic Acids Res., Table 1; the
  published supra-domain table holds superfamily-level ids only).
- Domain-type InterPro entries only: InterPro's 2015 tool for domain
  architectures and UniProt-DAAC (Doğan et al. 2016).
- Representative domains. Since release 98.0 InterPro flags a set of matches
  that overlap one another by less than 30% of the shorter match. The flag is
  not in `protein2ipr` and does not exist for release 85.0, the t0 release.
- InterPro's parent/child tree links only Family to Family and Domain to
  Domain entries, and accounts for 6.3% of the overlapping pairs (table
  above).

*The rules compared.* Same run and same frame as above (human GO,
`overall-test`, InterPro 109.0, 18,867 proteins; each rule re-run through the
Fisher tests and the correction; single-entry tests untouched). "Exact
repeats dropped" means a combination carried by exactly the proteins of one
of its own parts is not tested. "Distinct results" counts distinct (protein
set, term) pairs among the significant combination associations. The last
three columns are the documented emergent examples: Rho-GAP + SH3 →
GO:0051963, SH3 + P-loop NTPase → GO:0099072, and ankyrin repeat + SAM →
EC 2.4.2.30 (the last from the same rules on the human EC run), with the
number of carrier proteins.

| rule | combinations tested | significant | distinct results | Rho-GAP + SH3 | SH3 + P-loop | ankyrin + SAM |
|---|---:|---:|---:|---|---|---|
| as before: every entry, any position | 378,154 | 604,124 | 45,956 | kept (14) | kept (26) | kept (2) |
| no two entries that overlap on the protein; exact repeats dropped | 22,982 | 50,780 | 16,990 | kept (14) | kept (26) | kept (2) |
| Domain-type entries only; the same positional rule; exact repeats dropped | 4,987 | 11,316 | 6,271 | kept (14) | not formed | not formed |
| representative domains, re-implemented on integrated signatures; exact repeats dropped | 6,130 | 9,035 | 6,561 | lost (1) | lost (4) | not formed |
| **Pfam matches only; exact repeats dropped (adopted)** | 3,346 | 6,832 | 4,628 | kept (11) | not formed | kept (2) |

The second row is the last row of the earlier table without its tree clause
(22,941 and 50,741 with it). The representative-domain row re-implements
InterPro's current selection (seven member databases) on the signatures
integrated into entries, because the flag itself is not in `protein2ipr`.
Adding the positional rule to the adopted rule changes little: 3,336
combinations and 6,811 significant associations.

*The decision.* The measuring agents recommended the positional rule (second
row), which keeps all three examples. The owner chose Pfam matches only with
exact repeats dropped (last row), because it is the published practice and
InterPro's own definition. Stated precisely:

1. *Pfam matches only.* Under `--domain-key interpro`, an entry takes part
   in a combination on a protein only if a Pfam signature (accession starting
   `PF`) matches it there. The combination is still named by its InterPro
   entry ids. Single-entry tests are unchanged: every entry on a protein is a
   single-domain feature, whatever signature matched it.
2. *Exact repeats dropped.* Once the tested protein universe is fixed, a
   combination is left out when it is carried by exactly the same proteins as
   one of its own parts: one of its entries taken as a single-domain feature,
   or, for a triple, one of its sub-pairs. It would have the same 2 × 2 table
   as that part for every term, so no result is lost. This applies under
   every domain key, and the Benjamini–Hochberg family for combinations is
   sized by the combinations left.

No positional test is added. The flags are `--supra-source {pfam,all}` and
`--supra-duplicates {drop,keep}`; the defaults are the rule, and `all` with
`keep` gives the combinations as before.

*Effect in the pipeline.* Runs of 2026-12-01 on the working tree (not
committed). Every count equals the scratch measurement, and the significant
combination associations are the same set, pair for pair. The production
matrix of the same day (`results/production_2026-12-01/`, commit `511e525`,
clean tree; git-ignored and kept on outsee4, like the earlier production
directories) reproduces the rows checked against it: human GO default, SSF
key, EC and `paper-model`; the t0 row is reproduced by the retrained
ablation cell `ipr_manual_t0interpro_v3`. The all-species row is from that
matrix.

| run | proteins | combinations: formed → tested | significant: single | significant: combination |
|---|---:|---|---:|---:|
| human GO, before (`all`, `keep`) | 18,867 | 378,154 → 378,154 | 44,442 | 604,124 |
| human GO, Pfam matches only (`pfam`, `keep`) | 18,867 | 21,644 → 21,644 | 44,442 | 34,397 |
| human GO, exact repeats dropped only (`all`, `drop`) | 18,867 | 378,154 → 26,245 | 44,442 | 70,661 |
| **human GO, the default (`pfam`, `drop`)** | 18,867 | 21,644 → 3,346 | 44,442 | 6,832 |
| t0 training set (GOA 205 + InterPro 85.0), the default | 18,422 | 11,333 → 2,826 | 37,511 | 5,793 |
| human GO, `--domain-key pfam` (repeat rule only) | 18,243 | 22,618 → 3,631 | 17,045 | 6,259 |
| human GO, `--domain-key ssf` (repeat rule only) | 12,300 | 2,367 → 1,327 | 7,556 | 3,130 |
| human EC, the default | 3,704 | 7,285 → 886 | 2,475 | 184 |
| human GO, `paper-model` with `--min-ic 1`, the default | 18,867 | 21,644 → 3,346 | 30,307 | 3,063 |
| all-species GO, the default (2026-12-01 production matrix) | 1,446,274 | 93,476 → 40,878 | 532,646 | 333,478 |

The "before" row is byte-identical to
`results/production_2026-10-15/interpro/go_baseline`, and the single-entry
rows of the default run are byte-identical to that run's single-entry rows.
The default human GO run tests 373,060,062 hypotheses (22,767 features ×
16,386 terms), 762,616 of them on co-occurring pairs. Under the Pfam and
SUPERFAMILY keys the figures differ slightly from the "last rule" figures
quoted above (6,239 and 3,017), which included the positional rule.

*What the rule loses.*

- Any combination that involves an entry with no Pfam signature. SH3 +
  P-loop NTPase → GO:0099072 is the documented case: P-loop NTPase
  (IPR027417) is a Homologous_superfamily entry whose 2,070 human rows are
  all Gene3D or SUPERFAMILY matches, so no combination contains it. Before,
  it was carried by 26 proteins, 4 with the term (p = 9.3 × 10⁻¹⁰). The term
  is still reached by seven other combinations, for example SH3 + PDZ
  (`IPR001452,IPR001478`, 14 proteins).
- Carriers whose match to an entry is not a Pfam one. Rho-GAP + SH3 →
  GO:0051963 is kept on 11 proteins instead of 14, 4 with the term in both
  (p = 5.5 × 10⁻¹⁰, adjusted 1.2 × 10⁻⁵).
- Of the 45,956 distinct (protein set, term) results behind the 604,124
  earlier rows, 25,653 (55.8%) are still reported, by a single entry or by a
  combination; of the 22,860 that no single-entry test reports, 2,557 are.
  Counting a result as kept when the same term is reported on a protein set
  sharing at least half its members (Jaccard ≥ 0.5), 93.5% are.

*What remains.*

- The same protein set under several labels. Two different combinations
  carried by the same proteins are both tested: the 6,832 significant
  combination associations are 4,628 distinct results (1.5 labels per
  result, against 13 before). Ankyrin + SAM → EC 2.4.2.30 has two such twins
  on the same 2 proteins. The h-score sum of D1 adds this evidence once per
  label.
- Residual overlap. 127 of the 6,832 (1.9%) contain a pair of entries whose
  matches overlap on most of the proteins carrying both (any signature
  counted); the surprise ranking's filter, which now looks at the Pfam
  matches, removes 21.
- A combination is counted only on proteins where every part is
  Pfam-matched, while its parts' single-entry features cover every protein
  with the entry. The surprise score's parts-only expectation therefore
  compares the two on different protein sets.
- Run but not reported here: the other vocabularies. All 63 matrix cells
  were rerun under the rule in each domain key (`matrix_interpro.log`: 63
  ran, 0 failed); only GO and EC are summarised. The all-species GO
  universe was run on 2026-12-01 (table above; 14,541,186 significant
  combination associations under the earlier combinations, 333,478 now).
- Rerun on 2026-12-01: the t0 ablation cells, the 1e-3 sensitivity cell,
  the production matrix, the surprise ranking (GO: 6,811 ranked, 185
  emergent; EC: 182 ranked, 3 emergent) and the §3 comparison (§3.1).
  `results/final` was not replaced: the release tables of the rerun are in
  `results/production_2026-12-01/final/` (`TODO.md`, "Phase A status
  (2026-11-30)").

### Owner's decisions of 2026-12-21

Taken after the cells of 2026-12-01 had been read; tracked in `TODO.md`.

- **D6, production configuration.** On the human-only t0 cells the
  pre-registered rule (`TODO.md`, "Pre-registered evaluation") picks no
  configuration. In the paired test no rung's precision at the fixed budget
  is significantly above the best (relative test plus output propagation is
  significantly below it, −0.071 [−0.165, −0.005]), and the highest point estimate, input propagation plus the relative test
  (0.105 [0.023, 0.219]), is contradicted by the secondary endpoint: adding
  the relative test to input propagation lowers F_max at IC ≥ 2 with
  intervals excluding zero (§4 above), which the rule does not allow. The
  owner noted that every ablation cell trains on human proteins only,
  whereas the paper trains on all species. Decision: run
  the t0 ablation cell trained on all species first and choose the default
  from it; until then `overall-test` stays the default and the human cells
  are recorded as inconclusive for this choice. Choosing to look at all
  species after seeing the human result is post hoc, and is to be reported
  as such.
- **D7, high-throughput evidence codes.** `manual` also excludes HTP, HDA,
  HMP, HGI and HEP. Decision: try both, training with and without them and
  comparing. Implemented as `--evidence-filter manual_htp` and run 2026-12-21
  (`ipr_manual_t0interpro_v3_manual_htp`): no material difference in BP or MF,
  so `manual` stays the default (`TODO.md`, Phase A item 5).
- **D8, the tables of 2026-10-07 that current code cannot reproduce.**
  Deprioritised: left as they are, no action.

### Owner's decisions of 2026-12-22

Taken after the all-species t0 cell had been read and the primary-endpoint
scorer fixed (#102: direct rows ranked on their own test, by q and then
h-score; the budget counted on direct rows). Both are post hoc with respect
to the pre-registration, and are to be reported as such. Tracked in
`TODO.md`.

- **D6 outcome, production configuration: `overall-test`.** Both t0 cells
  were rescored without retraining:
  `validation/ablation_cells/ipr_manual_t0interpro_v4` (human) and
  `…_v4_allspecies` (all species; budget 3,937 taken from v4; the
  evaluation is identical, only the training universe differs). The
  primary endpoint is precision at the budget: each rung's top 3,937
  direct single-domain associations on the 7,066 eligible domains (InterPro entries in both InterPro2GO releases and in the human t0 domain set the evaluation passes as `--interpro`) are extended to their GO ancestors and
  deduplicated, and of those pairs on domains that later gained an
  InterPro2GO pair, it is the share that are pairs curators added. All species:

  | rung (configuration) | precision at the budget | − `supra_input_relative` |
  |---|---|---|
  | `supra` (`overall-test`; `single`, `supra_output` identical) | 0.157 [0.111, 0.211], 271 hits | +0.068 [+0.007, +0.124] |
  | `supra_input` (input propagation) | 0.153 [0.097, 0.215] | +0.063 [−0.002, +0.127] |
  | `supra_relative` (relative test) | 0.102 [0.060, 0.155] | +0.013 [−0.031, +0.054] |
  | `supra_input_relative`, `full` (`paper-model`) | 0.090 [0.045, 0.148] | reference |

  The secondary endpoint (F_max at IC ≥ 2, paired over proteins) is
  identical to `…_v3_allspecies`: `supra` − `single` BP −0.004 [−0.012,
  0.005], MF 0.001 [−0.010, 0.012]; `supra_input` − `supra` BP −0.005
  [−0.021, 0.005], MF 0.004 [−0.008, 0.016]; `full` − `single` BP −0.017
  [−0.040, 0.007], MF −0.068 [−0.105, −0.032]. The single-domain part of
  the primary endpoint ties three rungs, `single`, `supra` and
  `supra_output` (0.157, 271 hits each), and the secondary endpoint does not
  separate them (`supra_output` − `supra` is exactly 0), so the rule
  does not resolve the tie: its only tie-break is the secondary endpoint. The primary endpoint also has
  a supra-domain part: temporal enrichment, how many times more often a
  rung's supra-domain associations were later curated on carriers
  unannotated at t0 than the terms' own base rate. It is measured only for
  rungs with supra-domains: `supra` 18.5× [16.4, 20.7] on 138,999
  associations, `supra_relative` 17.7× [16.2, 19.4], `supra_input_relative`
  10.1× [9.8, 10.4], `supra_output` 4.15× [4.09, 4.22] and `full`
  (`paper-model`) 4.01× [3.93, 4.08]. No paired interval is computed for
  it, and it still pools every association of a propagated file, ancestor
  rows included (687,477 for `supra_output`), so its low value for the
  output-propagation rungs is partly the ancestor rows the single-domain
  scorer now leaves out. It shows that `supra`'s supra-domain associations
  predict later curation well; it does not decide between `single` and
  `supra`. The owner kept supra-domains, so the configuration chosen is
  `overall-test` (rung `supra`); that choice is the owner's, not the
  rule's, and post hoc like the rest. The default configuration stays
  `overall-test`; `paper-model` stays an option, significantly worse than
  `overall-test` on the single-domain primary endpoint and worse than
  `single` on MF F_max in the all-species cell. The human cell is unchanged
  and inconclusive: its highest point estimate (input propagation plus the
  relative test, 0.105 [0.023, 0.219]) is contradicted by the secondary
  endpoint (adding the relative test to input propagation: BP −0.026
  [−0.047, −0.007], MF −0.045 [−0.079, −0.014]), and no rung differs
  significantly from it on the primary endpoint. The two open rules of the
  primary endpoint (`TODO.md`) were not settled first; the rule was applied
  with the budget and the pooled aspects as implemented.
- **D9, training species for GO.** GO production trains on all species by
  default; human-only stays available. Evidence (v4 against v4_allspecies,
  the same evaluation and proteins; each cell's own bootstrap interval, no
  paired test across the two cells has been run). At the same budget of
  3,937 single-domain associations, `overall-test` precision (the share of
  predictions on domains that later gained an InterPro2GO pair that are
  pairs curators added) is 0.157 [0.111, 0.211] against 0.084 [0.036,
  0.143], and recall at the budget (the share of the 2,054 added pairs
  predicted) 0.132 [0.086, 0.182] against 0.045 [0.018, 0.075]. Over all
  its predictions all species recovers 72.5% of the added pairs against
  17.2%, but from 970,929 predicted pairs against 123,526 on the 7,066 eligible domains (InterPro entries in both InterPro2GO releases and in the human t0 domain set the evaluation passes as `--interpro`),
  and its precision over the predictions on domains that gained a pair
  falls from 0.084 (354 of 4,207) to 0.049 (1,490 of 30,118); that
  comparison mixes the gain with the volume. Protein-level F_max at IC ≥ 2
  (point estimates): BP 0.159 [0.133, 0.195] → 0.202 [0.171, 0.236], MF
  0.301 [0.249, 0.366] → 0.332 [0.284, 0.391], CC 0.142 [0.111, 0.175] →
  0.206 [0.178, 0.240]; the point estimate is higher with all species in
  25 of 27 rung × aspect comparisons, the two exceptions being MF with
  input propagation plus the relative test (`supra_input_relative` and
  `full`, 0.270 → 0.263). Caveats that stay with it (`MULTISPECIES_BACKGROUND.md`):
  runtime in minutes rather than seconds, support inflated about 2.44× by
  orthology, and 75.8% projected annotation in the all-species `manual`
  universe. Applied to GO only: the production matrix trains GO on all
  species (`go_allspecies_*`, human-only `go_human_*`), while
  `run_dcgo_human.py --species` still defaults to `human` and every other
  layer keeps its own species. The Swiss-Prot layers also have all-species
  annotation, but no held-out test covers them trained on all species.

---

## 6. Reproducibility (must-haves for submission)

- [x] **Record exact run provenance**: every run writes
      `run_manifest_<ontology>.json` with input/output SHA-256 hashes, embedded
      release headers, source URLs, Git state, the `uv.lock` hash, the command
      line, every effective parameter and threshold, and summary counts. See
      [REPRODUCIBILITY.md](REPRODUCIBILITY.md).
- [ ] **Pin dated dataset versions**: replace the mutable `current_release`
      inputs with archived GOA / InterPro / GO releases for every reported
      number.
- [ ] **Extend provenance to the downstream tools**: the surprise-score driver
      and the `validation/` benchmarks still record nothing.
- [ ] **One-command reproduction** of each table/figure from raw downloads.
- [ ] **Archive** the exact input snapshots (Zenodo/figshare) since
      `current_release` URLs move.

---

## Suggested order of work

1. ~~§0 pipeline correctness~~ — ✅ done (#15, #17).
2. ~~§1 (fix the existing comparison)~~ — ✅ done (#14, #15).
3. ~~§2 (temporal benchmark + baselines) — the core result~~ — ✅ done (#8).
4. ~~Method-vs-paper audit + metric hardening~~ — ✅ done (2026-10-15 fixes, D1–D9).
5. ~~§4 (ablation), §3 (original-dcGO comparison)~~ — ✅ done; §5 (score calibration) and §6 (downstream provenance & archive) remain open.

§2 gives a real precision-capable result: on informative terms dcGO beats the
random null by 4–26× and beats the naive baseline in every aspect. Naive's raw
F_max lead was base-rate recovery of uninformative terms (e.g. `protein binding`).
