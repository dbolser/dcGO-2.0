# TODO

## Pre-registered evaluation (fixed 2026-10-15, before the SSF ablation rerun)

Written before any run under the 2026-10-15 fixes (z-score h-score, one
score per domain in the p-score transfer, bag-of-domains supra-domains, ND
excluded, CAFA-evaluator curve conventions). See `REVIEW_2026-10-15.md`.

- **Primary endpoint:** association-level temporal precision at a fixed
  association budget, single domains, BP and MF, against InterPro2GO pairs
  added between InterPro 85.0 and the current release; paired bootstrap over
  domains. Supra-domains: temporal enrichment on carriers unannotated at t0.
- **Secondary endpoint:** protein-level F_max at IC >= 2, BP and MF, CAFA
  conventions (tau >= 0.001, AUPRC without origin anchor), naive at full
  and at matched coverage, paired bootstrap over proteins. CC and IC 0/4
  are reported as sensitivity, not tallied.
- **Decision rule for the production configuration:** the rung with the
  best primary endpoint; the secondary endpoint breaks ties and must not
  contradict it by more than its bootstrap interval. No "N of 9 cells".
- **Fixed in advance:** training GOA 205 + InterPro 85.0; one GO release;
  evidence filter `manual` (no IEA, no ND); FDR 0.01 for the ablation, with
  1e-3 reported as sensitivity; min-ic 1 production floor, IC 2 evaluation
  floor; transfer = p-score as corrected.
- **Not to be changed after reading results:** any of the above.

*Gap noted 2026-11-13, after the t0 cells were committed (so not part of the
pre-registration, and the text above is left as written):* the budget is
not given as a number. The code (`temporal_domain_centric.default_budget`)
uses the smallest rung's eligible single-domain association count (514 in the
committed SSF cell). The primary endpoint as implemented pools all GO aspects;
it is not split into BP and MF, and no rule says which rung wins if BP and MF
disagree. Settle both, and record why, before this rule picks the
production configuration.

*Gap noted 2026-11-30, after the t0 cells were committed (so not part of the
pre-registration, and the text above is left as written):* "transfer =
p-score as corrected" does not say which score is summed. Every t0 cell
committed so far summed −log10 of the adjusted p-value (q). The paper's
p-score (Fang & Gough 2013, Eq. 1) sums h-scores, and from 2026-11-30 the
evaluation code does the same. That choice was made after the t0 cells had
been read, so every number produced with the h-score transfer is post hoc
with respect to them and must be reported as such. The evaluator keeps the
−log10(q) score beside it (`<rung>__q` rows) so the effect of the change is
visible.

*Gap noted 2026-11-30, same status:* "evidence filter `manual` (no IEA, no
ND)" understates what the filter removes. `manual` is an allow-list
(`src/goa_parser.py`) and also leaves out the high-throughput codes HTP, HDA,
HMP, HGI and HEP. Every committed cell trained with `manual` was trained that
way. The owner decided on 2026-12-21 (D7) to train with and without the
high-throughput codes and compare (Phase A status, item 5).

*Gap noted 2026-12-21, after the cells retrained on 2026-12-01 were read
(same status):* the text above does not say which species the training set
covers. Every ablation cell trains on human proteins only (the t0 cells
with `manual` evidence; `ipr_all`/`ssf_all` with all evidence); the paper trains on all species. On the human-only cells the
decision rule picks no configuration (Phase A status, item 4, D6), and the
owner decided to choose from a t0 cell trained on all species. That choice
was made after the human result had been read, so it is post hoc and must
be reported as such.

*Gap noted 2026-11-30, same status:* "bag-of-domains supra-domains" is all
the text above fixes about how a supra-domain is built. On 2026-11-30 the
definition changed (Phase A status, item 3): under the InterPro key a
combination is formed only from entries matched by a Pfam signature on the
protein, and a combination carried by exactly the proteins of one of its own
parts is no longer tested. The change was made after the t0 cells had been
read, so every number that counts or scores supra-domains under it is post
hoc with respect to them and must be reported as such. That covers the
supra-domain part of the primary endpoint (temporal enrichment) and the
secondary endpoint for every rung with supra-domains. Single-domain
associations are not affected: the single-entry rows of a run are identical
under the old and the new rule.

## Phase A status (2026-11-30)

The six items of `REVIEW_2026-10-15.md` §5 "Phase A — fix the method", with
the owner's decisions of 2026-11-30 (D1–D5) and 2026-12-21 (D6–D8).
Measurements behind item 3 are in `VALIDATION_PLAN.md` §5. Everything that
counts or scores supra-domains was rerun under the rule of item 3 on
2026-12-01 (results under "Still open for Phase A", first item).

1. **h-score — done (2026-10-15), scale decided (D5).** `hyper_score` is the
   hypergeometric z-score, (observed − expected) / standard deviation, the
   smaller of the overall and the relative score. It is exported raw and
   unclipped, as the 2013 methods paper defines it
   (`docs/1471-2105-14-S3-S9.pdf`). The review's "rescale 1–100" clause is
   decided against. The 2023 dcGO paper (`docs/EMS185259.pdf`, p. 3) describes
   its score as "rescaled into the 1–100 range"; we do not rescale because a
   bounded score is what saturated before, and because the transfer sums
   h-scores, which needs an unbounded score. `p_value` is exported alongside.
2. **p-score transfer — structure done (2026-10-15), score decided (D1).**
   Each domain contributes one score per term (the maximum over its
   significant descendants of that term); contributions are summed across the
   protein's domains and supra-domains and min-max scaled within the protein.
   D1: the summed score is the h-score, not −log10(q) or −log10(p). Code
   changed 2026-11-30 (`validation/temporal_benchmark.py`,
   `validation/ablation.py`). Post hoc; see the gap note above.
3. **Supra-domain construction — decided (D2) and implemented 2026-11-30;
   rerun 2026-12-01.** Done 2026-10-15: a combination is any 2 or 3 distinct
   domain ids on one protein (`--supra-mode bag`, the default), so a domain
   can no longer be paired with itself; position is not used, so no gap rule
   applies; the mode is recorded in the manifest
   (`analysis.thresholds.supra_mode`). Decided 2026-11-30 (D2), for
   combinations of InterPro entries that describe the same region:
   - *Pfam matches only.* Under `--domain-key interpro` an entry takes part in
     a combination on a protein only if a Pfam signature matches it there.
     The combination is still named by its InterPro entry ids, and
     single-entry tests are unchanged (every entry on a protein is tested,
     whatever signature matched it).
   - *Exact repeats dropped.* A combination carried by exactly the same
     proteins as one of its own parts (one of its entries tested alone or,
     for a triple, one of its sub-pairs) is not tested, under every domain
     key. It would have that part's 2 × 2 table for every term.

   No positional (overlap) test is added. Flags: `--supra-source {pfam,all}`
   (default `pfam`; does not apply under `--domain-key ssf` or `pfam`, where
   the run is recorded as `all`) and `--supra-duplicates {drop,keep}` (default
   `drop`). `--supra-source all --supra-duplicates keep` gives the
   combinations as they were before. Both settings are in the manifest
   (`parameters` and `analysis.thresholds`), with the counts in `summary`
   (`supra_domains_generated`, `supra_domains_dropped_as_repeats`,
   `supra_domains_tested`).

   Effect on the human GO `overall-test` run (InterPro 109.0, 18,867
   proteins), from pipeline runs of 2026-12-01 on the uncommitted working
   tree, which reproduce the scratch measurements exactly (outputs, manifests
   and logs kept in the git-ignored `results/phase-a-2026-11-30-verify/`):

   | setting | combinations tested | significant combination associations |
   |---|---:|---:|
   | before (`--supra-source all --supra-duplicates keep`) | 378,154 | 604,124 |
   | Pfam matches only (`--supra-duplicates keep`) | 21,644 | 34,397 |
   | Pfam matches only, exact repeats dropped (the default) | 3,346 | 6,832 |

   The "before" row is byte-identical to
   `results/production_2026-10-15/interpro/go_baseline`. Single-entry
   significant associations are 44,442 in all three, with identical rows. On
   the t0 training set (GOA 205 + InterPro 85.0, 18,422 proteins) the default
   now tests 2,826 combinations and reports 5,793 significant combination
   associations beside 37,511 single-entry ones. What the rule loses, the
   other rules measured and the sources are in `VALIDATION_PLAN.md` §5. Post
   hoc; see the gap note above.
4. **Default run and FDR — decided (D3, D4, D6).**
   - D3: the no-flag default stays, and now has a name. A run's configuration
     name depends only on the three hierarchy stages: `overall-test` (none
     on: the overall Fisher test alone, the no-flag run), `paper-model` (all
     three on: `--propagate-annotations`, `--enable-relative-inference`,
     `--enable-true-path`; selected together by the new `--paper-model`),
     `custom` (any other mix). `--min-ic` is a separate reporting floor and
     is part of no name. The name is in `--help`, the run log and the
     manifest (`analysis.configuration`). The no-flag run is not called
     "baseline": the validation documents use that word for the CAFA naive
     predictor. Production-matrix cell suffixes are unchanged: `baseline` is
     the `overall-test` configuration, `paperparity` is `paper-model` plus
     `--min-ic 1`. Ablation rungs: `supra` is `overall-test` (`single` is the
     same without supra-domains), `full` is `paper-model`.
   - D4: FDR 0.01 stays the threshold; 1e-3 (the paper's value) is a
     sensitivity check. Reason: the human-only universe is far smaller than
     the paper's all-species one, so 1e-3 costs more power here; 0.01 was
     pre-registered and every committed run uses it. The 1e-3 ablation
     sensitivity was run on 2026-12-01
     (`validation/ablation_cells/ipr_manual_t0interpro_v3_fdr0.001`, same
     commit as the 0.01 cell `ipr_manual_t0interpro_v3`) and supports keeping
     0.01; D4 stands. Figures under "Still open for Phase A", first item.
   - D6 (2026-12-21): on the human-only t0 cells the decision rule picks no
     configuration. In the paired test no rung's precision at the fixed
     budget is significantly above the best (one, relative test plus output
     propagation, is significantly below it: −0.071 [−0.165, −0.005]); the
     highest point estimate (input propagation plus the relative test,
     0.105 [0.023, 0.219]) is contradicted by the secondary endpoint, since
     adding the relative test to input propagation lowers F_max at IC ≥ 2
     with intervals excluding zero (BP −0.026 [−0.047, −0.007], MF −0.045
     [−0.079, −0.014]), which the rule does not allow. The human cells are
     recorded as inconclusive for this choice. The owner noted that every
     ablation cell trains on human proteins only, whereas
     the paper trains on all species, and decided to run the t0 ablation
     cell trained on all species first and to choose the default from it
     (P0 below). Post hoc: decided after the human result was read. Until
     then `overall-test` stays the default.
   - D6 outcome (2026-12-22): applied to the all-species t0 cell, rescored
     with the fixed scorer, the rule ties `single`, `supra` (`overall-test`)
     and `supra_output`; the owner kept supra-domains, so `overall-test`
     stays the default and `paper-model` stays an option. Figures in the P0 item
     below. Post hoc: both the choice of the all-species cell and the scorer
     fix came after results were read.
5. **`ND` dropped from the `manual` evidence filter — done (2026-10-15).**
   Found on 2026-11-30: the filter also leaves out the high-throughput codes
   (HTP, HDA, HMP, HGI, HEP). On GOA release 205 that is 18,629 annotated
   proteins with the filter as it is, against 18,713 if those codes were
   kept. Decided 2026-12-21 (D7): try both, training with and without the
   high-throughput codes and comparing. The preset is `manual_htp`; run
   2026-12-21 (`ipr_manual_t0interpro_v3_manual_htp`): no material
   difference in BP or MF, so `manual` stays the default (item below).
6. **`validation/apply_relative_inference.py` and ledger rows B8/B9 retired —
   done (2026-10-15).**

Still open for Phase A:

- [x] **Rerun everything that counts or scores supra-domains under the rule
  of 2026-11-30 (item 3) — done 2026-12-01.** Three chains ran side by side
  from commit `511e525` with a clean tree, 07:40–12:22 GMT, every step with
  exit status 0 (`results/production_2026-12-01/chain.log`). That directory
  is git-ignored and kept only on outsee4, like the earlier production
  directories; the three new ablation cells are under
  `validation/ablation_cells/`. Figures given beside the old ones were made
  under different combination rules and are not like for like.
  - *t0 ablation cells* (`scripts/run_t0_interpro_ablation.py`):
    `ipr_manual_t0interpro_v3` (FDR 0.01), `ipr_manual_t0interpro_v3_fdr0.001`
    and `ssf_manual_t0interpro_v2`, all nine rungs, every manifest recording
    `supra_source` (`pfam` under the InterPro key, `all` under SUPERFAMILY)
    and `supra_duplicates drop`. Under the InterPro key 11,333 combinations
    are formed and 2,826 tested; under SUPERFAMILY 2,244 and 1,251.
    - Primary endpoint (newly added InterPro2GO pairs, single domains): the
      rows of `ipr_manual_t0interpro_v3` equal those of
      `ipr_manual_t0interpro_v2_hscore` exactly (budget 3,937; 2,054 added
      pairs), so the rule did not move it. Under SUPERFAMILY, again 15 added
      pairs on 2 domains and 0 hits, as in `ssf_manual_t0interpro_hscore`.
    - Supra-domain endpoint, emergence enrichment (hits among carriers
      unannotated at t0, divided by the number expected from the term's own
      acquisition rate), `overall-test` rung: InterPro key 20.2× [13.8,
      29.7] on 2,644 scored associations (of 5,793 significant), against
      15.0× [14.5, 15.6] on 200,751 (of 443,972) in
      `ipr_manual_t0interpro_v2_hscore` (15.4× on 211,704 in
      `ipr_manual_t0interpro_v2`). SUPERFAMILY key 9.3× [6.4, 14.0] on 1,643,
      against 13.5× [10.2, 17.8] on 2,804 in `ssf_manual_t0interpro_hscore`
      (13.6× on 2,954 in `ssf_manual_t0interpro`). An association is scored
      when it predicts its term for at least one carrier lacking it at t0.
    - F_max at IC ≥ 2, supra-domains minus single domains (paired bootstrap
      over proteins): InterPro key BP −0.002 [−0.007, 0.004], MF 0.000
      [−0.001, 0.006]; SUPERFAMILY key BP 0.003 [−0.004, 0.013], MF −0.005
      [−0.015, 0.013]. None excludes zero, as before.
    - Relative test added to input propagation, F_max at IC ≥ 2: InterPro
      key BP −0.026 [−0.047, −0.007], MF −0.045 [−0.079, −0.014], both
      excluding zero (as in the earlier cells); SUPERFAMILY key BP −0.009
      [−0.036, 0.013], MF −0.020 [−0.069, 0.013], neither excluding zero.
  - *1e-3 FDR sensitivity cell* (item 4): budget 3,003 against 3,937. The
    `overall-test` rung recovers 272 newly added pairs against 354 (recall
    0.132 against 0.172), at precision 0.089 against 0.084; with input
    propagation and the relative test, recall 0.040 against 0.052. F_max of
    `overall-test` at IC ≥ 2: BP 0.162 against 0.159, MF 0.303 against
    0.301. Emergence enrichment 18.0× [11.9, 28.2] on 1,655 scored. So 1e-3
    loses recall and gains nothing measurable: 0.01 stays (D4).
  - *Production matrix* (`scripts/run_production_matrix.py`): 63 cells in
    each of the `interpro`, `ssf` and `pfam` roots of
    `results/production_2026-12-01/`, none failed. Human GO `overall-test`:
    44,442 single-domain and 6,832 supra-domain significant associations
    (604,124 supra-domain before); 373,060,062 hypotheses, 762,616
    evaluated. All-species GO `overall-test`: 532,646 single (unchanged) and
    333,478 supra-domain (14,541,186 before). Every count of the
    verification runs in `VALIDATION_PLAN.md` §5 that was checked is
    reproduced.
  - *Surprise ranking*: GO 6,832 scored, 21 removed by the overlap filter,
    6,811 ranked, 185 emergent at q ≤ 0.05; EC 184, 2, 182, 3. The tables
    in the body of `SURPRISE_SCORE.md` are not rewritten.
  - *Comparison with the published dcGO* (SUPERFAMILY key): single-domain
    precision (share of our pairs also called by them) 0.526, recall 0.075,
    on 7,556 significant single-domain pairs; supra-domain precision 0.440
    on 278 combinations. The committed tables of 2026-08-04 give 0.537 and
    0.515 (709 combinations); `VALIDATION_PLAN.md` §3.1.
  - *Release tables*: 63 cells in `results/production_2026-12-01/final/`.
    `results/final` was not replaced and is still the 2026-09-11 build.

  An older run is still scored by passing `--supra-source all` to the
  evaluator (`--supra-duplicates keep` for
  `validation/compare_original_dcgo.py`); without it the evaluators stop with
  a settings mismatch. Spelling out `--supra-source all --supra-duplicates
  keep` reproduces an old run's output but does not make the drivers reuse an
  old cell, because they also compare the recorded command line. Like D1, the
  rule is post hoc with respect to the t0 cells already read.
- [ ] **The same protein set under several labels (recorded limitation, not
  addressed).** The repeat rule removes a combination that repeats one of its
  *own* parts. Two different combinations carried by the same proteins are
  both kept and both tested. On the human GO `overall-test` run under the new
  default, the 6,832 significant combination associations are 4,628 distinct
  (protein set, term) results (counted in the scratch measurement; the
  pipeline run gives the identical 6,832 pairs). Example from the EC run:
  ankyrin repeat + SAM (`IPR001660,IPR002110`) → EC 2.4.2.30 on 2 proteins,
  and two other pairs on the same 2 proteins give the same term
  (`IPR001660,IPR012317`, `IPR002110,IPR012317`). The protein-level transfer
  (item 2) sums h-scores, so it adds this evidence once per label. Separately,
  with no positional test, a few Pfam-matched entries still overlap: the
  surprise ranking's overlap filter removes 21 of the 6,832.
- [x] **Re-scored the two post-fix t0 ablation cells on the h-score
  (2026-11-30).** `validation/ablation_cells/ipr_manual_t0interpro_v2_hscore`
  and `ssf_manual_t0interpro_hscore`: the rungs of `ipr_manual_t0interpro_v2`
  and `ssf_manual_t0interpro`, 1,000 bootstrap replicates, each rung scored on
  the h-score and on −log10(q) (the `<rung>__q` rows, which reproduce the
  committed cells exactly). Paired difference, h-score minus −log10(q), over
  the 81 comparisons of a cell (9 rungs × 3 aspects × 3 information-content
  floors); "significantly" means the 95% bootstrap interval excludes zero:

  | cell | metric | lower with the h-score | significantly lower | significantly higher | mean difference |
  |---|---|---:|---:|---:|---:|
  | InterPro key | F_max | 57 of 81 | 23 | 0 | −0.008 |
  | InterPro key | area under the precision–recall curve | 76 of 81 | 44 | 2 | −0.008 |
  | SUPERFAMILY key | F_max | 55 of 81 | 14 | 4 | −0.006 |
  | SUPERFAMILY key | area under the precision–recall curve | 55 of 81 | 29 | 2 | −0.009 |

  So the h-score sum does slightly worse than −log10(q) as a transfer score on
  these cells. Both were trained before the supra-domain rule of 2026-11-30,
  so they describe the earlier combinations (for the InterPro cell the
  evaluator needs `--supra-source all`); the cells retrained under the rule
  carry both scores again. Same tally in them (2026-12-01): InterPro key
  (`ipr_manual_t0interpro_v3`) F_max lower with the h-score in 53 of 81, 19
  significantly, 4 significantly higher; area under the precision–recall
  curve lower in 70, 36 significantly, 2 significantly higher. FDR 1e-3 cell
  F_max 48 of 81, 9, 2; area 67, 33, 4. SUPERFAMILY key
  (`ssf_manual_t0interpro_v2`) identical to `ssf_manual_t0interpro_hscore`.
- [ ] **Decide what to do with the cells that cannot be re-scored.** The runs
  behind the other six committed cells, and behind the top-level
  `validation/ablation_metrics.tsv`, still carry the old 1–100 score, which
  the evaluator refuses. Rerun them, or keep them as −log10(q)-only
  historical cells. Those that are the 2026-10-07 cells fall under D8
  (2026-12-21, below): left as they are.
- [ ] **Re-score the §2 table** (`validation/temporal_benchmark_metrics.tsv`).
  It was produced on −log10(p), the old default of
  `validation/temporal_benchmark.py`; the default is now the h-score.
- [x] **Run the 1e-3 FDR sensitivity cell** (command in item 4), and choose
  the 0.01 cell it is compared with: both should come from the same code
  revision. Done 2026-12-01: `ipr_manual_t0interpro_v3_fdr0.001` against
  `ipr_manual_t0interpro_v3`, both from commit `511e525`; results in the
  first item of this list.
- [x] **Train with and without the high-throughput evidence codes (D7,
  2026-12-21).** Run 2026-12-21 (`validation/ablation_cells/
  ipr_manual_t0interpro_v3_manual_htp`, commit `10f5593`): no material
  difference. The training universe grows from 18,629 to 18,713 proteins;
  the primary endpoint is unchanged to the third decimal in every rung shown
  (e.g. `overall-test` precision at the 3,937 budget 0.084 in both; `paper-model`
  0.024 in both) on the same 2,054 added pairs; F_max at IC ≥ 2 moves by at
  most 0.005 in BP and MF (`overall-test` 0.159 → 0.161 BP, 0.301 → 0.300
  MF). CC moves more (`overall-test` 0.142 → 0.155) but so does the naive
  predictor (0.230 → 0.268): the CC no-knowledge cohort shrinks from 322 to
  280 proteins because high-throughput localisation studies now count as
  t0 knowledge, so that change is the cohort, not the method. The
  common-protein comparison below was not run, since BP and MF differ by 1
  and 7 cohort proteins. `manual` stays the default. The preset `manual_htp`
  is `manual` plus HTP, HDA, HMP, HGI and HEP: train the same cell with each
  (`scripts/run_t0_interpro_ablation.py --evidence-filter manual_htp`,
  output `…_v3_manual_htp`), and compare. The evaluator takes the same
  filter, so the no-knowledge cohort is gated on it and is slightly smaller
  than the `manual` cell's (every protein in it is in the `manual` cohort):
  a like-for-like comparison scores both cells on the common proteins. Decided after the cells trained with `manual` had been
  read, so the comparison is post hoc with respect to them.
- [ ] **The primary-endpoint tables of the two committed t0 cells predate the
  2026-11-13 retired-id fix, and the result they showed does not survive it.**
  `ablation_domain_centric.tsv` in `ipr_manual_t0interpro_v2` and
  `ssf_manual_t0interpro` was written on 2026-10-15/16. Commit `311bae7`
  (2026-11-13) stopped counting a retired GO id and its successor as a newly
  added InterPro2GO pair; the cells were not regenerated. Recomputed on
  2026-11-30 (`ipr_manual_t0interpro_v2_hscore`, `ssf_manual_t0interpro_hscore`;
  the same numbers come from unmodified `main`, so this is not an effect of the
  h-score change):
  - InterPro key: added pairs 5,534 → 2,054, hits (single domains) 837 → 354.
    Association-level precision is 0.079 [0.042, 0.127] with input propagation
    and the relative test, 0.075 [0.054, 0.100] with input propagation alone;
    the paired difference is −0.004 [−0.041, 0.027]. The committed table had
    0.074 against 0.056 with an interval excluding zero. Against the
    configuration with input propagation and the relative test, no other
    configuration now differs significantly on precision, and one of eight
    does on precision at the fixed budget (relative test plus output
    propagation, lower by 0.071 [0.005, 0.165]). Recall is still about three
    times lower with the relative test (0.052 against 0.171).
  - SUPERFAMILY key: added pairs 192 → 15, on 2 domains, with 0 hits. The
    primary endpoint cannot be evaluated on this key.
  So the pre-registered decision rule has no winner on its primary endpoint at
  present, and the statement that the relative test wins it should not be
  quoted. The cells retrained on 2026-12-01 under the supra-domain rule give
  the same primary-endpoint rows (`ipr_manual_t0interpro_v3` equals
  `ipr_manual_t0interpro_v2_hscore`; `ssf_manual_t0interpro_v2` equals
  `ssf_manual_t0interpro_hscore`). The owner recorded the human cells as
  inconclusive for the choice of configuration on 2026-12-21 (D6, item 4).
- [x] **The cells committed on 2026-10-07 can no longer be reproduced by any
  current tool.** Decided 2026-12-21 (D8): deprioritised; the tables and
  gates are left as they are, and no action is planned. The finding:
  `validation/ablation_metrics.tsv` and five cells under
  `validation/ablation_cells/` predate the removal of `ND` from the `manual`
  filter and the corrected transfer (2026-10-15): the cohort is now 318 / 441 /
  466 proteins (BP / MF / CC) against 298 / 406 / 436 committed. Four drivers
  gate on reproducing one of them by default (`check_metric_conventions.py`,
  `compare_t0_interpro.py`, `check_evaluator_cafaeval.py`,
  `ablation_pr_decomposition.py`). They take `--score {h,q}` and now stop with
  a clear message instead of an error, but the gate cannot pass. Decide:
  regenerate those tables, point the defaults at a current cell
  (`ipr_manual_t0interpro_v2` reproduces under `--score q`, and since
  2026-11-30 also needs `--supra-source all`), or retire the
  gates. `compare_t0_interpro.py` also fails its own input check: the InterPro
  85.0 subset on disk is not the file its 2026-10-07 runs recorded. Since
  2026-11-30 the evaluators also refuse the rungs behind these cells outright:
  their manifests record no `supra_mode`, which is now read as `contiguous`,
  and the evaluators score `bag` runs only.
- [ ] **Duplicate ablation rungs.** The four output-propagation rungs give
  the same protein-level scores as their parents (the transfer already takes
  the maximum over descendants). Keep nine rungs with four known duplicates,
  or report five at the protein level.

Last reviewed against `main` (`d166013`) on 2026-08-31. This is the short,
prioritized project queue. Detailed experiment designs and results live in
[VALIDATION_PLAN.md](VALIDATION_PLAN.md), [MULTISPECIES_BACKGROUND.md](MULTISPECIES_BACKGROUND.md),
and [REPRODUCIBILITY.md](REPRODUCIBILITY.md); ontology expansion in
[FUTURE_WORK.md](FUTURE_WORK.md); the current snapshot in [STATUS.md](STATUS.md).

Since the previous review (`5d3ef91`, 2026-08-11) the paper-parity machinery
landed end to end (#61–#70), the registry grew to 35 ontology keys
(#66/#68/#71), and the full 63-cell production matrix ran clean on 2026-08-18
(`results/production/`, untracked). The remaining blockers are chiefly
publication design, statistical independence, and reproducibility rather than
implementation.

## P0 — publication blockers

- [x] **Run the t0 ablation cell trained on all species, and choose the
  default configuration from it (D6, 2026-12-21) — done 2026-12-22:
  `overall-test`, from a tie the rule does not break (outcome at the end
  of this item).** On the human-only t0
  cells the pre-registered rule picks no configuration ("Phase A status",
  item 4). Implemented, not yet run:
  `scripts/run_t0_interpro_ablation.py --species allspecies` trains the
  nine rungs on GOA UniProt release 203 (2021-04-08,
  `data/raw/goa_annotations/goa_allspecies_manual_2021.gaf.gz`) with its
  human rows replaced by the human t0 GAF's (`scripts/splice_gaf.py`, output
  `data/interim/goa_allspecies_203_human205.gaf.gz`), and on InterPro 85.0
  architectures of those proteins. Release 203's own human rows differ from
  the t0 GAF (26,455 proteins against 18,629, IntAct IPI rows) and labelled
  4 BP, 61 MF and 11 CC held-out proteins in their held-out aspect; the
  splice makes that 0, and the evaluator now refuses any such label. It
  evaluates exactly as the human cell (`validation/ablation.py
  --training-interpro/--training-gaf` check the rungs against the training
  files; transfer, cohort, t0/t1 GAFs and InterPro2GO domain universe stay
  human; `--match-cell` the v3 cell refuses changed evaluation inputs and
  uses its budget of 3937). Output
  `validation/ablation_cells/ipr_manual_t0interpro_v3_allspecies`. Post
  hoc: the decision to look at all species was made after the human result
  had been read. Until then `overall-test` stays the default.
  **Run 2026-12-21** (commit `10f5593`, 2 h 26 min, 24 GB peak). The
  evaluation is identical to v3 (same input hashes, cohort, 2,054 added
  pairs, budget 3,937; the naive rows match byte for byte). Robust: all-
  species training raises the point estimate of protein-level F_max at IC
  ≥ 2 in 25 of 27 rung × aspect comparisons, the exceptions being MF under
  `supra_input_relative` and `full` (0.270 → 0.263); no paired test across
  the two cells has been run (`overall-test` BP 0.159 → 0.202, MF 0.301 →
  0.332, CC 0.142 → 0.206), and
  the relative test still lowers it (`supra_relative` − `supra` MF −0.065
  [−0.108, −0.033], BP −0.029 [−0.055, −0.003]); output propagation leaves
  F_max exactly unchanged. **The primary endpoint cannot be read in this
  cell:** all-species p-values underflow, so 34,038 `overall-test` rows have
  q = 0 exactly (18 in the human cell) and `top_by_q` fills the 3,937 budget
  in InterPro-id order. Random tie-breaks reorder the rungs from seed to
  seed. The output-propagation rungs also spend the budget on ancestor rows
  in both cells (human `supra_output` 0.031 is 0.094 counted on direct
  rows), which is what made D6's one significant difference. Decided
  2026-12-21: fix the scorer (a real tie-break; the budget counted in direct
  rows), rescore both cells without retraining, and apply the rule again,
  falling back to protein-level F_max if it still picks nothing; whether to
  train on all species by default is decided after that. Post hoc.
  **Scorer fixed 2026-12-22 (post hoc; not yet rescored).**
  `validation/temporal_domain_centric.py` now ranks the budget by q, then
  h-score (larger first), then ids, and counts it on direct rows only. A
  propagated file's direct rows are ranked on their own test (the run's
  significant table): the file's own values are merged over each pair's
  descendants (smallest q, largest h-score), which promotes general terms.
  An output-propagation rung therefore scores exactly as its counterpart
  without output propagation (human `supra_output` 0.084, as `supra`; 0.094
  would be its direct rows on the merged values). Every row of
  `ablation_domain_centric.tsv` records the rule (`ranking` column). Computed
  from the run tables, budget 3,937 (old → new): human cell unchanged except
  the output rungs (`supra_output` 0.031 → 0.084, `supra_input_output` 0.028
  → 0.104, `supra_relative_output` 0.034 → 0.082, `full` 0.024 → 0.105);
  all-species cell `supra` 0.070 → 0.157, `supra_input` 0.119 → 0.153,
  `supra_input_relative` 0.059 → 0.090, `supra_relative` unchanged 0.102,
  and each output rung now equals its counterpart (`supra_output` 0.329 →
  0.157, `supra_input_output` 0.359 → 0.153, `supra_relative_output` 0.112
  → 0.102, `full` 0.112 → 0.090). Rescore both
  cells into `…_v4` and `…_v4_allspecies` (the runbook's new default; v3
  cells are refused as destinations, finished rungs reused), then apply the
  rule again.
  **Rescored and decided 2026-12-22 (D6 outcome; post hoc).** Cells
  `validation/ablation_cells/ipr_manual_t0interpro_v4` and
  `…_v4_allspecies` (the v3 rungs, not retrained; budget 3,937 taken from
  v4). Primary endpoint, precision at the budget (each rung's top 3,937
  direct single-domain associations on the 7,066 eligible domains (InterPro entries in both InterPro2GO releases and in the human t0 domain set the evaluation passes as `--interpro`), extended to their GO ancestors and
  deduplicated; of those pairs on domains that later gained an InterPro2GO
  pair, the share that are pairs curators added), all species:
  `overall-test` (rung `supra`; `single` and `supra_output` identical by
  construction) 0.157 [0.111, 0.211], 271 hits; input propagation 0.153
  [0.097, 0.215]; relative test 0.102 [0.060, 0.155]; input propagation
  plus the relative test, and `paper-model` (`full`), 0.090 [0.045,
  0.148]. Paired against that reference (`supra_input_relative`),
  `overall-test` is +0.068 [+0.007, +0.124]; input propagation +0.063
  [−0.002, +0.127]. Secondary endpoint (F_max at IC ≥ 2, identical to
  `…_v3_allspecies`, paired over proteins): `supra` − `single` BP −0.004
  [−0.012, 0.005], MF 0.001 [−0.010, 0.012]; `supra_input` − `supra` BP
  −0.005 [−0.021, 0.005], MF 0.004 [−0.008, 0.016]; `full` − `single` MF
  −0.068 [−0.105, −0.032] (BP −0.017 [−0.040, 0.007]). So the
  single-domain endpoint ties `single`, `supra` and `supra_output`, F_max
  does not separate them (`supra_output` − `supra` is exactly 0), so the
  rule does not resolve the tie: its only tie-break is the secondary
  endpoint. The supra-domain part of
  the primary endpoint (temporal enrichment: how many times more often a
  rung's supra-domain associations were later curated, on carriers
  unannotated at t0, than the terms' base rate) favours `supra`: 18.5×
  [16.4, 20.7] on 138,999 associations, against `supra_relative` 17.7×
  [16.2, 19.4], `supra_input_relative` 10.1× [9.8, 10.4], `supra_output`
  4.15× [4.09, 4.22] and `full` 4.01× [3.93, 4.08] (no paired intervals;
  the output-propagation rungs are pooled with their ancestor rows, so
  their low values are partly those rows). It cannot compare `supra` with
  `single`, which has no supra-domains. The owner kept supra-domains
  (2026-12-22), so the configuration chosen is `overall-test`; that is the
  owner's choice, not the rule's, and post hoc. The default configuration stays
  `overall-test`; `paper-model` stays an option, significantly worse than
  `overall-test` on the single-domain endpoint and than `single` on MF
  F_max in this cell. The human cell (`…_v4`) is unchanged and inconclusive: its
  highest point estimate, input propagation plus the relative test 0.105
  [0.023, 0.219], is contradicted by the secondary endpoint (BP −0.026
  [−0.047, −0.007], MF −0.045 [−0.079, −0.014] when the relative test is
  added to input propagation); no rung differs significantly from it on
  the primary endpoint (the v3 difference of relative test plus output
  propagation, −0.071, was the old scorer spending the budget on ancestor
  rows).
- [ ] **GO production trains on all species (D9, 2026-12-22); rerun what
  is built from it.** Owner's decision: GO trains on every species GOA
  annotates by default; human-only stays available. Evidence, t0 cells v4
  against v4_allspecies (same evaluation; each cell's own intervals, no
  paired test across the cells): at the same budget of 3,937, `overall-test`
  precision against the InterPro2GO pairs curators added later is 0.157
  [0.111, 0.211] against 0.084 [0.036, 0.143], recall at the budget 0.132
  against 0.045. Unbudgeted recall, 72.5% against 17.2%, comes from 970,929
  predicted pairs against 123,526 on the 7,066 eligible domains (InterPro entries in both InterPro2GO releases and in the human t0 domain set the evaluation passes as `--interpro`), with precision over the
  predictions on domains that gained a pair falling from 0.084 (354 of
  4,207) to 0.049 (1,490 of 30,118). Protein-level F_max at IC ≥ 2, point
  estimates: BP 0.159 → 0.202, MF 0.301 → 0.332, CC 0.142 → 0.206. Caveats kept with it: runtime in minutes (150.8 s
  `overall-test`, 813 s `paper-model`), support inflated ~2.44× by
  orthology, 75.8% projected annotation in the all-species `manual`
  universe (`MULTISPECIES_BACKGROUND.md`). Implemented in the production
  matrix, not in `run_dcgo_human.py` (its `--species` default stays
  `human` for every ontology): GO's cells are `go_allspecies_*` (same
  commands as the cells on disk, so reused), human-only GO is
  `go_human_*`, and the experimental-evidence cells moved to all species
  (`go_allspecies_experimental_*`). Still owed:
  - [x] **Done 2026-12-22**: the full matrix (63 cells per domain key, 0
    failed), the GO surprise ranking on the all-species cell, the
    published-dcGO comparison on `ssf/go_allspecies_baseline` and the
    release tables (63 cells, built into a clean `final/`), all in
    `results/production_2026-12-22/` (git-ignored, on outsee4; SUPERFAMILY cells from commit `40ae888`, Pfam and InterPro from `1551c1a`, which differ only in the matrix's resume check). Two cells were killed by systemd-oomd mid-run and rerun
    (`ssf/` and `pfam/go_allspecies_paperparity`; the matrix now reruns a
    cell whose manifest is not `completed`, PR #104). InterPro key, all
    species: `overall-test` 866,124 significant associations over
    1,446,274 proteins (93 s), `paper-model` 1,645,504 (526 s); human-only
    `go_human_baseline` 51,274 (18,867 proteins). GO surprise ranking:
    332,353 ranked, 29,562 emergent at q ≤ 0.05 (human, 2026-12-01: 6,811
    and 185; the orthology inflation of support, ~2.44×, applies); EC
    unchanged (182 ranked, 3 emergent). Published dcGO (SUPERFAMILY key,
    primary variant): ours 46,356, theirs 46,789, shared 14,284, precision
    0.308, recall 0.305 (human-only, 2026-12-01: 6,632 / 3,488, 0.526,
    0.075). Release `INDEX.md` now names the production directory it was
    built from (builder label bug fixed 2026-12-22; index rebuilt).
  - [x] D9 stops at GO (owner, 2026-12-22). The Swiss-Prot layers (EC,
    keyword, subcellular, ligand, cofactor, Rhea, the `DR` vocabularies)
    have all-species annotation but stay human-trained until tested; see
    the open item "Test the Swiss-Prot layers under species and the
    hierarchy flags" below;
  - [x] the experimental-evidence GO cells train on all species
    (`go_allspecies_experimental_*`; owner, 2026-12-22). The matrix makes
    no human experimental-evidence GO cell, so `paper/EVIDENCE_LEDGER.md`
    M5/M6 (human, 2026-08-18) have no current counterpart;
  - [ ] a paired bootstrap of protein-level F_max across the human and
    all-species t0 cells (same proteins), to replace the point estimates
    quoted above.
- [ ] **Test the Swiss-Prot layers under species and the hierarchy flags
  (owner, 2026-12-22).** The UniProt-native layers (EC, keyword,
  subcellular, ligand, cofactor, Rhea, `DR` vocabularies) were added
  quickly; the owner wants them, and wants to see how they behave trained
  on human against all species and under input propagation, the relative
  test and output propagation, as GO was. Needs a held-out split per
  layer (an older Swiss-Prot release as t0). Related open question from
  the owner: the best source for the widest range of ontologies that
  covers many species (the dcGO data used in Nomaly covers GO, EC, MP and
  others) — candidates to assess: UniProt-GOA (GO) and Swiss-Prot (EC,
  Rhea, ChEBI, keywords, locations) for function; the Alliance of Genome
  Resources (disease and phenotype annotations for human and six model
  organisms) and the Monarch Initiative (cross-species phenotypes linked
  through uPheno) for phenotypes and disease; Reactome (pathways
  projected across species by orthology).
- [ ] **Settle the two open rules of the pre-registered primary endpoint**
  (gap noted under "Pre-registered evaluation" above), before it picks the
  production configuration. Any answer given now comes after the t0 cells
  were read, so report it as post hoc; for the untouched final evaluation, fix
  it before looking.
  1. *Budget:* how many top associations (by q) are compared per rung? The
     code currently takes the smallest rung's eligible single-domain count
     (514 in the committed SSF cell). Keep that rule, or name a number?
  2. *Aspects:* the plan says BP and MF, but the implemented metric pools all
     GO aspects. Split it into BP and MF? If so, which rung wins when BP and
     MF disagree (BP first, MF first, both must agree, or a combined score)?
- [ ] **Freeze and run a genuinely untouched final evaluation.** Model choices
  (p-score transfer, IC floors, minimum support, True Path policy, and feature
  family) were inspected on the headline 2021→2026 split. Use the nested human
  interval for development, pre-specify the primary endpoint and cohort, then
  evaluate once on a later untouched interval or other untouched dataset.
- [ ] **Remove temporal look-ahead from domain architectures.** The temporal
  benchmarks train on dated GOA but reuse current `protein2ipr`. Obtain an
  archived t0 InterPro/protein2ipr snapshot, or explicitly limit every claim to
  an annotation-temporal benchmark. This also closes the 31.9% universe loss in
  the all-species held-out arm.
  **§4 ablation done on t0 architectures (2026-10-07).** The `ipr_manual`
  cell was retrained and rescored on InterPro 85.0 (2021-04-08), with a
  selection-control arm, and paired on the committed cohort
  (`VALIDATION_PLAN.md` §4 "t0 InterPro architectures"). Base drops by up to
  0.022 F_max (MF). No conclusion changes. Still open:
  - the §2 headline benchmark, the multi-ontology breadth test, the
    surprise-score held-out test, and the all-species and mouse arms still read
    current `protein2ipr` (the code path exists: `--interpro`,
    `extract_human_interpro.py --source`);
  - GO-vocabulary look-ahead: seven of nine rungs train with `go-basic.obo`
    2026-06-15 (propagation, parental background, retired-id remap).
- [ ] **Correct phylogenetic non-independence (gene / UniRef50 collapse).**
  Protein-level pooling inflates all-species support by about 2.44× and half of
  associations rest on at most three UniRef50 clusters; the model-organism and
  all-species *surprise rankings* are additionally pseudo-replicated by
  one-gene-to-many-isoform mapping (top fly/worm rows are single-gene stacks —
  human layers are verified clean). Test at an ortholog/cluster level (or
  justify a weighting scheme), report pooled and corrected counts side by side,
  and repeat held-out and permutation analyses after correction. No claims from
  the affected layers until then.
- [ ] **Re-run manuscript evaluations §3.2–§3.7 post-#67.** The current §4
  component ablation is complete; the other provisional manuscript blocks still
  need current-code regeneration.
- [x] **Choose the production configuration by the pre-registered decision
  rule** ("Pre-registered evaluation" above: the rung with the best primary
  endpoint, the secondary endpoint breaking ties). The candidates are the
  named configurations of "Phase A status" item 4: `overall-test` (ablation
  rung `supra`), `paper-model` (rung `full`), or a `custom` mix (the other
  rungs). **Chosen 2026-12-22 (D6 outcome): `overall-test`.** On the
  all-species t0 cell (first item) the rule ties `single`, `supra` and
  `supra_output`; the owner kept supra-domains. Post hoc, and the two
  open rules of the primary endpoint (second item) were not settled first:
  the rule was applied with the budget and pooled aspects as implemented.
  Supra-domains are judged by the association-level endpoint (temporal enrichment), not by
  protein-level F_max: a supra-domain association rarely changes a protein's
  ranked term list, so the ablation's small protein-level effect is
  uninformative, not negative (`REVIEW_2026-10-15.md` §2). The two decisions
  still open on the same evidence moved to the next item.
- [ ] **Decide the evidence floors left open by the configuration choice**
  (moved from the item above on 2026-12-22):
  - a minimum-support or effect-size policy, rather than only exposing
    `--min-support`;
  - the HPO collapse under `paper-model` plus `--min-ic 1` (996 → 38
    associations, driven by relative inference, not the IC floor).
- [ ] **Add a stronger external comparator.** Original dcGO coverage is now
  measured, but the predictive benchmark still needs at least one independent
  domain- or protein-function predictor. Treat InterPro2GO strictly as an
  incomplete positive reference, not a precision benchmark.
- [x] **Independently verify the evaluator.** Done 2026-10-07
  (`validation/check_evaluator_cafaeval.py`, `VALIDATION_PLAN.md` §4
  "Evaluator cross-check against CAFA-evaluator"): on the §4 `ipr_manual`
  cell, CAFA-evaluator 1.3.0 matches our truth and predictions term for term
  and our curves to 6 × 10⁻⁹ at the same thresholds; reported F_max agrees
  within 0.003 wherever the optimum is reachable by a CAFA grid. It found
  two evaluator bugs, both fixed and regenerated: the threshold sweep missed
  the top of the score range (naive F_max understated by up to 0.32), and
  predictions on retired GO ids were dropped. Threshold sampling, AUPRC
  interpolation, coverage, S_min weighting and the IC-floor cohorts are
  documented there.
- [ ] **Redo the pre-§4 naive comparisons with the fixed evaluator.** §2's
  `temporal_benchmark_metrics.tsv` and the claims built on it (RESULTS.md,
  README.md, the MULTISPECIES_BACKGROUND.md held-out cells, the mouse axis,
  CLAUDE.md's "beats the naive F_max baseline on informative terms") were
  scored with the old sweep, which understated naive's F_max by up to 0.32
  on the §4 cells.
  `temporal_benchmark.py`'s own driver also still applies neither retired-id
  remap. On the current §4 cohort dcGO's F_max lead over naive holds in BP
  and MF at IC≥2/4 but not in CC (`VALIDATION_PLAN.md` §2 correction).
- [ ] **Decide the reported scoring conventions.** Two of ours differ from
  CAFA-evaluator's, and each decides a cell (`VALIDATION_PLAN.md` §4, "How
  much the conventions matter"): F_max cutoffs below 0.001, which a CAFA
  grid cannot reach (read the CAFA way, relative inference is a significant
  F_max gain in CC IC≥2), and AUPRC's predict-nothing point at the origin
  (up to 0.13 of naive's AUPRC, at most 0.03 of a rung's). Fix one of each
  before the untouched final evaluation, and use it for every AUPRC
  reported.

## P1 — reproducibility and release

- [ ] **Pin every reported input to an immutable release.** Current manifests
  record hashes but several production URLs still point at mutable releases.
  Pin the exact t1 GOA and GO ontology as well as GOA, InterPro, UniProt, and all
  ontology inputs; verify expected hashes during download.
- [ ] **Add manifests to downstream analyses.** Cover the temporal benchmarks,
  ablation, breadth, comparison, and surprise-score tools, including random
  seeds and the hashes of upstream association files.
- [ ] **Provide one-command clean-checkout reproduction.** Download and verify
  inputs, run inference, regenerate manuscript tables/figures, and document
  runtime, RAM, disk, and supported platforms. Archive exact snapshots and
  outputs with a DOI.
- [ ] **Decide the fate of the untracked production outputs.**
  `results/production/` (2.7 GB, the 63-cell matrix + surprise rankings) and
  `data/ACQUISITION_MATRIX.md` (acquisition ledger, marked "do not commit")
  need an archival home — release artifact, DOI deposit, or documented
  regeneration path.
- [ ] **Make the calibrated p-score protein-prediction path reproducible**
  without post-hoc scripts (the inference side of paper parity is done; this
  transfer step is the remainder).
  **Conflict, flagged for the owner (2026-11-30), not resolved here.** This
  item says the p-score transfer should become a supported, reproducible
  path. `VALIDATION_PLAN.md` ("Next steps", item 2) says the opposite: "The
  p-score protein-prediction path is deliberately **not** pursued: the
  deliverable is domain→term annotation, not protein-centric prediction."
  As things stand the transfer exists only inside the evaluation code
  (`validation/temporal_benchmark.py`), and the pre-registered secondary
  endpoint depends on it. Owner to choose: a supported prediction command, or
  an evaluation-only step that is documented as such.
- [ ] **Create one generated source of truth for reported metrics.** README,
  `VALIDATION_PLAN.md`, the manuscript, and committed TSVs currently drift.
  Generate prose tables from committed metrics and retain provenance for
  `bench_A`–`bench_D` and their logs.
- [ ] **Finish release essentials.** Add a changelog, semantic-versioning and
  support policy, archived release/DOI, and resource estimates. `CITATION.cff`,
  wheel/sdist builds, installed-CLI smoke tests, and CI are already present.

## P2 — focused follow-up analyses

- [ ] Run the temporal domain-centric evaluation against a dated t0
  `interpro2go`, not the current mapping.
- [ ] Extend the published-dcGO comparison to `--domain-key pfam` and the
  non-GO Domain2EC/Domain2KW/Domain2DO tables.
- [ ] Re-test ligand and cofactor at a 2023 t0, when structured ChEBI ligand
  identifiers are available; report the shorter window separately.
- [ ] Repeat the breadth benchmark with `--supra-only` to test whether emergent
  combinations generalize beyond GO.
- [ ] Redesign the surprise score to balance emergence with testability. The
  current score predicts future curation in aggregate (12.5× enrichment) but
  has no demonstrated ranking advantage over q-value and leaves 9,923/10,136
  associations tied at zero; a graded emergence score is the precondition for
  redoing the head-to-head.
- [ ] Evaluate Mondo as the unifying disease layer. The adapter landed
  (`--ontology mondo` / `orphanet_mondo`, #71); what is open is the analysis —
  whether Mondo re-keying beats DOID for sparse disease annotations (the 2021
  DOID breadth run produced 0/160 hits).
- [ ] Quantify sensitivity to evidence policy, FDR, minimum support, effect-size
  floor, supra-domain length, GO release, and transfer rule; include qualitative
  error analysis of representative successes and failures.
- [ ] Investigate dependence-aware or hierarchical multiple testing across GO
  terms, domains, and nested supra-domain hypotheses — including `elim`-style
  decorrelation (Alexa 2006): even at IC≥1, ~50% of surviving single-domain
  associations still sit on an ancestor chain.

## Blocked on external inputs

- [ ] MAxO: the ontology is on disk but there is no annotation source — needs
  Monarch's `maxo-annotations`.
- [ ] SNOMED CT and MedDRA are licence-gated; OMIM `genemap2.txt` is
  registration-gated. All three need Dan's credentials.

## Documentation and maintenance

- [ ] **An old-scale propagated file with no provenance can pass the h-score
  check** (`validation/temporal_benchmark.py::legacy_h_score_evidence`; found
  in review 2026-12-01, declined there as a rare case). A propagated file
  with no manifest record and no significant table beside it is judged by
  its range alone, so one from before 2026-10-15 whose largest score is under
  100 is summed as z-scores. Files inside their run directory are not
  affected. Fix if it ever matters: refuse such a file unless the caller
  states the scale.
- [ ] **`--transfer max` keeps non-positive h-scores**
  (`validation/temporal_benchmark.py::transfer_predictions`; found in review
  2026-12-01). The p-score transfer sums only finite positive scores; the
  `max` transfer does not filter them.
- [ ] **`validation/ablation.py --domain-key` does not offer `pfam`** (choices
  are `interpro` and `ssf`; found in review 2026-12-01), so a Pfam-keyed
  ablation cell cannot be scored.
- [ ] **`REPRODUCIBILITY.md` and `CLAUDE.md` name only `--enable-true-path`
  (and `--enable-relative-inference`) as needing the hierarchy inputs.**
  `--propagate-annotations`, `--paper-model` and `--min-ic` above zero need
  them too (found in review 2026-12-01).
- [ ] **The production matrix skips a cell whose manifest exists, whatever its
  status** (`scripts/run_production_matrix.py`; found in review 2026-12-01).
  An interrupted run whose manifest still says `running` and whose command
  matches is counted as done. Require `status == "completed"`, as the t0
  runbook does.
- [ ] Merge or close **PR #72** (`agent/manuscript-ontology-update`, 10
  commits) — held for Dan's read since 2026-08-18 — then prune the five stale
  `agent/*` branches and their two worktrees.
- [ ] Reconcile stale status text. README's counts predate the ontology sprint
  (the suite is now 963 tests); `RESULTS.md` contains two claims that
  `VALIDATION_PLAN.md` §4 flags as wrong (the AUPRC "across the board" claim
  and two "dcGO ÷ random" cells); the pre-August design docs
  (`IMPLEMENTATION_GUIDE.md`, `SUMMARY.md`, `THINKING.md`) are stale relative
  to the code.
- [x] Add InterPro names and ontology labels to result TSVs
  (`scripts/build_domain2ontology.py`, 2026-09-11): the annotated release in
  `results/final/` — one `domain2-<cell>.tsv.gz` per production cell with
  `domain_name`/`term_name` columns, id→name companion tables under
  `results/final/names/`, and `INDEX.md` with counts, coverage, and manifest
  provenance. Known unnameable ids (MEROPS families, defunct UniPathway,
  TCDB class levels) are documented there. Gene names don't apply to the
  domain→term tables (no gene axis).
- [ ] Remove or formalize `scratch_allspecies/` scripts after the multi-species
  workflow is captured by supported, tested commands; likewise the ad-hoc
  `collect_stats.py` / `gene_collapse_check.py` under
  `results/production/surprise/`.

## Recently completed

- [x] **Paper-parity inference end to end (#61–#70):** relative inference split
  from the True Path flag and generalized to every hierarchical ontology,
  combined with the overall test *before* BH as the paper does, union-of-
  direct-parents background, True-Path input propagation, memory bounded by
  domain block, and the `--min-ic` IC floor with the exported `ic` column.
- [x] **Ontology expansion to 35 registry keys:** HPO + SynGO gene-keyed layers
  (#66), model-organism phenotypes mp/wbphenotype/zfa/fbcv/fbbt (#68), and
  wave 3 mondo/efo/celltype/wbbt/ncit/oncotree (#71) — each with counted
  id-remap policies.
- [x] **Regulates-edge propagation fix (#67).**
- [x] **Production matrix run (2026-08-18):** 63/63 cells, 0 failures, via
  `scripts/run_production_matrix.py` (restartable, per-cell manifests);
  surprise rankings for 59/63 cells.
- [x] Correct contingency tables, Fisher testing, BH families, and True Path
  direction/background; remove the invalid shrinkage heuristic.
- [x] Package and smoke-test the installed `dcgo` CLI; validate inputs and fail
  explicitly when requested hierarchy support is unavailable.
- [x] Add run manifests, `CITATION.cff`, CI coverage, end-to-end tests, and
  committed benchmark artifacts. Current verification: **963 tests pass**.
- [x] Complete InterPro2GO coverage, the 2021→2026 temporal benchmark,
  uncertainty/permutation analysis, component ablation, mouse validation,
  original-dcGO SSF comparison, and 19-ontology breadth evaluation.
- [x] Run the all-species background experiment and make supra-domain inference
  tractable by enumerating only co-occurring combinations while preserving the
  full BH hypothesis count.
- [x] Add and evaluate the surprise score and DOID/Orphanet-to-DOID re-keying;
  retain their negative or inconclusive results rather than treating them as
  successes.
