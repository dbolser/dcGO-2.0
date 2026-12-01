# Quality debt

Known shortcuts in the code, one line each: what is wrong, the fix, and where
it was noted. Delete an entry when it is fixed. Bugs go in `TODO.md`.

## src/runner.py

- `reuse_problems` assumes the recorded command is `[python, script, ...]`
  (`command[2:]`, also in `scripts/run_t0_interpro_ablation.py`), while
  `same_command` strips `argv[0]` only; a console-script command would lose
  its first option. Fix: one helper that strips the launcher prefix. Noted in
  the review of the Phase A decisions PR, 2026-12-01.
- `RunRequest.supra_settings` (and `validation/ablation.py`'s
  `run_setting_mismatches`) compare the supra-domain settings of a run made
  with `--disable-supra-domains`, whose output they do not affect, so the
  `single` rung is retrained or refused with the others. Fix: no supra
  settings for such a run. Same review.
