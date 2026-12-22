"""The t0-InterPro ablation runbook re-runs exactly the committed rungs.

Its contract is narrow: every rung command is the one the committed manifest
records, with only the inputs and the output directory changed, and the cell
covers the whole ablation ladder. ``--fdr-threshold`` is the one analysis
setting it can change: every rung then carries that threshold exactly once, in
directories named for it.
"""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_ROOT = Path(__file__).resolve().parents[2]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


runbook = _load(
    "run_t0_interpro_ablation", _ROOT / "scripts" / "run_t0_interpro_ablation.py"
)
ab = _load("ablation", _ROOT / "validation" / "ablation.py")

SUBSET = Path("data/interim/protein2ipr_human_t0_ipr85.dat.gz")


def test_the_cell_covers_the_ablation_ladder():
    assert set(runbook.RUNGS) == {rung.run_dir for rung in ab.LADDER}


@pytest.mark.parametrize("rung", runbook.RUNGS)
def test_rung_commands_change_only_inputs_and_output(rung):
    manifest = runbook.MANIFESTS / f"{rung}.json"
    recorded = json.loads(manifest.read_text())["command"][1:]

    command = runbook.rung_command(manifest, Path("out") / rung, SUBSET)

    assert command[0] == sys.executable
    assert command[-4:] == ["--gaf", str(runbook.T0_GAF), "--interpro", str(SUBSET)]
    out = command.index("--output-dir")
    assert command[out + 1] == str(Path("out") / rung)
    # Everything else, in order, is what the committed run recorded.
    assert command[1:out] + command[out + 2 : -4] == (
        recorded[: out - 1] + recorded[out + 1 :]
    )


def test_the_archive_is_verified_and_the_subset_extracted(tmp_path):
    steps = dict(
        runbook.build_steps(
            runbook.ARCHIVE, tmp_path / "subset.dat.gz", tmp_path, tmp_path
        )
    )
    assert steps["verify"][-2:] == ["--group", "interpro-85"]
    extract = steps["extract"]
    assert extract[extract.index("--source") + 1] == str(runbook.ARCHIVE)
    assert [extract[i + 1] for i, a in enumerate(extract) if a == "--gaf"] == [
        str(runbook.T0_GAF),
        str(runbook.T1_GAF),
    ]
    assert extract[extract.index("--evidence-filter") + 1] == "all"
    evaluate = steps["eval"]
    assert evaluate[evaluate.index("--interpro") + 1] == str(tmp_path / "subset.dat.gz")
    # Every arm is scored on the committed cell's cohort.
    assert evaluate[evaluate.index("--cohort-interpro") + 1] == str(runbook.COHORT)


#: Stand-ins for the two selecting GAFs' SHA-256s (the real files are not in CI).
GAF_HASHES = ("t0-sha", "t1-sha")


def _fake_hashes(gafs=runbook.HUMAN_SELECTION):
    if tuple(gafs) == runbook.HUMAN_SELECTION:
        return GAF_HASHES
    return tuple(f"{Path(gaf).name}-sha" for gaf in gafs)


@pytest.fixture(autouse=True)
def _gaf_hashes(monkeypatch):
    monkeypatch.setattr(runbook, "selection_hashes", _fake_hashes)


def _cut(
    subset,
    source,
    gafs=(runbook.T0_GAF, runbook.T1_GAF),
    evidence="all",
    hashes=GAF_HASHES,
):
    """A subset on disk whose marker records how it was extracted."""
    from src.universe_provenance import write_marker

    subset.write_bytes(b"")
    write_marker(
        subset,
        selection_rule="goa",
        selection_sources=list(gafs),
        interpro_source=source,
        n_accessions=0,
        n_matched_lines=0,
        tool="extract_human_interpro.py",
        evidence_filter=evidence,
        selection_sha256=hashes,
    )


def _names(source, subset, run_dir):
    return [name for name, _ in runbook.build_steps(source, subset, run_dir, run_dir)]


def test_a_subset_cut_by_this_exact_extraction_is_reused(tmp_path):
    source = tmp_path / "protein2ipr.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source)

    names = _names(source, subset, tmp_path)
    assert "verify" not in names  # not the archive: nothing to verify
    assert "extract" not in names
    assert "extract" in _names(tmp_path / "other.dat.gz", subset, tmp_path)


@pytest.mark.parametrize(
    "gafs,evidence,hashes",
    [
        ((runbook.T0_GAF,), "all", GAF_HASHES),  # t1-only no-knowledge missing
        ((runbook.T0_GAF, runbook.T1_GAF), "manual", GAF_HASHES),  # extract default
        ((runbook.T0_GAF, runbook.T1_GAF), None, GAF_HASHES),  # predates the field
        ((runbook.T0_GAF, runbook.T1_GAF), "all", ("t0-sha", "old-t1")),  # new t1
        ((runbook.T0_GAF, runbook.T1_GAF), "all", None),  # predates the hashes
    ],
)
def test_a_subset_selected_differently_is_cut_again(tmp_path, gafs, evidence, hashes):
    source = tmp_path / "protein2ipr.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source, gafs, evidence, hashes)

    assert "extract" in _names(source, subset, tmp_path)


#: The supra-domain settings a run made today records by default.
SUPRA_DEFAULTS = {
    "supra_mode": "bag",
    "supra_source": "pfam",
    "supra_duplicates": "drop",
}


def _finish(
    run_dir,
    rung,
    status="completed",
    manifests=runbook.MANIFESTS,
    fdr_threshold=None,
    parameters=SUPRA_DEFAULTS,
):
    """A rung manifest as run_dcgo_human writes it for this runbook's command."""
    command = runbook.rung_command(
        manifests / f"{rung}.json",
        run_dir / rung,
        run_dir / "subset.dat.gz",
        fdr_threshold,
    )
    (run_dir / rung).mkdir()
    (run_dir / rung / "run_manifest_go.json").write_text(
        json.dumps({"status": status, "command": command, "parameters": parameters})
    )


def test_completed_rungs_are_not_rerun(tmp_path):
    source = tmp_path / "src.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source)
    _finish(tmp_path, "single")
    _finish(tmp_path, "supra", "running")  # interrupted: never finalised

    names = _names(source, subset, tmp_path)
    assert "single" not in names
    assert names[names.index("supra") :] == [*runbook.RUNGS[1:], "eval"]


def test_a_completed_rung_from_other_manifests_is_rerun(tmp_path):
    # An interpro rung in the run dir must not be reused for an ssf cell.
    source = tmp_path / "src.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source)
    _finish(tmp_path, "single")
    ssf = (
        _ROOT / "validation" / "ablation_cells" / "ssf_manual_t0interpro" / "manifests"
    )
    names = [
        name for name, _ in runbook.build_steps(source, subset, tmp_path, tmp_path, ssf)
    ]
    assert "single" in names


def test_rungs_trained_before_the_supra_options_are_trained_again(tmp_path):
    """Their recorded command is the one replayed today, word for word; what
    changed is what it does. `single` was made today, `supra` in 2026-10
    (bag mode, every entry, repeats kept), `full` before bag mode."""
    source = tmp_path / "src.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source)
    _finish(tmp_path, "single")
    _finish(tmp_path, "supra", parameters={"supra_mode": "bag"})
    _finish(tmp_path, "full", parameters={})

    steps = dict(runbook.build_steps(source, subset, tmp_path, tmp_path))
    assert "single" not in steps
    assert "supra" in steps and "full" in steps
    single = runbook.rung_command(
        runbook.MANIFESTS / "single.json", tmp_path / "single", subset
    )
    assert runbook.stale_reasons(tmp_path / "single", single) == []
    note = " (not recorded: the run predates the option)"
    assert runbook.stale_reasons(tmp_path / "supra", steps["supra"]) == [
        f"run supra_source=all{note}, this run pfam",
        f"run supra_duplicates=keep{note}, this run drop",
    ]
    assert runbook.stale_reasons(tmp_path / "full", steps["full"])[0] == (
        f"run supra_mode=contiguous{note}, this run bag"
    )
    # No finished run, nothing to call stale.
    assert runbook.stale_reasons(tmp_path / "supra_input", steps["supra_input"]) == []


def test_a_dry_run_names_the_stale_rungs_and_why(tmp_path, capsys):
    run_dir = tmp_path / "runs"
    run_dir.mkdir()
    _finish(run_dir, "supra", parameters={"supra_mode": "bag"})
    argv = ["--dry-run", "--run-dir", str(run_dir), "--eval-dir", str(tmp_path / "e")]
    argv += ["--subset", str(run_dir / "subset.dat.gz")]
    assert runbook.main(argv) == 0
    printed = capsys.readouterr().out
    headers = [line for line in printed.splitlines() if line.startswith("# ")]
    assert "# single" in headers
    (stale,) = [line for line in headers if line.startswith("# supra ")]
    assert "stale: run supra_source=all" in stale
    assert "another command" not in stale
    assert "run supra_duplicates=keep" in stale
    # Nothing was started or written.
    assert sorted(p.name for p in run_dir.iterdir()) == ["supra"]


def test_a_new_subset_reruns_completed_rungs(tmp_path):
    _finish(tmp_path, "single")  # trained on whatever subset was there before

    names = _names(tmp_path / "src.dat.gz", tmp_path / "subset.dat.gz", tmp_path)
    assert names == ["extract", *runbook.RUNGS, "eval"]


def test_dry_run_prints_and_runs_nothing(tmp_path, capsys):
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    argv = ["--dry-run", "--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]
    assert runbook.main(argv) == 0
    printed = capsys.readouterr().out
    assert "# full" in printed and "validation/ablation.py" in printed
    assert not run_dir.exists()


def test_the_subset_sidecar_is_kept_with_the_rung_manifests(tmp_path, monkeypatch):
    # The subset sits in gitignored data/interim; its sidecar (archive, GAFs,
    # evidence filter) must travel with the committed evaluation.
    source = tmp_path / "src.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source)
    run_dir = tmp_path / "runs"
    run_dir.mkdir()
    for rung in runbook.RUNGS:
        _finish(run_dir, rung)
    monkeypatch.setattr(
        runbook.subprocess,
        "run",
        lambda *a, **k: runbook.subprocess.CompletedProcess(a, 0),
    )

    eval_dir = tmp_path / "eval"
    argv = ["--source", str(source), "--subset", str(subset)]
    argv += ["--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]
    assert runbook.main(argv) == 0

    copied = eval_dir / "manifests" / "subset.dat.gz.provenance.json"
    assert json.loads(copied.read_text())["evidence_filter"] == "all"
    assert {p.name for p in (eval_dir / "manifests").glob("*.json")} == {
        copied.name,
        *(f"{rung}.json" for rung in runbook.RUNGS),
    }


# --------------------------------------------------------------------------- #
# --fdr-threshold: the same chain at another FDR threshold                     #
# --------------------------------------------------------------------------- #
#: The no-option locations, spelled out: they must not move.
DEFAULT_RUN_DIR = "results/ablation-t0interpro/ipr_manual_v3"
DEFAULT_EVAL_DIR = "validation/ablation_cells/ipr_manual_t0interpro_v4"
#: The cell scored before the precision_at_budget ranking of 2026-12-21.
V3_EVAL_DIR = "validation/ablation_cells/ipr_manual_t0interpro_v3"
#: A cell committed before the supra-domain rule of 2026-11-30.
COMMITTED_EVAL_DIR = "validation/ablation_cells/ipr_manual_t0interpro"


def test_without_a_threshold_the_arguments_are_untouched():
    args = ["run_dcgo_human.py", "--fdr-threshold", "0.05", "--enable-true-path"]
    assert runbook.with_fdr_threshold(args, None) == args


def test_a_threshold_is_added_when_the_command_has_none():
    args = ["run_dcgo_human.py", "--num-cores", "8", "--enable-true-path"]
    assert runbook.with_fdr_threshold(args, 1e-3) == [
        *args,
        "--fdr-threshold",
        "0.001",
    ]


@pytest.mark.parametrize("rung", runbook.RUNGS)
def test_a_threshold_rung_differs_from_the_recorded_one_by_that_flag_alone(rung):
    manifest = runbook.MANIFESTS / f"{rung}.json"
    plain = runbook.rung_command(manifest, Path("out") / rung, SUBSET)

    command = runbook.rung_command(manifest, Path("out") / rung, SUBSET, 1e-3)

    assert command == [*plain[:-4], "--fdr-threshold", "0.001", *plain[-4:]]


def test_a_threshold_a_manifest_records_is_overridden(tmp_path):
    manifest = tmp_path / "full.json"
    command = ["python", "run_dcgo_human.py", "--fdr-threshold", "0.01"]
    command += ["--output-dir", "elsewhere", "--enable-true-path"]
    manifest.write_text(json.dumps({"command": command}))

    replayed = runbook.rung_command(manifest, Path("out"), SUBSET, 1e-3)

    # Given last, so it is the one the pipeline runs at.
    assert runbook.parse_run_request(replayed[2:]).fdr_threshold == 0.001
    # ... and without the option the command is replayed as recorded.
    plain = runbook.rung_command(manifest, Path("out"), SUBSET)
    assert runbook.parse_run_request(plain[2:]).fdr_threshold == 0.01


def test_directories_are_named_for_the_threshold():
    assert str(runbook.RUN_DIR) == DEFAULT_RUN_DIR
    assert str(runbook.EVAL_DIR) == DEFAULT_EVAL_DIR
    assert runbook.threshold_dir(runbook.RUN_DIR, None) == Path(DEFAULT_RUN_DIR)
    assert runbook.threshold_dir(runbook.RUN_DIR, 1e-3) == Path(
        f"{DEFAULT_RUN_DIR}_fdr0.001"
    )
    assert runbook.threshold_dir(runbook.EVAL_DIR, 0.001) == Path(
        f"{DEFAULT_EVAL_DIR}_fdr0.001"
    )
    # One spelling per value, however it was typed.
    assert runbook.fdr_threshold_arg("1e-3") == runbook.fdr_threshold_arg("0.001")


@pytest.mark.parametrize("bad", ["0", "-0.01", "5", "nan"])
def test_a_threshold_outside_the_unit_interval_is_rejected(bad, capsys):
    with pytest.raises(SystemExit):
        runbook.main(["--dry-run", "--fdr-threshold", bad])
    assert "--fdr-threshold" in capsys.readouterr().err


def _dry_run(argv, capsys):
    """``{step: printed command}`` of a dry run, plus the raw text."""
    assert runbook.main(["--dry-run", *argv]) == 0
    printed = capsys.readouterr().out
    lines = printed.splitlines()
    assert all(line.startswith("# ") for line in lines[::2])
    return dict(zip((line[2:] for line in lines[::2]), lines[1::2])), printed


def test_the_default_dry_run_is_the_recorded_commands(tmp_path, monkeypatch, capsys):
    # An empty working directory: nothing is extracted or finished, so every
    # step is printed, at the default (relative) locations.
    monkeypatch.chdir(tmp_path)
    steps, printed = _dry_run([], capsys)

    assert list(steps) == ["verify", "extract", *runbook.RUNGS, "eval"]
    assert "--fdr-threshold" not in printed
    for rung in runbook.RUNGS:
        recorded = json.loads((runbook.MANIFESTS / f"{rung}.json").read_text())
        args = recorded["command"][1:]
        args[args.index("--output-dir") + 1] = f"{DEFAULT_RUN_DIR}/{rung}"
        assert steps[rung] == " ".join(
            [
                sys.executable,
                *args,
                "--gaf",
                str(runbook.T0_GAF),
                "--interpro",
                str(SUBSET),
            ]
        )
    evaluate = steps["eval"].split()
    assert evaluate[evaluate.index("--run-dir") + 1] == DEFAULT_RUN_DIR
    assert evaluate[evaluate.index("--output-dir") + 1] == DEFAULT_EVAL_DIR
    assert not list(tmp_path.iterdir())


def test_a_threshold_dry_run_differs_only_in_the_flag_and_directories(
    tmp_path, monkeypatch, capsys
):
    monkeypatch.chdir(tmp_path)
    default, _ = _dry_run([], capsys)
    steps, _ = _dry_run(["--fdr-threshold", "1e-3"], capsys)

    assert list(steps) == list(default)
    inputs = f" --gaf {runbook.T0_GAF} --interpro {SUBSET}"
    for name, command in default.items():
        expected = command.replace(
            DEFAULT_RUN_DIR, f"{DEFAULT_RUN_DIR}_fdr0.001"
        ).replace(DEFAULT_EVAL_DIR, f"{DEFAULT_EVAL_DIR}_fdr0.001")
        if name in runbook.RUNGS:
            assert expected.endswith(inputs)
            expected = expected.removesuffix(inputs) + " --fdr-threshold 0.001" + inputs
            assert expected.count("--fdr-threshold") == 1
        assert steps[name] == expected
    assert not list(tmp_path.iterdir())


def test_explicit_directories_are_used_as_given(tmp_path, capsys):
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    argv = ["--fdr-threshold", "1e-3"]
    argv += ["--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]
    steps, _ = _dry_run(argv, capsys)

    assert f"--output-dir {run_dir / 'full'} " in steps["full"]
    assert f"--run-dir {run_dir} " in steps["eval"]
    assert f"--output-dir {eval_dir} " in steps["eval"]


def test_a_rung_finished_at_another_threshold_is_not_reused(tmp_path):
    # The resume rule compares commands, and the threshold is part of one.
    source = tmp_path / "src.dat.gz"
    subset = tmp_path / "subset.dat.gz"
    _cut(subset, source)
    _finish(tmp_path, "single")  # the recorded command: no --fdr-threshold
    _finish(tmp_path, "supra", fdr_threshold=1e-3)

    def names(fdr_threshold):
        steps = runbook.build_steps(
            source, subset, tmp_path, tmp_path, fdr_threshold=fdr_threshold
        )
        return [name for name, _ in steps]

    assert "single" in names(1e-3) and "supra" not in names(1e-3)
    assert "single" not in names(None) and "supra" in names(None)
    assert "single" in names(1e-4) and "supra" in names(1e-4)


#: The supra-domain settings a rung trained today records.
SUPRA_TODAY = {"supra_mode": "bag", "supra_source": "pfam", "supra_duplicates": "drop"}


def _recorded_at(manifest, fdr_threshold, **parameters):
    """A manifest that records the FDR threshold its run was made at."""
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(
        json.dumps(
            {
                "status": "completed",
                "parameters": {"fdr_threshold": fdr_threshold, **parameters},
            }
        )
    )


@pytest.mark.parametrize(
    "holds,argv",
    [
        (0.01, ["--fdr-threshold", "1e-3"]),  # the 0.01 cell is not replaced
        (0.001, []),  # ... nor a sensitivity cell by the recorded 0.01 commands
        (0.001, ["--fdr-threshold", "1e-4"]),
    ],
)
@pytest.mark.parametrize("where", ["run", "eval"])
def test_a_cell_at_another_threshold_is_never_replaced(
    tmp_path, capsys, monkeypatch, holds, argv, where
):
    # Not a dry run: were the refusal to fail, no step may really be launched.
    def launched(cmd, **_):
        raise AssertionError(f"a step was run: {cmd}")

    monkeypatch.setattr(runbook.subprocess, "run", launched)
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    if where == "run":
        _recorded_at(run_dir / "full" / "run_manifest_go.json", holds)
    else:
        _recorded_at(eval_dir / "manifests" / "full.json", holds)
    argv = [*argv, "--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]

    assert runbook.main(argv) == 2  # refused before any step is run

    captured = capsys.readouterr()
    assert captured.out == ""
    assert f"FDR threshold {holds!r}" in captured.err
    assert not (run_dir / "single").exists()


@pytest.mark.parametrize(
    "holds,argv", [(0.01, []), (0.001, ["--fdr-threshold", "1e-3"])]
)
def test_a_cell_at_the_same_threshold_is_not_refused(tmp_path, capsys, holds, argv):
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    _recorded_at(run_dir / "full" / "run_manifest_go.json", holds, **SUPRA_TODAY)
    _recorded_at(eval_dir / "manifests" / "full.json", holds, **SUPRA_TODAY)
    argv = [*argv, "--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]

    steps, _ = _dry_run(argv, capsys)
    assert "eval" in steps


@pytest.mark.parametrize(
    "recorded",
    [
        {},  # predates the options: contiguous, every entry, repeats kept
        {**SUPRA_TODAY, "supra_source": "all"},
        {**SUPRA_TODAY, "supra_duplicates": "keep"},
    ],
)
def test_a_cell_made_under_other_supra_settings_is_not_replaced(
    tmp_path, capsys, recorded
):
    # The evaluation directory is usually a committed cell; scoring a run made
    # under today's supra-domain rule into it would overwrite another method.
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    _recorded_at(eval_dir / "manifests" / "full.json", 0.01, **recorded)
    argv = ["--dry-run", "--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]

    assert runbook.main(argv) == 2

    captured = capsys.readouterr()
    assert captured.out == ""
    assert "other supra-domain settings" in captured.err
    assert str(eval_dir / "manifests" / "full.json") in captured.err


def test_a_committed_cell_is_not_replaced(monkeypatch, capsys):
    # In the repository itself: a cell committed before the supra-domain rule
    # of 2026-11-30 is refused as a destination ...
    monkeypatch.chdir(runbook.REPO)
    assert runbook.main(["--dry-run", "--eval-dir", COMMITTED_EVAL_DIR]) == 2
    assert "other supra-domain settings" in capsys.readouterr().err
    # ... and the run with no directories given does not point at one.
    assert runbook.main(["--dry-run"]) == 0
    assert DEFAULT_EVAL_DIR in capsys.readouterr().out


@pytest.mark.parametrize("suffix", ["", "_allspecies", "_fdr0.001", "_manual_htp"])
def test_a_cell_ranked_the_old_way_is_not_replaced(suffix, monkeypatch, capsys):
    # The committed v3 cells were scored before the h-score tie-break and the
    # direct-row budget: refused as a destination, however the cell was made.
    monkeypatch.chdir(runbook.REPO)
    assert runbook.ranking_conflicts(Path(V3_EVAL_DIR + suffix))
    args = ["--dry-run", "--eval-dir", V3_EVAL_DIR + suffix]
    if suffix == "_allspecies":
        args += ["--species", "allspecies"]
    elif suffix == "_manual_htp":
        args += ["--evidence-filter", "manual_htp"]
    elif suffix == "_fdr0.001":
        args += ["--fdr-threshold", "1e-3"]
    assert runbook.main(args) == 2
    assert "another ranking rule" in capsys.readouterr().err


def test_a_match_cell_ranked_the_old_way_is_refused(monkeypatch, capsys):
    # Its budget may have counted ancestor rows: refused before any step.
    monkeypatch.chdir(runbook.REPO)
    args = ["--dry-run", "--species", "allspecies", "--match-cell", V3_EVAL_DIR]
    args += ["--eval-dir", "validation/ablation_cells/absent_cell"]
    args += ["--run-dir", "results/ablation-t0interpro/ipr_manual_v3_allspecies"]
    assert runbook.main(args) == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "match a cell scored under another ranking rule" in captured.err


def test_rescoring_keeps_the_earlier_cells_evaluation_log(tmp_path):
    run_dir = tmp_path / "runs"
    v3, v4 = tmp_path / "cell_v3", tmp_path / "cell_v4"
    assert runbook.step_log(run_dir, v4, "full") == run_dir / "full.log"
    assert runbook.step_log(run_dir, v3, "full") == run_dir / "full.log"
    for step in ("verify", "extract", "eval"):
        old, new = (
            runbook.step_log(run_dir, v3, step),
            runbook.step_log(run_dir, v4, step),
        )
        assert old != new and new == run_dir / f"{step}_cell_v4.log"


def test_a_cell_ranked_this_way_is_rescored_in_place(tmp_path):
    table = tmp_path / "ablation_domain_centric.tsv"
    table.write_text(f"rung\tmetric\tranking\nsingle\tprecision\t{runbook.RANKING}\n")
    assert runbook.ranking_conflicts(tmp_path) == []
    assert runbook.ranking_conflicts(tmp_path / "absent") == []
    table.write_text("rung\tmetric\nsingle\tprecision\n")
    assert "before 2026-12-21" in runbook.ranking_conflicts(tmp_path)[0]


@pytest.mark.parametrize(
    "override",
    [
        ["--eval-arg=--output-dir", f"--eval-arg={COMMITTED_EVAL_DIR}"],
        [f"--eval-arg=--output-dir={COMMITTED_EVAL_DIR}"],
        ["--eval-arg=--run-dir", "--eval-arg=elsewhere"],
        ["--eval-arg=--out", "--eval-arg=elsewhere"],  # an argparse abbreviation
        [f"--eval-arg=--match-cell={COMMITTED_EVAL_DIR}"],  # checked only up top
        ["--eval-arg=--match", f"--eval-arg={COMMITTED_EVAL_DIR}"],
    ],
)
def test_eval_args_cannot_move_the_directories(override, capsys):
    # The checks and the manifest copy go by --run-dir/--eval-dir, so the
    # evaluator must not be pointed anywhere else behind their back.
    with pytest.raises(SystemExit):
        runbook.main(["--dry-run", "--fdr-threshold", "1e-3", *override])
    assert "--eval-arg may not set" in capsys.readouterr().err


def test_a_cell_made_under_todays_supra_settings_is_scored_into(tmp_path):
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    _recorded_at(eval_dir / "manifests" / "full.json", 0.01, **SUPRA_TODAY)

    assert runbook.supra_rule_conflicts(run_dir, eval_dir, tmp_path / "subset") == []


@pytest.mark.parametrize(
    "content,expected",
    [
        ({"parameters": {"fdr_threshold": 0.001}}, 0.001),
        ({"parameters": {"fdr_threshold": 1}}, 1.0),
        ({"parameters": {}}, None),
        ({"parameters": None}, None),
        ({"status": "completed"}, None),
    ],
)
def test_the_threshold_a_manifest_records(tmp_path, content, expected):
    manifest = tmp_path / "run_manifest_go.json"
    assert runbook.recorded_threshold(manifest) is None  # no manifest yet
    manifest.write_text(json.dumps(content))

    assert runbook.recorded_threshold(manifest) == expected


def test_a_manifest_without_a_threshold_is_not_a_conflict(tmp_path):
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    (run_dir / "full").mkdir(parents=True)
    (run_dir / "full" / "run_manifest_go.json").write_text(
        json.dumps({"status": "completed", "parameters": None})
    )

    assert runbook.threshold_conflicts(run_dir, eval_dir, fdr_threshold=1e-3) == []


# --------------------------------------------------------------------------- #
# --species allspecies / --evidence-filter: another training universe          #
# --------------------------------------------------------------------------- #
def _flag(command, flag):
    """The value after ``flag`` in a command (list or printed string)."""
    words = command.split() if isinstance(command, str) else command
    return words[words.index(flag) + 1]


@pytest.mark.parametrize("rung", runbook.RUNGS)
def test_an_allspecies_rung_changes_only_the_training_inputs(rung):
    manifest = runbook.MANIFESTS / f"{rung}.json"
    human = runbook.rung_command(manifest, Path("out") / rung, SUBSET)
    training = Path("allspecies.dat.gz")

    command = runbook.rung_command(
        manifest, Path("out") / rung, training, species="allspecies"
    )

    assert command == [
        *human[:-4],
        "--species",
        "allspecies",
        "--gaf",
        str(runbook.ALLSPECIES_GAF),
        "--interpro",
        str(training),
    ]
    request = runbook.parse_run_request(command[2:])
    assert request.species == "allspecies"
    assert request.evidence_filter == "manual"


@pytest.mark.parametrize("rung", runbook.RUNGS)
def test_an_evidence_filter_rung_differs_by_that_flag_alone(rung):
    manifest = runbook.MANIFESTS / f"{rung}.json"
    plain = runbook.rung_command(manifest, Path("out") / rung, SUBSET)

    command = runbook.rung_command(
        manifest, Path("out") / rung, SUBSET, evidence_filter="manual_htp"
    )

    assert command == [*plain[:-4], "--evidence-filter", "manual_htp", *plain[-4:]]
    assert runbook.parse_run_request(command[2:]).evidence_filter == "manual_htp"


def test_directories_are_named_for_each_setting():
    base = Path("results/cell")
    assert runbook.cell_dir(base) == base
    assert runbook.cell_dir(base, "allspecies") == Path("results/cell_allspecies")
    assert runbook.cell_dir(base, evidence_filter="manual_htp") == Path(
        "results/cell_manual_htp"
    )
    assert runbook.cell_dir(base, "allspecies", "manual_htp", 1e-3) == Path(
        "results/cell_allspecies_manual_htp_fdr0.001"
    )
    # The threshold alone names a directory as it always has.
    assert runbook.cell_dir(base, fdr_threshold=1e-3) == runbook.threshold_dir(
        base, 1e-3
    )


@pytest.mark.parametrize(
    "argv,suffix",
    [
        (["--species", "allspecies"], "_allspecies"),
        (["--evidence-filter", "manual_htp"], "_manual_htp"),
        (
            ["--species", "allspecies", "--fdr-threshold", "1e-3"],
            "_allspecies_fdr0.001",
        ),
        (["--evidence-filter", "manual"], ""),  # the recorded filter: no change
    ],
)
def test_default_directories_follow_the_settings(
    tmp_path, monkeypatch, capsys, argv, suffix
):
    monkeypatch.chdir(tmp_path)
    steps, _ = _dry_run(argv, capsys)

    assert _flag(steps["eval"], "--run-dir") == DEFAULT_RUN_DIR + suffix
    assert _flag(steps["eval"], "--output-dir") == DEFAULT_EVAL_DIR + suffix
    assert _flag(steps["full"], "--output-dir") == f"{DEFAULT_RUN_DIR}{suffix}/full"


def test_the_recorded_evidence_filter_given_again_changes_nothing(
    tmp_path, monkeypatch, capsys
):
    monkeypatch.chdir(tmp_path)
    default, _ = _dry_run([], capsys)
    steps, _ = _dry_run(["--evidence-filter", "manual"], capsys)
    assert steps == default


def test_the_evaluator_scores_under_the_filter_the_manifests_record(
    tmp_path, monkeypatch, capsys
):
    # ipr_all manifests record --evidence-filter all. Giving it again names no
    # new directory, but the evaluator must still be told, or it refuses the
    # rungs (its default is manual).
    manifests = _ROOT / "validation/ablation_cells/ipr_all/manifests"
    monkeypatch.chdir(tmp_path)
    for extra in ([], ["--evidence-filter", "all"]):
        steps, _ = _dry_run(["--manifests", str(manifests), *extra], capsys)
        assert _flag(steps["eval"].split(), "--evidence-filter") == "all"
        assert _flag(steps["single"].split(), "--evidence-filter") == "all"


def test_an_allspecies_cell_trains_wide_and_evaluates_as_the_human_cell(
    tmp_path, monkeypatch, capsys
):
    monkeypatch.chdir(tmp_path)
    human, _ = _dry_run([], capsys)
    steps, printed = _dry_run(["--species", "allspecies"], capsys)

    # The training GAF is spliced, then the human subset (transfer) and the
    # all-species one (training) are both cut from the archive when absent.
    assert list(steps) == [
        "verify",
        "extract",
        "splice",
        "extract_training",
        *runbook.RUNGS,
        "eval",
    ]
    assert steps["extract"] == human["extract"]
    splice = steps["splice"].split()
    assert _flag(splice, "--base") == str(runbook.ALLSPECIES_BASE_GAF)
    assert _flag(splice, "--replacement") == str(runbook.T0_GAF)
    assert _flag(splice, "--output") == str(runbook.ALLSPECIES_GAF)
    extract = steps["extract_training"].split()
    assert _flag(extract, "--gaf") == str(runbook.ALLSPECIES_GAF)
    assert extract.count("--gaf") == 1
    assert _flag(extract, "--output") == str(runbook.ALLSPECIES_SUBSET)
    assert _flag(extract, "--source") == str(runbook.ARCHIVE)
    assert _flag(extract, "--evidence-filter") == "all"
    for rung in runbook.RUNGS:
        assert _flag(steps[rung], "--gaf") == str(runbook.ALLSPECIES_GAF)
        assert _flag(steps[rung], "--interpro") == str(runbook.ALLSPECIES_SUBSET)
        assert _flag(steps[rung], "--species") == "allspecies"

    # The evaluation is the human cell's, plus the two training files and the
    # directories; nothing about the cohort, transfer or scoring moves.
    evaluate = steps["eval"].split()
    assert _flag(evaluate, "--training-interpro") == str(runbook.ALLSPECIES_SUBSET)
    assert _flag(evaluate, "--training-gaf") == str(runbook.ALLSPECIES_GAF)
    for flag in ("--t0-gaf", "--t1-gaf", "--interpro", "--cohort-interpro"):
        assert _flag(evaluate, flag) == _flag(human["eval"], flag)
    assert _flag(evaluate, "--interpro") == str(SUBSET)
    assert "--evidence-filter" not in evaluate
    # Scored to match the committed human cell: same inputs, same budget.
    assert _flag(evaluate, "--match-cell") == DEFAULT_EVAL_DIR
    stripped = (
        steps["eval"]
        .replace(
            f" --training-interpro {runbook.ALLSPECIES_SUBSET}"
            f" --training-gaf {runbook.ALLSPECIES_GAF}",
            "",
        )
        .replace(f" --match-cell {DEFAULT_EVAL_DIR}", "")
        .replace("_allspecies", "")
    )
    assert stripped == human["eval"]
    assert not list(tmp_path.iterdir())


def _spliced(tmp_path, monkeypatch, base_sha=None):
    """A current spliced training GAF in ``tmp_path`` (sidecar, fake hashes)."""
    spliced = tmp_path / "spliced.gaf.gz"
    monkeypatch.setattr(runbook, "ALLSPECIES_GAF", spliced)
    monkeypatch.setitem(runbook.TRAINING_GAFS, "allspecies", spliced)
    spliced.write_bytes(b"")
    base_hash, t0_hash = _fake_hashes((runbook.ALLSPECIES_BASE_GAF, runbook.T0_GAF))
    runbook.splice_sidecar(spliced).write_text(
        json.dumps(
            {
                "base": str(runbook.ALLSPECIES_BASE_GAF),
                "base_sha256": base_sha or base_hash,
                "replacement": str(runbook.T0_GAF),
                "replacement_sha256": t0_hash,
            }
        )
    )
    return spliced


def test_a_current_training_subset_is_reused(tmp_path, monkeypatch):
    _spliced(tmp_path, monkeypatch)
    source = tmp_path / "src.dat.gz"
    subset, training = tmp_path / "subset.dat.gz", tmp_path / "wide.dat.gz"
    _cut(subset, source)
    _cut(
        training,
        source,
        (runbook.ALLSPECIES_GAF,),
        hashes=_fake_hashes((runbook.ALLSPECIES_GAF,)),
    )

    def names(training_subset):
        steps = runbook.build_steps(
            source,
            subset,
            tmp_path,
            tmp_path,
            species="allspecies",
            training_subset=training_subset,
        )
        return [name for name, _ in steps]

    assert names(training) == [*runbook.RUNGS, "eval"]
    # Selected by another GAF (the human ones): cut again.
    assert "extract_training" in names(subset)


def test_a_finished_allspecies_rung_is_reused_and_a_human_one_is_not(
    tmp_path, monkeypatch
):
    _spliced(tmp_path, monkeypatch)
    source = tmp_path / "src.dat.gz"
    subset, training = tmp_path / "subset.dat.gz", tmp_path / "wide.dat.gz"
    _cut(subset, source)
    _cut(
        training,
        source,
        (runbook.ALLSPECIES_GAF,),
        hashes=_fake_hashes((runbook.ALLSPECIES_GAF,)),
    )
    for rung, species in (("single", "allspecies"), ("supra", "human")):
        command = runbook.rung_command(
            runbook.MANIFESTS / f"{rung}.json",
            tmp_path / rung,
            training if species == "allspecies" else subset,
            species=species,
        )
        (tmp_path / rung).mkdir()
        (tmp_path / rung / "run_manifest_go.json").write_text(
            json.dumps(
                {
                    "status": "completed",
                    "command": command,
                    "parameters": SUPRA_DEFAULTS,
                }
            )
        )

    steps = runbook.build_steps(
        source,
        subset,
        tmp_path,
        tmp_path,
        species="allspecies",
        training_subset=training,
    )
    names = [name for name, _ in steps]
    assert "single" not in names and "supra" in names


def test_a_training_subset_needs_another_species(capsys):
    with pytest.raises(SystemExit):
        runbook.main(["--dry-run", "--training-subset", "x.dat.gz"])
    assert (
        "--training-subset applies to --species allspecies" in capsys.readouterr().err
    )


@pytest.mark.parametrize(
    "recorded,argv,setting",
    [
        ({"species": "human"}, ["--species", "allspecies"], "species human"),
        ({"species": "allspecies"}, [], "species allspecies"),
        (
            {"evidence_filter": "manual"},
            ["--evidence-filter", "manual_htp"],
            "evidence_filter manual",
        ),
        ({"evidence_filter": "manual_htp"}, [], "evidence_filter manual_htp"),
    ],
)
@pytest.mark.parametrize("where", ["run", "eval"])
def test_a_cell_on_another_universe_is_never_replaced(
    tmp_path, capsys, monkeypatch, recorded, argv, setting, where
):
    def launched(cmd, **_):
        raise AssertionError(f"a step was run: {cmd}")

    monkeypatch.setattr(runbook.subprocess, "run", launched)
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    found = (
        run_dir / "full" / "run_manifest_go.json"
        if where == "run"
        else eval_dir / "manifests" / "full.json"
    )
    _recorded_at(found, 0.01, **SUPRA_TODAY, **recorded)
    argv = [*argv, "--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]

    assert runbook.main(argv) == 2  # refused before any step is run

    captured = capsys.readouterr()
    assert captured.out == ""
    assert f"trained with {setting}" in captured.err
    assert "another species or under another evidence filter" in captured.err
    assert not (run_dir / "single").exists()


@pytest.mark.parametrize(
    "recorded,argv",
    [
        ({"species": "human", "evidence_filter": "manual"}, []),
        (
            {"species": "allspecies", "evidence_filter": "manual"},
            ["--species", "allspecies"],
        ),
        (
            {"species": "human", "evidence_filter": "manual_htp"},
            ["--evidence-filter", "manual_htp"],
        ),
    ],
)
def test_a_cell_on_the_same_universe_is_not_refused(tmp_path, capsys, recorded, argv):
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    _recorded_at(
        run_dir / "full" / "run_manifest_go.json", 0.01, **SUPRA_TODAY, **recorded
    )
    _recorded_at(eval_dir / "manifests" / "full.json", 0.01, **SUPRA_TODAY, **recorded)
    argv = [*argv, "--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]

    steps, _ = _dry_run(argv, capsys)
    assert "eval" in steps


def test_an_evidence_filter_reaches_every_rung_and_the_evaluator(
    tmp_path, monkeypatch, capsys
):
    monkeypatch.chdir(tmp_path)
    steps, _ = _dry_run(["--evidence-filter", "manual_htp"], capsys)

    for rung in runbook.RUNGS:
        assert _flag(steps[rung], "--evidence-filter") == "manual_htp"
        assert _flag(steps[rung], "--gaf") == str(runbook.T0_GAF)
    assert _flag(steps["eval"], "--evidence-filter") == "manual_htp"
    # The subset is selected under any evidence, whatever the training filter.
    assert _flag(steps["extract"], "--evidence-filter") == "all"
    assert "--training-gaf" not in steps["eval"]


def test_both_subset_sidecars_are_kept_with_an_allspecies_cell(tmp_path, monkeypatch):
    _spliced(tmp_path, monkeypatch)
    source = tmp_path / "src.dat.gz"
    subset, training = tmp_path / "subset.dat.gz", tmp_path / "wide.dat.gz"
    _cut(subset, source)
    _cut(
        training,
        source,
        (runbook.ALLSPECIES_GAF,),
        hashes=_fake_hashes((runbook.ALLSPECIES_GAF,)),
    )
    run_dir, eval_dir = tmp_path / "runs", tmp_path / "eval"
    run_dir.mkdir()
    for rung in runbook.RUNGS:
        (run_dir / rung).mkdir()
        (run_dir / rung / "run_manifest_go.json").write_text(
            json.dumps({"status": "running"})
        )
    monkeypatch.setattr(
        runbook.subprocess,
        "run",
        lambda *a, **k: runbook.subprocess.CompletedProcess(a, 0),
    )
    argv = ["--source", str(source), "--subset", str(subset)]
    argv += ["--species", "allspecies", "--training-subset", str(training)]
    argv += ["--run-dir", str(run_dir), "--eval-dir", str(eval_dir)]

    assert runbook.main(argv) == 0

    sidecars = {p.name for p in (eval_dir / "manifests").glob("*.provenance.json")}
    assert sidecars == {
        "subset.dat.gz.provenance.json",
        "wide.dat.gz.provenance.json",
        "spliced.gaf.gz.provenance.json",
    }


def test_a_splice_of_other_bytes_is_made_again_with_its_subset(tmp_path, monkeypatch):
    _spliced(tmp_path, monkeypatch, base_sha="an-older-base")
    source = tmp_path / "src.dat.gz"
    subset, training = tmp_path / "subset.dat.gz", tmp_path / "wide.dat.gz"
    _cut(subset, source)
    _cut(
        training,
        source,
        (runbook.ALLSPECIES_GAF,),
        hashes=_fake_hashes((runbook.ALLSPECIES_GAF,)),
    )
    names = [
        name
        for name, _ in runbook.build_steps(
            source,
            subset,
            tmp_path,
            tmp_path,
            species="allspecies",
            training_subset=training,
        )
    ]
    assert names[:2] == ["splice", "extract_training"]


def test_the_training_gaf_is_the_splice_not_the_raw_release():
    assert runbook.TRAINING_GAFS["allspecies"] == runbook.ALLSPECIES_GAF
    assert runbook.ALLSPECIES_GAF != runbook.ALLSPECIES_BASE_GAF
    # A new name: the subset cut by the unspliced release is not overwritten.
    assert runbook.ALLSPECIES_SUBSET != Path(
        "data/interim/protein2ipr_allspecies_t0_2021_ipr85.dat.gz"
    )


@pytest.mark.parametrize(
    "species,evidence,fdr,expected",
    [
        ("human", None, None, None),
        ("allspecies", None, None, runbook.EVAL_DIR),
        ("human", "manual_htp", None, runbook.EVAL_DIR),
        ("human", None, 1e-3, None),
        (
            "allspecies",
            None,
            1e-3,
            runbook.EVAL_DIR.with_name(runbook.EVAL_DIR.name + "_fdr0.001"),
        ),
    ],
)
def test_a_training_only_variant_is_scored_to_match_the_human_cell(
    species, evidence, fdr, expected
):
    assert runbook.default_match_cell(species, evidence, fdr) == expected
    assert runbook.default_match_cell(species, evidence, fdr, Path("ssf")) is None


def test_an_evidence_filter_cell_matches_the_human_cell(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    steps, _ = _dry_run(["--evidence-filter", "manual_htp"], capsys)
    assert _flag(steps["eval"], "--match-cell") == DEFAULT_EVAL_DIR
    steps, _ = _dry_run([], capsys)
    assert "--match-cell" not in steps["eval"]
    steps, _ = _dry_run(
        ["--evidence-filter", "manual_htp", "--match-cell", "x"], capsys
    )
    assert _flag(steps["eval"], "--match-cell") == "x"
