"""Rerun the §4 ``ipr_manual`` ablation cell on InterPro 85.0 (t0) architectures.

TODO.md P0 "Remove temporal look-ahead from domain architectures": the committed
cell trains on GOA release 205 (2021-04-21) but reads the 2026-07 protein2ipr,
both in training and in the evaluator's transfer step. InterPro 85.0
(2021-04-08) is the last release before the t0 GAF. Three steps, each printed
before it runs and logged to ``<run-dir>/<step>.log``:

1. **Extract** the human subset of the archived protein2ipr. Proteins are
   selected by the t0 *and* t1 GAFs under any evidence, so every training
   protein and every held-out protein the evaluator transfers to has t0
   architectures. (The current subset was selected by the t1 GAF's non-IEA
   proteins alone, a strict subset of this.) Skipped when the subset exists
   and its provenance marker records this exact extraction: the same source,
   GAFs (by path and SHA-256) and evidence filter.
2. **Train** the nine rungs: exactly the commands recorded in
   ``validation/ablation_manifests/<rung>.json``, with ``--output-dir`` moved
   under ``--run-dir`` and ``--gaf``/``--interpro`` added.
3. **Evaluate** with ``validation/ablation.py`` under the committed
   evaluation's arguments (all defaults besides the GAFs and run dir), plus
   ``--interpro`` set to the subset and ``--cohort-interpro`` to the committed
   cell's file: every arm is scored on the committed cohort, and a cohort
   protein with no domain in the subset counts as a miss instead of leaving
   the denominator. The rung manifests are copied to ``<eval-dir>/manifests/``,
   as for the other cells, with the subset's provenance sidecar (the archive,
   GAFs and evidence filter it was cut with).

Run it from the repository root; paths are relative to it, and ``data/`` must
hold the inputs. The md5 of the archived protein2ipr is verified first
(``scripts/download_data.py --group interpro-85``). Resumable: a rung whose
manifest says ``completed`` with the same command is not rerun, unless the
subset is being cut again
— and the evaluator refuses a rung trained on a different protein2ipr than
``--subset`` regardless.

The recorded commands name no ``--supra-source`` or ``--supra-duplicates``, so
every rung is trained under the pipeline's defaults of today: combinations
from Pfam-matched InterPro entries only (InterPro's own definition of a domain
architecture; single-entry tests are unaffected), minus those carried by
exactly the proteins of one of their own parts. The new run manifests, copied
to ``<eval-dir>/manifests/``, record both settings; the committed manifests
the commands are read from predate the options and stay as they are. A
finished rung is reused only if its manifest records the settings its command
has today, so rungs trained before the options existed are stale: they are
trained again, and ``--dry-run`` names them with the reason.

``--fdr-threshold X`` reruns the same chain with every rung at FDR threshold
``X``: the sensitivity check on the 0.01 the committed cells use (the paper's
value is 1e-3; on the human-only universe, far smaller than the paper's
all-species one, it costs more power). The run and evaluation directories then
default to ``<default>_fdr<X>``, and a directory that already holds a rung made
at another threshold is refused, so such a cell neither replaces the 0.01 one
nor resumes from its rungs. The rerun is not a filter of the 0.01 run's files.
Every rung's significant table at ``X`` is the 0.01 table's rows with adjusted
p <= X, values unchanged; but the propagated file the four output-propagation
rungs are scored from is not. Its rows and q-values survive the same cut, while
``association_score``, ``annotation_type`` and ``direct_source_term`` are
merged over the whole significant set and so depend on where it was cut.

Dry run of the whole chain without the archive: pass the current subset as
``--source`` (with scratch ``--subset``/``--run-dir``/``--eval-dir``). A wider
selection filtered out of a file that holds only selected proteins is that
file again, so it must reproduce the committed ``ipr_manual`` numbers exactly.

    uv run python scripts/run_t0_interpro_ablation.py
    uv run python scripts/run_t0_interpro_ablation.py --dry-run   # print only
    uv run python scripts/run_t0_interpro_ablation.py --fdr-threshold 1e-3
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

from src.run_manifest import (  # noqa: E402
    manifest_filename,
    parameter_mismatches,
    sha256_file,
)
from src.runner import parse_run_request, reuse_problems  # noqa: E402
from src.universe_provenance import marker_path, read_marker  # noqa: E402

MANIFESTS = REPO / "validation" / "ablation_manifests"
ARCHIVE = Path("data/raw/interpro_archive/85.0/protein2ipr.dat.gz")
T0_GAF = Path("data/raw/goa_archive/goa_human.gaf.205.gz")
T1_GAF = Path("data/raw/goa_annotations/goa_human.gaf.gz")
#: Selects the subset: any protein either GAF annotates, under any evidence.
EVIDENCE_FILTER = "all"
#: The committed ipr_manual cell's protein2ipr, whose proteins are the cohort.
COHORT = Path("data/interim/protein2ipr_human.dat.gz")
#: Where the cell is trained and evaluated when no directory is given. "v3":
#: the cell under the supra-domain rule of 2026-11-30. The committed cells
#: ``ipr_manual_t0interpro`` and ``ipr_manual_t0interpro_v2`` were made under
#: earlier rules and are never scored into (:func:`supra_rule_conflicts`).
RUN_DIR = Path("results/ablation-t0interpro/ipr_manual_v3")
EVAL_DIR = Path("validation/ablation_cells/ipr_manual_t0interpro_v3")
#: ``validation/ablation.py`` options this script sets itself. ``--eval-arg``
#: may not name them: the directory checks and the manifest copy below go by
#: this script's own ``--run-dir``/``--eval-dir``.
OWNED_EVAL_FLAGS = ("--run-dir", "--output-dir")
#: The pipeline option ``--fdr-threshold`` here sets in every rung command.
FDR_FLAG = "--fdr-threshold"
RUNGS = (
    "single",
    "supra",
    "supra_input",
    "supra_relative",
    "supra_output",
    "supra_input_relative",
    "supra_input_output",
    "supra_relative_output",
    "full",
)


def fdr_threshold_arg(text: str) -> float:
    """An ``--fdr-threshold`` value: a number in (0, 1], as the pipeline requires."""
    value = float(text)
    if not 0.0 < value <= 1.0:
        raise argparse.ArgumentTypeError(f"must be in (0, 1], got {text}")
    return value


def threshold_dir(base: Path, fdr_threshold: float | None) -> Path:
    """``base``, or with a threshold its sibling ``<base>_fdr<threshold>``."""
    if fdr_threshold is None:
        return base
    return base.with_name(f"{base.name}_fdr{fdr_threshold!r}")


def with_fdr_threshold(args: list[str], fdr_threshold: float | None) -> list[str]:
    """Pipeline arguments with the FDR threshold set (``None``: unchanged).

    The flag is added at the end. If the arguments already carry a threshold
    this one still decides: argparse keeps the last value given.
    """
    if fdr_threshold is None:
        return list(args)
    return [*args, FDR_FLAG, repr(fdr_threshold)]


def rung_command(
    manifest: Path,
    output_dir: Path,
    interpro: Path,
    fdr_threshold: float | None = None,
) -> list[str]:
    """The command a rung's manifest records, re-pointed at t0 inputs.

    Only the interpreter (``command[0]``), the ``--output-dir`` value and the
    two input flags change; every analysis flag is the recorded one — except
    the FDR threshold when ``fdr_threshold`` is given.
    """
    args = json.loads(manifest.read_text(encoding="utf-8"))["command"][1:]
    args[args.index("--output-dir") + 1] = str(output_dir)
    args = with_fdr_threshold(args, fdr_threshold)
    return [sys.executable, *args, "--gaf", str(T0_GAF), "--interpro", str(interpro)]


def stale_reasons(output_dir: Path, command: list[str]) -> list[str]:
    """Why a rung's finished run is not the run ``command`` would make.

    Empty when there is no finished run to speak of (no manifest, or one never
    finalised) and when the finished run can be reused. Otherwise the reasons
    it cannot (``src.runner.reuse_problems``): it was made from other
    manifests (another ``--domain-key``, say), or under other supra-domain
    settings than the command has today — which is every rung trained before
    ``--supra-source`` and ``--supra-duplicates`` existed.
    """
    manifest = output_dir / manifest_filename("go")
    if (
        not manifest.exists()
        or json.loads(manifest.read_text(encoding="utf-8"))["status"] != "completed"
    ):
        return []
    return reuse_problems(manifest, command)


def completed(output_dir: Path, command: list[str] | None = None) -> bool:
    """Whether a rung's run finished (its manifest is finalised).

    With ``command``, also whether it is the run that command would make
    (no :func:`stale_reasons`): otherwise it is not reused.
    """
    manifest = output_dir / manifest_filename("go")
    return (
        manifest.exists()
        and json.loads(manifest.read_text(encoding="utf-8"))["status"] == "completed"
        and (command is None or not reuse_problems(manifest, command))
    )


def recorded_threshold(manifest: Path) -> float | None:
    """The FDR threshold a run manifest records (``None``: no manifest or field)."""
    if not manifest.exists():
        return None
    data = json.loads(manifest.read_text(encoding="utf-8"))
    value = (data.get("parameters") or {}).get("fdr_threshold")
    return None if value is None else float(value)


def threshold_conflicts(
    run_dir: Path,
    eval_dir: Path,
    manifests: Path = MANIFESTS,
    fdr_threshold: float | None = None,
) -> list[str]:
    """Rungs already in ``run_dir``/``eval_dir`` at another FDR threshold.

    Each rung is trained at ``fdr_threshold``, or with none given at the
    threshold its committed manifest records. A run or evaluation directory
    holding that rung at a different threshold belongs to another cell, which
    this run would replace rung by rung; one line per such manifest. Manifests
    that record no threshold are not checked.
    """
    problems = []
    for rung in RUNGS:
        want = fdr_threshold
        if want is None:
            want = recorded_threshold(manifests / f"{rung}.json")
        if want is None:
            continue
        for found in (
            run_dir / rung / manifest_filename("go"),
            eval_dir / "manifests" / f"{rung}.json",
        ):
            have = recorded_threshold(found)
            if have is not None and have != want:
                problems.append(
                    f"{found} is at FDR threshold {have!r}; this run is at {want!r}"
                )
    return problems


def selection_hashes() -> tuple[str, ...] | None:
    """SHA-256 of the two selecting GAFs, or ``None`` if either is missing.

    The t1 GAF sits at a current-release path a new download overwrites, so
    a subset is reused only if the GAF *bytes* that selected it are unchanged.
    """
    if not (T0_GAF.exists() and T1_GAF.exists()):
        return None
    return (sha256_file(T0_GAF), sha256_file(T1_GAF))


def supra_rule_conflicts(
    run_dir: Path,
    eval_dir: Path,
    interpro: Path,
    manifests: Path = MANIFESTS,
    fdr_threshold: float | None = None,
) -> list[str]:
    """Rung manifests in ``eval_dir`` made under other supra-domain settings.

    ``eval_dir`` holds a scored cell, usually a committed one. If its rungs
    formed supra-domains differently from the commands this run executes
    (``--supra-mode``, ``--supra-source``, ``--supra-duplicates``; a manifest
    that predates an option is read as the behaviour before it), scoring into
    that directory would replace the cell with one made by another method; one
    line per such manifest. Rungs in ``run_dir`` are not checked here: a stale
    training run is trained again, which :func:`stale_reasons` reports.
    """
    problems = []
    for rung in RUNGS:
        found = eval_dir / "manifests" / f"{rung}.json"
        if not found.exists():
            continue
        command = rung_command(
            manifests / f"{rung}.json", run_dir / rung, interpro, fdr_threshold
        )
        settings = parse_run_request(command[2:]).supra_settings
        problems += [
            f"{found}: {problem}"
            for problem in parameter_mismatches(found, settings, reader="this run")
        ]
    return problems


def build_steps(
    source: Path,
    subset: Path,
    run_dir: Path,
    eval_dir: Path,
    manifests: Path = MANIFESTS,
    domain_key: str = "interpro",
    extra_eval_args: tuple[str, ...] = (),
    fdr_threshold: float | None = None,
) -> list[tuple[str, list[str]]]:
    """(log name, command) for every step still to run, in order.

    ``manifests`` selects which committed cell's rung commands are replayed
    (the ``ipr_manual`` manifests by default; a ``--domain-key ssf`` cell's
    manifests already carry that flag). ``domain_key`` is passed to the
    evaluator so it reads the rung files the pipeline names after the key.
    ``fdr_threshold`` sets every rung's FDR threshold; the evaluator takes no
    threshold (it scores whatever rows the rungs wrote).
    """
    steps = []
    if source == ARCHIVE:
        steps.append(
            (
                "verify",
                [sys.executable, "scripts/download_data.py", "--group", "interpro-85"],
            )
        )
    marker = read_marker(subset)
    extracting = not (
        subset.exists()
        and marker is not None
        and (marker.interpro_source, marker.selection_sources, marker.evidence_filter)
        == (str(source), (str(T0_GAF), str(T1_GAF)), EVIDENCE_FILTER)
        and marker.selection_sha256 is not None
        and marker.selection_sha256 == selection_hashes()
    )
    if extracting:
        steps.append(
            (
                "extract",
                [
                    sys.executable,
                    "extract_human_interpro.py",
                    "--source",
                    str(source),
                    "--gaf",
                    str(T0_GAF),
                    "--gaf",
                    str(T1_GAF),
                    "--evidence-filter",
                    EVIDENCE_FILTER,
                    "--output",
                    str(subset),
                ],
            )
        )
    for rung in RUNGS:
        command = rung_command(
            manifests / f"{rung}.json", run_dir / rung, subset, fdr_threshold
        )
        # A new subset makes every finished rung stale; so does a finished rung
        # whose recorded command or supra-domain settings are not this one's.
        if extracting or not completed(run_dir / rung, command):
            steps.append((rung, command))
    steps.append(
        (
            "eval",
            [
                sys.executable,
                "validation/ablation.py",
                "--t0-gaf",
                str(T0_GAF),
                "--t1-gaf",
                str(T1_GAF),
                "--run-dir",
                str(run_dir),
                "--interpro",
                str(subset),
                "--cohort-interpro",
                str(COHORT),
                "--output-dir",
                str(eval_dir),
                "--domain-key",
                domain_key,
                *extra_eval_args,
            ],
        )
    )
    return steps


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Rerun the ipr_manual ablation cell on InterPro 85.0 (t0) "
        "domain architectures (VALIDATION_PLAN §4)."
    )
    parser.add_argument("--source", type=Path, default=ARCHIVE)
    parser.add_argument(
        "--subset",
        type=Path,
        default=Path("data/interim/protein2ipr_human_t0_ipr85.dat.gz"),
    )
    parser.add_argument(
        "--run-dir",
        type=Path,
        help=f"where the rungs are trained (default: {RUN_DIR}, or with "
        f"--fdr-threshold X {RUN_DIR}_fdr<X>)",
    )
    parser.add_argument(
        "--eval-dir",
        type=Path,
        help=f"where the evaluation is written (default: {EVAL_DIR}, or with "
        f"--fdr-threshold X {EVAL_DIR}_fdr<X>)",
    )
    parser.add_argument(
        "--fdr-threshold",
        type=fdr_threshold_arg,
        help="train every rung at this FDR threshold instead of the one its "
        "manifest records (0.01 in the committed cells), e.g. 1e-3 for the "
        "sensitivity check; the default directories are then named for it",
    )
    parser.add_argument(
        "--manifests",
        type=Path,
        default=MANIFESTS,
        help="directory of committed rung manifests whose commands are replayed",
    )
    parser.add_argument("--domain-key", default="interpro")
    parser.add_argument(
        "--eval-arg",
        action="append",
        default=[],
        help="extra argument appended to the validation/ablation.py command "
        "(repeatable; e.g. --eval-arg=--interpro2go-t0 --eval-arg=PATH)",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="print the commands and exit"
    )
    args = parser.parse_args(argv)

    for arg in args.eval_arg:
        flag = arg.partition("=")[0]
        # Any prefix argparse would resolve to one of the owned options.
        if len(flag) > 2 and any(owned.startswith(flag) for owned in OWNED_EVAL_FLAGS):
            parser.error(
                f"--eval-arg may not set {flag}: use this script's --run-dir "
                "and --eval-dir"
            )

    run_dir = args.run_dir or threshold_dir(RUN_DIR, args.fdr_threshold)
    eval_dir = args.eval_dir or threshold_dir(EVAL_DIR, args.fdr_threshold)
    conflicts = threshold_conflicts(
        run_dir, eval_dir, args.manifests, args.fdr_threshold
    )
    if conflicts:
        for problem in conflicts:
            print(problem, file=sys.stderr)
        print(
            "Refusing to replace a cell made at another FDR threshold: "
            "choose another --run-dir/--eval-dir.",
            file=sys.stderr,
        )
        return 2
    conflicts = supra_rule_conflicts(
        run_dir, eval_dir, args.subset, args.manifests, args.fdr_threshold
    )
    if conflicts:
        for problem in conflicts:
            print(problem, file=sys.stderr)
        print(
            "Refusing to replace a cell made under other supra-domain settings: "
            "choose another --eval-dir (and --run-dir).",
            file=sys.stderr,
        )
        return 2

    steps = build_steps(
        args.source,
        args.subset,
        run_dir,
        eval_dir,
        args.manifests,
        args.domain_key,
        tuple(args.eval_arg),
        args.fdr_threshold,
    )
    # A rung that has a finished run in --run-dir and is trained again anyway:
    # said with the reason, so an old run is seen to be replaced, not reused.
    stale = {
        name: reasons
        for name, cmd in steps
        if name in RUNGS and (reasons := stale_reasons(run_dir / name, cmd))
    }
    if args.dry_run:
        for name, cmd in steps:
            note = f" — stale: {'; '.join(stale[name])}" if name in stale else ""
            print(f"# {name}{note}\n{' '.join(cmd)}")
        return 0

    run_dir.mkdir(parents=True, exist_ok=True)
    for name, cmd in steps:
        log = run_dir / f"{name}.log"
        if name in stale:
            print(f"[{name}] finished run is stale: {'; '.join(stale[name])}")
        print(f"[{name}] {' '.join(cmd)}  > {log}", flush=True)
        with open(log, "w") as handle:
            result = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            print(f"[{name}] FAILED rc={result.returncode} — see {log}", flush=True)
            return 1

    manifests = eval_dir / "manifests"
    manifests.mkdir(parents=True, exist_ok=True)
    for rung in RUNGS:
        shutil.copy(run_dir / rung / "run_manifest_go.json", manifests / f"{rung}.json")
    sidecar = marker_path(args.subset)
    shutil.copy(sidecar, manifests / sidecar.name)
    print(f"Done. Evaluation tables and rung manifests in {eval_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
