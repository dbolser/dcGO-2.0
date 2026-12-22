"""Rerun the §4 ``ipr_manual`` ablation cell on InterPro 85.0 (t0) architectures.

TODO.md P0 "Remove temporal look-ahead from domain architectures": the committed
cell trains on GOA release 205 (2021-04-21) but reads the 2026-07 protein2ipr,
both in training and in the evaluator's transfer step. InterPro 85.0
(2021-04-08) is the last release before the t0 GAF. Three steps, each printed
before it runs and logged to ``<run-dir>/<step>.log`` (a training rung) or
``<run-dir>/<step>_<eval-dir name>.log`` (the other steps, so rescoring a run
directory into a new cell keeps the earlier cell's logs; :func:`step_log`):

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

``--species allspecies`` (decision D6 of 2026-12-21) widens the *training*
universe to every species and changes nothing else. The training GAF is GOA
UniProt release 203 (2021-04-08; IEA and ND already removed, the rung's own
``--evidence-filter`` is applied on top) with its human rows replaced by the
human t0 GAF's (``scripts/splice_gaf.py``, step ``splice``): release 203's
own human rows are a different set (26,455 proteins against 18,629, IntAct
IPI rows besides) and annotated 76 held-out proteins in their held-out
aspect. Every rung is trained on that GAF and on the InterPro 85.0
architectures of the proteins it annotates (``--training-subset``, cut from
the same archive). The evaluation is the human cells' own: the same t0 and t1
GAFs, cohort, transfer subset (``--subset``: human t0 architectures of every
cohort protein), InterPro2GO endpoint and resampling. The evaluator is told
the training files apart (``--training-interpro``, ``--training-gaf``) and
checks the run manifests against them, the training GAF's date against the
t0 GAF's, the two subsets' archive against each other, and the training GAF
for labels on held-out proteins in their held-out aspect; it refuses on any.
The splice record and both subsets' provenance sidecars are copied beside the
rung manifests, and every rung manifest records ``species``.

A cell that differs from the committed human cell in training only (another
species or evidence filter) is evaluated with ``--match-cell`` set to the
human cell at the same FDR threshold (``--match-cell`` here overrides it):
the evaluator refuses unless every evaluation input that cell recorded (t0
and t1 GAFs, transfer and cohort protein2ipr; GO and InterPro2GO where
recorded) has the same SHA-256, and takes that cell's fixed budget for
``precision_at_budget`` (3937 for v3 and v4) instead of its own smallest
rung's.

The evaluation directories default to ``ipr_manual_t0interpro_v4[...]``
while the run directories stay ``ipr_manual_v3[...]``: v4 is the v3 rungs
rescored with ``precision_at_budget`` ranked by q, then h-score, on direct
rows only (``validation/temporal_domain_centric.py``, ``RANKING``). Finished
rungs are reused, so rescoring a cell is the evaluation step alone; a
directory holding a cell ranked another way (every v3 cell) is refused.

``--evidence-filter NAME`` trains every rung under that preset instead of the
one its manifest records (``manual``), e.g. ``manual_htp`` (decision D7:
``manual`` plus the high-throughput codes HTP, HDA, HMP, HGI and HEP). The
evaluator takes the same filter, since the no-knowledge cohort and IC are
built from what training saw; the cohort is therefore the proteins with no
annotation under that filter, and is not quite the ``manual`` cells' cohort.

Default directories are named for every setting that is not the committed
cell's: ``<default>[_<species>][_<evidence filter>][_fdr<X>]``. A directory
that already holds a rung trained on another species or under another
evidence filter is refused, as one at another FDR threshold is.

Dry run of the whole chain without the archive: pass the current subset as
``--source`` (with scratch ``--subset``/``--run-dir``/``--eval-dir``). A wider
selection filtered out of a file that holds only selected proteins is that
file again, so it must reproduce the committed ``ipr_manual`` numbers exactly.

    uv run python scripts/run_t0_interpro_ablation.py
    uv run python scripts/run_t0_interpro_ablation.py --dry-run   # print only
    uv run python scripts/run_t0_interpro_ablation.py --fdr-threshold 1e-3
    uv run python scripts/run_t0_interpro_ablation.py --species allspecies
    uv run python scripts/run_t0_interpro_ablation.py --evidence-filter manual_htp
"""

from __future__ import annotations

import argparse
import csv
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
from src.goa_parser import EVIDENCE_FILTERS  # noqa: E402
from src.runner import parse_run_request, reuse_problems  # noqa: E402
from src.universe_provenance import marker_path, read_marker  # noqa: E402

sys.path.insert(0, str(REPO / "scripts"))
from splice_gaf import read_sidecar as read_splice_record  # noqa: E402
from splice_gaf import sidecar_path as splice_sidecar  # noqa: E402

from validation.temporal_domain_centric import RANKING  # noqa: E402

MANIFESTS = REPO / "validation" / "ablation_manifests"
ARCHIVE = Path("data/raw/interpro_archive/85.0/protein2ipr.dat.gz")
T0_GAF = Path("data/raw/goa_archive/goa_human.gaf.205.gz")
T1_GAF = Path("data/raw/goa_annotations/goa_human.gaf.gz")
#: Selects a subset: any protein a selecting GAF annotates, under any evidence.
EVIDENCE_FILTER = "all"
#: validation/ablation.py's --evidence-filter default.
EVAL_DEFAULT_EVIDENCE_FILTER = "manual"
#: The human subset: every protein the t0 or t1 GAF annotates. It is the
#: training subset of the human cells and the transfer subset of every cell.
SUBSET = Path("data/interim/protein2ipr_human_t0_ipr85.dat.gz")
HUMAN_SELECTION = (T0_GAF, T1_GAF)
#: GOA UniProt release 203 (date-generated 2021-04-08, before the human t0
#: GAF of 2021-04-21), UniProtKB rows with IEA and ND removed; the
#: high-throughput codes are still in it, so ``--evidence-filter`` decides
#: them as for human. Its own human rows are not the t0 GAF's (more proteins,
#: IntAct IPI rows), and some annotate proteins the benchmark holds out.
ALLSPECIES_BASE_GAF = Path("data/raw/goa_annotations/goa_allspecies_manual_2021.gaf.gz")
#: ``--species allspecies`` trains on ALLSPECIES_BASE_GAF with its human rows
#: replaced by the t0 GAF's (``scripts/splice_gaf.py``): the human part of
#: the training set is the human cell's, and the cell adds other species only.
ALLSPECIES_GAF = Path("data/interim/goa_allspecies_203_human205.gaf.gz")
#: InterPro 85.0 architectures of every protein ALLSPECIES_GAF annotates.
ALLSPECIES_SUBSET = Path(
    "data/interim/protein2ipr_allspecies_203_human205_ipr85.dat.gz"
)
#: ``--species`` -> the GAF every rung is trained on. Only the training side
#: changes with it; the evaluation is the human one throughout.
TRAINING_GAFS = {"human": T0_GAF, "allspecies": ALLSPECIES_GAF}
#: The species of the committed cells' recorded commands (which name none:
#: it is run_dcgo_human.py's default).
DEFAULT_SPECIES = "human"
#: The committed ipr_manual cell's protein2ipr, whose proteins are the cohort.
COHORT = Path("data/interim/protein2ipr_human.dat.gz")
#: Where the cell is trained and evaluated when no directory is given. The
#: rungs are "v3": trained under the supra-domain rule of 2026-11-30. The
#: committed cells ``ipr_manual_t0interpro`` and ``ipr_manual_t0interpro_v2``
#: were made under earlier rules and are never scored into
#: (:func:`supra_rule_conflicts`). The evaluation is "v4": the v3 rungs scored
#: with precision_at_budget ranked as ``temporal_domain_centric.RANKING``
#: says (2026-12-21). The v3 cells, ranked the old way, are never scored into
#: (:func:`ranking_conflicts`); finished v3 rungs are reused, not retrained.
RUN_DIR = Path("results/ablation-t0interpro/ipr_manual_v3")
EVAL_DIR = Path("validation/ablation_cells/ipr_manual_t0interpro_v4")
#: ``validation/ablation.py`` options this script sets itself. ``--eval-arg``
#: may not name them: the directory checks and the manifest copy below go by
#: this script's own ``--run-dir``/``--eval-dir``.
OWNED_EVAL_FLAGS = ("--run-dir", "--output-dir", "--match-cell")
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


def cell_dir(
    base: Path,
    species: str = DEFAULT_SPECIES,
    evidence_filter: str | None = None,
    fdr_threshold: float | None = None,
) -> Path:
    """``base`` named for every setting that is not the committed cell's.

    ``<base>[_<species>][_<evidence filter>][_fdr<X>]``: a species other than
    human, an evidence filter other than the recorded one (``None``: the
    recorded one), an FDR threshold. With none of them, ``base`` itself.
    """
    name = base.name
    if species != DEFAULT_SPECIES:
        name += f"_{species}"
    if evidence_filter is not None:
        name += f"_{evidence_filter}"
    return threshold_dir(base.with_name(name), fdr_threshold)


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
    species: str = DEFAULT_SPECIES,
    evidence_filter: str | None = None,
) -> list[str]:
    """The command a rung's manifest records, re-pointed at t0 inputs.

    Only the interpreter (``command[0]``), the ``--output-dir`` value and the
    two input flags change; every analysis flag is the recorded one — except
    the FDR threshold when ``fdr_threshold`` is given, and the evidence filter
    when ``evidence_filter`` is. A species other than human trains on that
    species' GAF (:data:`TRAINING_GAFS`) and says so with ``--species``, so
    the run manifest records it. Added flags come last before the inputs, so
    argparse keeps them over any recorded value.
    """
    args = json.loads(manifest.read_text(encoding="utf-8"))["command"][1:]
    args[args.index("--output-dir") + 1] = str(output_dir)
    args = with_fdr_threshold(args, fdr_threshold)
    if species != DEFAULT_SPECIES:
        args += ["--species", species]
    if evidence_filter is not None:
        args += ["--evidence-filter", evidence_filter]
    gaf = TRAINING_GAFS[species]
    return [sys.executable, *args, "--gaf", str(gaf), "--interpro", str(interpro)]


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


def recorded_parameter(manifest: Path, key: str) -> str | None:
    """A run manifest's ``parameters[key]`` (``None``: no manifest or field)."""
    if not manifest.exists():
        return None
    data = json.loads(manifest.read_text(encoding="utf-8"))
    value = (data.get("parameters") or {}).get(key)
    return None if value is None else str(value)


def universe_conflicts(
    run_dir: Path,
    eval_dir: Path,
    manifests: Path = MANIFESTS,
    species: str = DEFAULT_SPECIES,
    evidence_filter: str | None = None,
) -> list[str]:
    """Rungs already in ``run_dir``/``eval_dir`` trained on another universe.

    Each rung is trained on ``species`` under ``evidence_filter``, or with no
    filter given under the one its committed manifest records. A directory
    holding that rung trained on another species, or under another evidence
    filter, belongs to another cell, which this run would replace rung by
    rung; one line per such setting. Unrecorded settings are not checked.
    """
    problems = []
    for rung in RUNGS:
        want = {
            "species": species,
            "evidence_filter": evidence_filter
            or recorded_parameter(manifests / f"{rung}.json", "evidence_filter"),
        }
        for found in (
            run_dir / rung / manifest_filename("go"),
            eval_dir / "manifests" / f"{rung}.json",
        ):
            for key, value in want.items():
                have = recorded_parameter(found, key)
                if value is not None and have is not None and have != value:
                    problems.append(
                        f"{found} was trained with {key} {have}; this run {value}"
                    )
    return problems


def selection_hashes(
    gafs: tuple[Path, ...] = HUMAN_SELECTION,
) -> tuple[str, ...] | None:
    """SHA-256 of the selecting GAFs, or ``None`` if any is missing.

    The t1 GAF sits at a current-release path a new download overwrites, so
    a subset is reused only if the GAF *bytes* that selected it are unchanged.
    """
    if not all(gaf.exists() for gaf in gafs):
        return None
    return tuple(sha256_file(gaf) for gaf in gafs)


def splice_command(base: Path, replacement: Path, output: Path) -> list[str]:
    """Write ``output``: ``base`` with its human rows replaced by ``replacement``'s."""
    return [
        sys.executable,
        "scripts/splice_gaf.py",
        "--base",
        str(base),
        "--replacement",
        str(replacement),
        "--output",
        str(output),
    ]


def splice_is_current(output: Path, base: Path, replacement: Path) -> bool:
    """Whether ``output`` is the splice of these two GAFs' current bytes.

    Read off its sidecar: the same paths and SHA-256s. Otherwise it is
    spliced again, and the training subset it selects is cut again with it.
    """
    record = read_splice_record(output)
    return (
        output.exists()
        and record is not None
        and (record.get("base"), record.get("replacement"))
        == (str(base), str(replacement))
        and (record.get("base_sha256"), record.get("replacement_sha256"))
        == selection_hashes((base, replacement))
    )


def subset_is_current(subset: Path, source: Path, gafs: tuple[Path, ...]) -> bool:
    """Whether ``subset`` is the extraction of ``source`` selected by ``gafs``.

    Read off its provenance marker: the same archive, selecting GAFs (by path
    and SHA-256) and evidence filter. Otherwise it is cut again.
    """
    marker = read_marker(subset)
    return (
        subset.exists()
        and marker is not None
        and (marker.interpro_source, marker.selection_sources, marker.evidence_filter)
        == (str(source), tuple(str(gaf) for gaf in gafs), EVIDENCE_FILTER)
        and marker.selection_sha256 is not None
        and marker.selection_sha256 == selection_hashes(gafs)
    )


def extract_command(
    source: Path, gafs: tuple[Path, ...], subset: Path, species: str
) -> list[str]:
    """Cut ``subset`` out of ``source``: every protein any of ``gafs`` annotates."""
    selection = [arg for gaf in gafs for arg in ("--gaf", str(gaf))]
    species_args = [] if species == DEFAULT_SPECIES else ["--species", species]
    return [
        sys.executable,
        "extract_human_interpro.py",
        *species_args,
        "--source",
        str(source),
        *selection,
        "--evidence-filter",
        EVIDENCE_FILTER,
        "--output",
        str(subset),
    ]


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


def ranking_conflicts(eval_dir: Path) -> list[str]:
    """An evaluation in ``eval_dir`` whose precision_at_budget was ranked
    otherwise than :data:`RANKING` (one line, or none).

    The domain-centric table records the ranking on every row since
    2026-12-21; a table without the column was ranked by q and ids, with a
    propagated file's ancestor rows counted. Scoring into such a directory
    would replace a committed cell with one made by another rule.
    """
    table = eval_dir / "ablation_domain_centric.tsv"
    if not table.exists():
        return []
    with open(table, encoding="utf-8", newline="") as handle:
        found = {
            row.get("ranking") or "" for row in csv.DictReader(handle, delimiter="\t")
        }
    if found <= {RANKING}:
        return []
    shown = sorted(f or "q, then ids (before 2026-12-21)" for f in found)
    return [f"{table} ranks precision_at_budget by {'; '.join(shown)}"]


def step_log(run_dir: Path, eval_dir: Path, name: str) -> Path:
    """Where step ``name``'s output is logged.

    A training rung belongs to the run directory: ``<run-dir>/<rung>.log``.
    Every other step (archive check, extraction, evaluation) is named after
    the evaluation directory too, because one run directory can be scored
    into several cells: rescoring the v3 runs into a v4 cell must not replace
    the v3 cell's evaluation log.
    """
    if name in RUNGS:
        return run_dir / f"{name}.log"
    return run_dir / f"{name}_{eval_dir.name}.log"


def training_subset_for(
    species: str, subset: Path, training_subset: Path | None = None
) -> Path:
    """The protein2ipr the rungs are trained on: ``subset`` for human, else
    ``training_subset`` (default :data:`ALLSPECIES_SUBSET`)."""
    if species == DEFAULT_SPECIES:
        return subset
    return training_subset or ALLSPECIES_SUBSET


def build_steps(
    source: Path,
    subset: Path,
    run_dir: Path,
    eval_dir: Path,
    manifests: Path = MANIFESTS,
    domain_key: str = "interpro",
    extra_eval_args: tuple[str, ...] = (),
    fdr_threshold: float | None = None,
    species: str = DEFAULT_SPECIES,
    evidence_filter: str | None = None,
    training_subset: Path | None = None,
    match_cell: Path | None = None,
    eval_evidence_filter: str | None = None,
) -> list[tuple[str, list[str]]]:
    """(log name, command) for every step still to run, in order.

    ``manifests`` selects which committed cell's rung commands are replayed
    (the ``ipr_manual`` manifests by default; a ``--domain-key ssf`` cell's
    manifests already carry that flag). ``domain_key`` is passed to the
    evaluator so it reads the rung files the pipeline names after the key.
    ``fdr_threshold`` sets every rung's FDR threshold; the evaluator takes no
    threshold (it scores whatever rows the rungs wrote). ``evidence_filter``
    sets every rung's evidence filter and the evaluator's.
    ``eval_evidence_filter`` is the filter the rungs are actually trained
    under when ``evidence_filter`` is ``None`` (the one their manifests
    record); the evaluator must use it too, or it refuses the rungs.

    ``subset`` holds the human t0 architectures the evaluator transfers
    through. With ``species`` other than human the rungs are trained on
    ``training_subset`` instead (default :data:`ALLSPECIES_SUBSET`), cut from
    the same ``source`` and selected by that species' GAF; the evaluator then
    checks the rungs against the training files, and transfers and scores
    exactly as for a human cell.

    ``match_cell``, if given, is passed to the evaluator as ``--match-cell``:
    it refuses to score unless every evaluation input that cell recorded is
    unchanged, and takes that cell's fixed budget for ``precision_at_budget``.
    """
    steps = []
    if source == ARCHIVE:
        steps.append(
            (
                "verify",
                [sys.executable, "scripts/download_data.py", "--group", "interpro-85"],
            )
        )
    cutting = not subset_is_current(subset, source, HUMAN_SELECTION)
    if cutting:
        steps.append(
            ("extract", extract_command(source, HUMAN_SELECTION, subset, "human"))
        )
    training_subset = training_subset_for(species, subset, training_subset)
    if species == DEFAULT_SPECIES:
        retrain = cutting
    else:
        splicing = not splice_is_current(ALLSPECIES_GAF, ALLSPECIES_BASE_GAF, T0_GAF)
        if splicing:
            steps.append(
                ("splice", splice_command(ALLSPECIES_BASE_GAF, T0_GAF, ALLSPECIES_GAF))
            )
        selection = (TRAINING_GAFS[species],)
        # A new splice selects a new subset, whatever the old one's marker says.
        retrain = splicing or not subset_is_current(training_subset, source, selection)
        if retrain:
            steps.append(
                (
                    "extract_training",
                    extract_command(source, selection, training_subset, species),
                )
            )
    for rung in RUNGS:
        command = rung_command(
            manifests / f"{rung}.json",
            run_dir / rung,
            training_subset,
            fdr_threshold,
            species,
            evidence_filter,
        )
        # A new training subset makes every finished rung stale; so does a
        # finished rung whose recorded command or supra-domain settings are
        # not this one's.
        if retrain or not completed(run_dir / rung, command):
            steps.append((rung, command))
    training_args = []
    if training_subset != subset:
        training_args += ["--training-interpro", str(training_subset)]
    if TRAINING_GAFS[species] != T0_GAF:
        training_args += ["--training-gaf", str(TRAINING_GAFS[species])]
    # The evaluator's own default is manual; name the filter only otherwise,
    # so a cell trained under manual keeps the committed cell's commands.
    scored_under = evidence_filter or eval_evidence_filter
    evidence_args = (
        []
        if scored_under in (None, EVAL_DEFAULT_EVIDENCE_FILTER)
        else ["--evidence-filter", scored_under]
    )
    match_args = [] if match_cell is None else ["--match-cell", str(match_cell)]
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
                *training_args,
                "--cohort-interpro",
                str(COHORT),
                "--output-dir",
                str(eval_dir),
                "--domain-key",
                domain_key,
                *evidence_args,
                *match_args,
                *extra_eval_args,
            ],
        )
    )
    return steps


def default_match_cell(
    species: str,
    evidence_filter: str | None,
    fdr_threshold: float | None,
    manifests: Path = MANIFESTS,
) -> Path | None:
    """The cell a training-only variant is evaluated to match, or ``None``.

    A cell that differs from the committed human cell in its training universe
    alone (another species, another evidence filter) is scored exactly as the
    human cell at the same FDR threshold: same evaluation inputs, same fixed
    budget. Only for the committed ``ipr_manual`` manifests, whose human cell
    that is.
    """
    if manifests != MANIFESTS or (
        species == DEFAULT_SPECIES and evidence_filter is None
    ):
        return None
    return cell_dir(EVAL_DIR, fdr_threshold=fdr_threshold)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Rerun the ipr_manual ablation cell on InterPro 85.0 (t0) "
        "domain architectures (VALIDATION_PLAN §4)."
    )
    parser.add_argument("--source", type=Path, default=ARCHIVE)
    parser.add_argument(
        "--subset",
        type=Path,
        default=SUBSET,
        help="human t0 architectures, selected by the t0 and t1 GAFs: what "
        "the evaluator transfers predictions through, and what human rungs "
        f"are trained on (default: {SUBSET})",
    )
    parser.add_argument(
        "--species",
        choices=sorted(TRAINING_GAFS),
        default=DEFAULT_SPECIES,
        help="training universe (default: human). 'allspecies' trains every "
        f"rung on {ALLSPECIES_GAF} and --training-subset; the evaluation is "
        "the human cells' own",
    )
    parser.add_argument(
        "--training-subset",
        type=Path,
        help="with --species allspecies: InterPro 85.0 architectures of the "
        "proteins the all-species GAF annotates, cut from --source if not "
        f"current (default: {ALLSPECIES_SUBSET})",
    )
    parser.add_argument(
        "--evidence-filter",
        choices=EVIDENCE_FILTERS,
        help="train every rung, and evaluate, under this evidence filter "
        "instead of the one the manifests record (manual), e.g. manual_htp "
        "(manual plus the high-throughput codes HTP, HDA, HMP, HGI, HEP)",
    )
    parser.add_argument(
        "--run-dir",
        type=Path,
        help=f"where the rungs are trained (default: {RUN_DIR}, with "
        "_<species>, _<evidence filter> and _fdr<X> appended for each setting "
        "given that is not the committed cell's)",
    )
    parser.add_argument(
        "--eval-dir",
        type=Path,
        help=f"where the evaluation is written (default: {EVAL_DIR}, named "
        "like --run-dir)",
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
        "--match-cell",
        type=Path,
        help="scored cell the evaluation must match (validation/ablation.py "
        "--match-cell: same evaluation inputs, same fixed budget). Default: "
        "with another species or evidence filter and the committed manifests, "
        f"the human cell at the same FDR threshold ({EVAL_DIR}[_fdr<X>]); "
        "otherwise none",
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
                f"--eval-arg may not set {flag}: use this script's --run-dir, "
                "--eval-dir and --match-cell, which are checked before training"
            )

    if args.training_subset is not None and args.species == DEFAULT_SPECIES:
        parser.error(
            "--training-subset applies to --species allspecies only: human "
            "rungs are trained on --subset"
        )
    # The filter the manifests record is no change: no flag, no new directory.
    recorded = {
        recorded_parameter(args.manifests / f"{rung}.json", "evidence_filter")
        for rung in RUNGS
    }
    evidence_filter = (
        None if recorded == {args.evidence_filter} else args.evidence_filter
    )
    # What the rungs are trained under, whether or not it names a directory:
    # the evaluator has to score under the same filter.
    effective_filter = args.evidence_filter or (
        next(iter(recorded)) if len(recorded) == 1 else None
    )

    settings = (args.species, evidence_filter, args.fdr_threshold)
    run_dir = args.run_dir or cell_dir(RUN_DIR, *settings)
    eval_dir = args.eval_dir or cell_dir(EVAL_DIR, *settings)
    conflicts = universe_conflicts(
        run_dir, eval_dir, args.manifests, args.species, evidence_filter
    )
    if conflicts:
        for problem in conflicts:
            print(problem, file=sys.stderr)
        print(
            "Refusing to replace a cell trained on another species or under "
            "another evidence filter: choose another --run-dir/--eval-dir.",
            file=sys.stderr,
        )
        return 2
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

    conflicts = ranking_conflicts(eval_dir)
    if conflicts:
        for problem in conflicts:
            print(problem, file=sys.stderr)
        print(
            "Refusing to replace a cell scored under another ranking rule: "
            "choose another --eval-dir (the finished rungs in --run-dir are "
            "reused).",
            file=sys.stderr,
        )
        return 2

    match_cell = args.match_cell
    if match_cell is None:
        match_cell = default_match_cell(
            args.species, evidence_filter, args.fdr_threshold, args.manifests
        )
    # A cell scored under another ranking rule may hold another budget (the
    # old default budget counted a propagated file's ancestor rows): refused
    # here, before any rung is trained, as validation/ablation.py would.
    conflicts = [] if match_cell is None else ranking_conflicts(match_cell)
    if conflicts:
        for problem in conflicts:
            print(problem, file=sys.stderr)
        print(
            "Refusing to match a cell scored under another ranking rule: "
            "choose a --match-cell scored under this one.",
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
        args.species,
        evidence_filter,
        args.training_subset,
        match_cell,
        effective_filter,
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
        log = step_log(run_dir, eval_dir, name)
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
    # The subsets sit in gitignored data/interim; their sidecars (archive,
    # selecting GAFs, evidence filter) travel with the evaluation. A cell
    # trained on another universe keeps the training subset's beside the
    # transfer subset's.
    training_subset = training_subset_for(
        args.species, args.subset, args.training_subset
    )
    for subset in dict.fromkeys((args.subset, training_subset)):
        sidecar = marker_path(subset)
        shutil.copy(sidecar, manifests / sidecar.name)
    if args.species != DEFAULT_SPECIES:
        sidecar = splice_sidecar(TRAINING_GAFS[args.species])
        shutil.copy(sidecar, manifests / sidecar.name)
    print(f"Done. Evaluation tables and rung manifests in {eval_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
