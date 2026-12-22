"""Run the production matrix: every registry ontology, single + supra domains.

The deliverable driver for the 2026-08 expansion (see data/ACQUISITION_MATRIX.md
and the project mandate): one run per ontology layer in each applicable
configuration, sequentially, with manifests, restartable.

Cells per layer. A cell's name ends in a suffix that states the
``run_dcgo_human.py`` configuration it runs. The hierarchical cells' suffix is
computed from their flags, and ``--extra-arg`` may not turn a hierarchy stage
on, so a name cannot disagree with what the cell ran:

* ``baseline`` — the ``overall-test`` configuration (the run with no hierarchy
  flags: the overall Fisher test alone), every layer. For flat
  cross-reference vocabularies this is the only possible configuration. The
  suffix is the matrix's historical name for it and is kept because the
  on-disk cell directories use it; it has nothing to do with the CAFA naive
  baseline of the validation documents.
* ``paperparity`` — the ``paper-model`` configuration, hierarchical layers
  only: input True-Path propagation, relative inference combined before BH,
  True-Path propagation of the results. The matrix adds the ``--min-ic 1``
  reporting floor (the recommended production floor; kills the DAG roots and
  the near-universal band, VALIDATION_PLAN item 2), which is not part of the
  configuration name.
* ``custom`` — only when ``--paperparity-flags`` replaces the hierarchical
  flags with a mix that is not all three stages: such cells are named
  ``<layer>_custom``, so nothing called ``paperparity`` is ever anything but
  the paper model.

Training species. GO trains on every species GOA annotates
(``--species allspecies``; owner's decision D9 of 2026-12-22, evidence in
MULTISPECIES_BACKGROUND.md and VALIDATION_PLAN.md §5), so its cells are
``go_allspecies_*``. GO additionally runs on human proteins only
(``go_human_*``, the GO default before D9) and in ``--evidence-filter
experimental`` mode on all species (GAF evidence codes; the direct-vs-IEA
contrast from the mandate). Model organism layers run under their own
``--species`` — the dcGO trick: the association is learned on that organism's
proteins, domains are species-agnostic. Every other layer trains on human
proteins (``run_dcgo_human.py``'s default ``--species``). A layer's species is
in its cell name unless it is human.

Restartable: a run whose output directory already contains a ``completed`` run
manifest is skipped, so a crashed or interrupted matrix resumes where it
stopped (manifests left ``running`` or failed are re-run). Per-run
failures are recorded and do not stop the matrix. A cell on disk is skipped
only if it is the cell this matrix would run: the same command, and the same
supra-domain settings (``--supra-mode``, ``--supra-source``,
``--supra-duplicates``) as that command has today. Their defaults have
changed without the command changing — by default combinations now come from
Pfam-matched InterPro entries only, and one carried by exactly the proteins
of one of its parts is not tested — so a cell made before is reported STALE,
neither reused nor overwritten.
"""

from __future__ import annotations

import argparse
import subprocess
import json
import sys
import time
from collections.abc import Sequence
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.ontology_registry import ONTOLOGIES  # noqa: E402
from src.run_manifest import manifest_filename  # noqa: E402
from src.runner import (  # noqa: E402
    CUSTOM,
    OVERALL_TEST,
    PAPER_MODEL,
    PAPER_MODEL_FLAGS,
    parse_run_request,
    reuse_problems,
)

#: Layers trained on proteins other than human ones: GO on every species GOA
#: annotates (D9, 2026-12-22), the model-organism layers on their organism's.
SPECIES_FOR_ONTOLOGY = {
    "go": "allspecies",
    "mp": "mouse",
    "wbphenotype": "worm",
    "wbbt": "worm",
    "zfa": "zebrafish",
    "fbcv": "fly",
    "fbbt": "fly",
}

#: Registry keys that are not standalone production layers.
EXCLUDED = {
    "xref",  # generic escape hatch; needs --xref-db, not a curated layer
}

#: The hierarchical cell's flags: the three paper-model stages, spelled out,
#: plus the production IC floor. Spelled out rather than ``--paper-model``
#: because a finished cell is reused only if its recorded command is the one
#: being run (``reuse_problems``), and the cells on disk recorded these.
PAPER_PARITY_FLAGS = (*PAPER_MODEL_FLAGS, "--min-ic", "1")

#: Cell-name suffix for each ``run_dcgo_human.py`` configuration name.
CELL_SUFFIX = {
    OVERALL_TEST: "baseline",
    PAPER_MODEL: "paperparity",
    CUSTOM: "custom",
}


def hierarchical_suffix(flags: Sequence[str]) -> str:
    """Cell-name suffix for hierarchical cells run with *flags*.

    The flags go through ``run_dcgo_human.py``'s own parser, so the suffix is
    what that run will call itself (and an unparseable flag list exits here,
    before any cell runs). Flags that turn no hierarchy stage on are refused:
    that cell would be a second copy of the layer's ``baseline`` cell.
    """
    suffix = CELL_SUFFIX[parse_run_request(list(flags)).configuration]
    if suffix == CELL_SUFFIX[OVERALL_TEST]:
        raise ValueError(
            f"hierarchical flags {' '.join(flags)!r} turn on no hierarchy "
            f"stage: that is the {OVERALL_TEST} configuration, which every "
            "layer already runs as its baseline cell"
        )
    return suffix


def build_matrix(
    hierarchical_flags: Sequence[str] = PAPER_PARITY_FLAGS,
) -> list[tuple[str, list[str]]]:
    """(run_name, extra CLI args) for every cell of the matrix.

    *hierarchical_flags* are the flags of each hierarchical layer's second
    cell; its name suffix follows from them (:func:`hierarchical_suffix`).
    """
    hierarchical_flags = list(hierarchical_flags)
    hierarchical = hierarchical_suffix(hierarchical_flags)
    cells: list[tuple[str, list[str]]] = []
    for key, entry in sorted(ONTOLOGIES.items()):
        if key in EXCLUDED:
            continue
        species = SPECIES_FOR_ONTOLOGY.get(key)
        base = ["--ontology", key]
        name = key
        if species is not None:
            base += ["--species", species]
            name = f"{key}_{species}"
        cells.append((f"{name}_baseline", list(base)))
        if entry.supports_true_path:
            cells.append((f"{name}_{hierarchical}", base + hierarchical_flags))

    # GO extras, in both configurations: human proteins only (the GO default
    # before D9), and the experimental-evidence (direct, non-IEA) contrast on
    # GO's own training universe.
    go = ["--ontology", "go"]
    go_species = SPECIES_FOR_ONTOLOGY["go"]
    extras = {
        "go_human": go + ["--species", "human"],
        f"go_{go_species}_experimental": go
        + ["--species", go_species, "--evidence-filter", "experimental"],
    }
    for name, base in extras.items():
        cells.append((f"{name}_baseline", base))
        cells.append((f"{name}_{hierarchical}", base + hierarchical_flags))
    return cells


def cell_names() -> set[str]:
    """Every name a matrix cell can have, whatever ``--paperparity-flags``.

    The default matrix's names, plus each hierarchical cell's ``custom``
    variant. A directory under a production root with any other name is not
    a cell of this matrix: left behind by an earlier matrix whose cells were
    named otherwise (before D9 ``go_baseline`` was GO trained on human
    proteins), it must not be released as one.
    """
    paper, custom = CELL_SUFFIX[PAPER_MODEL], CELL_SUFFIX[CUSTOM]
    names = set()
    for name, _ in build_matrix():
        names.add(name)
        if name.endswith(f"_{paper}"):
            names.add(name.removesuffix(paper) + custom)
    return names


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, default=Path("results/production"))
    parser.add_argument("--num-cores", type=int, default=8)
    parser.add_argument(
        "--only", nargs="*", default=None, help="run only these cell names"
    )
    parser.add_argument("--list", action="store_true", help="print the matrix and exit")
    parser.add_argument(
        "--domain-key",
        default="interpro",
        help="passed to every cell (interpro | ssf | pfam); use a separate "
        "--output-root per key",
    )
    parser.add_argument(
        "--extra-arg",
        action="append",
        default=[],
        help="extra run_dcgo_human.py argument appended to every cell "
        "(repeatable; e.g. --extra-arg=--fdr-threshold --extra-arg=0.001). "
        "It may not turn a hierarchy stage on: a cell's name states its "
        "configuration, so the stages belong to the cell's own flags",
    )
    parser.add_argument(
        "--paperparity-flags",
        default=None,
        help="replace the hierarchical cells' flags (one string, split on "
        "whitespace), e.g. '--propagate-annotations --enable-true-path "
        "--min-ic 1' when the ablation picks a rung without relative "
        "inference. The cells keep the name <layer>_paperparity only if the "
        "flags are still the paper-model configuration (all three hierarchy "
        "stages); any other mix names them <layer>_custom",
    )
    parser.add_argument(
        "--configs",
        nargs="*",
        choices=list(CELL_SUFFIX.values()),
        default=None,
        help="run only cells with these name suffixes: baseline (the "
        "overall-test configuration), paperparity (paper-model) or custom "
        "(see --paperparity-flags)",
    )
    args = parser.parse_args(argv)

    if parse_run_request(args.extra_arg).configuration != OVERALL_TEST:
        parser.error(
            "--extra-arg may not turn a hierarchy stage on: every cell would "
            "run another configuration than its name states. Use "
            "--paperparity-flags to change the hierarchical cells"
        )
    hierarchical_flags = (
        PAPER_PARITY_FLAGS
        if args.paperparity_flags is None
        else args.paperparity_flags.split()
    )
    try:
        cells = build_matrix(hierarchical_flags)
    except ValueError as exc:
        parser.error(f"--paperparity-flags: {exc}")
    if args.only:
        wanted = set(args.only)
        unknown = wanted - {name for name, _ in cells}
        if unknown:
            parser.error(f"unknown cell names: {sorted(unknown)}")
        cells = [(name, extra) for name, extra in cells if name in wanted]
    if args.configs:
        cells = [
            (name, extra)
            for name, extra in cells
            if name.rsplit("_", 1)[-1] in set(args.configs)
        ]
    if args.list:
        for name, extra in cells:
            print(f"{name}\t{' '.join(extra)}")
        return 0

    args.output_root.mkdir(parents=True, exist_ok=True)
    failures: list[str] = []
    skipped = 0
    for i, (name, extra) in enumerate(cells, 1):
        out_dir = args.output_root / name
        ontology = extra[extra.index("--ontology") + 1]
        cmd = [
            sys.executable,
            "run_dcgo_human.py",
            *extra,
            "--num-cores",
            str(args.num_cores),
            "--output-dir",
            str(out_dir),
            "--domain-key",
            args.domain_key,
            *args.extra_arg,
        ]
        manifest = out_dir / manifest_filename(ontology)
        status = (
            json.loads(manifest.read_text(encoding="utf-8")).get("status")
            if manifest.exists()
            else None
        )
        if manifest.exists() and status != "completed":
            # A run writes its manifest as "running" before the expensive
            # stages and finalises it at the end: this one was interrupted, so
            # its outputs are partial and nothing in it is worth keeping.
            print(
                f"[{i}/{len(cells)}] {name}: manifest says {status!r} "
                "(interrupted), running again",
                flush=True,
            )
        elif manifest.exists():
            problems = reuse_problems(manifest, cmd)
            if not problems:
                print(f"[{i}/{len(cells)}] {name}: manifest exists, skipping")
                skipped += 1
            else:
                # Neither reuse nor overwrite a cell made with other flags or
                # under other supra-domain settings.
                failures.append(name)
                print(
                    f"[{i}/{len(cells)}] {name}: STALE — {manifest}: "
                    f"{'; '.join(problems)}. Remove the cell or use another "
                    "--output-root",
                    flush=True,
                )
            continue
        log_path = args.output_root / f"{name}.log"
        print(f"[{i}/{len(cells)}] {name}: running", flush=True)
        start = time.time()
        with open(log_path, "w") as log:
            result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        wall = time.time() - start
        if result.returncode != 0:
            failures.append(name)
            print(
                f"[{i}/{len(cells)}] {name}: FAILED rc={result.returncode} "
                f"({wall:.0f}s) — see {log_path}",
                flush=True,
            )
        else:
            print(f"[{i}/{len(cells)}] {name}: done ({wall:.0f}s)", flush=True)

    print(
        f"\nMatrix complete: {len(cells) - len(failures) - skipped} ran, "
        f"{skipped} skipped (already done), {len(failures)} failed"
    )
    if failures:
        print("Failed cells: " + ", ".join(failures))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
