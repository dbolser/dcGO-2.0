"""Replace one species' rows of a multi-species GAF with that species' own GAF.

The all-species t0 cell (``scripts/run_t0_interpro_ablation.py --species
allspecies``) must differ from the human cell in one thing only: proteins of
other species are added to the training universe. GOA UniProt release 203
(2021-04-08) also carries its own human rows, and they are not the human t0
GAF's (``goa_human`` release 205, 2021-04-21): more proteins (26,455 against
18,629) and IntAct IPI rows that ``goa_human`` leaves out, some of them on
proteins the human cell holds out as having no knowledge. This writes the
training GAF the cell needs:

* every row of ``--base`` except those of ``--taxon`` (first taxon of column
  13) and those on an accession ``--replacement`` annotates;
* then every ``--replacement`` row that the base file's own selection keeps:
  database ``UniProtKB``, evidence neither IEA nor ND (the base was made that
  way; ``--keep-evidence-all`` writes them all).

So the species' part of the result is exactly what its own GAF says, and no
protein that GAF leaves unannotated in an aspect gains a label from the base.
The header records both sources with SHA-256 and ``date-generated``; its own
``!date-generated:`` is the later of the two, the date by which every row in
the file existed. A JSON sidecar (``<output>.provenance.json``) records the
same with row counts, and is what the runbook reads to reuse the file.

    uv run python scripts/splice_gaf.py \\
        --base data/raw/goa_annotations/goa_allspecies_manual_2021.gaf.gz \\
        --replacement data/raw/goa_archive/goa_human.gaf.205.gz \\
        --output data/interim/goa_allspecies_203_human205.gaf.gz
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

from src.goa_parser import gaf_date_generated  # noqa: E402
from src.run_manifest import sha256_file  # noqa: E402

HUMAN_TAXON = "taxon:9606"
#: What the base all-species file was cut to, and the replacement rows with it.
BASE_DATABASE = "UniProtKB"
BASE_DROPPED_EVIDENCE = frozenset({"IEA", "ND"})


@dataclass(frozen=True)
class SpliceRecord:
    """What :func:`splice_gaf` read and wrote (also the sidecar's content)."""

    base: str
    base_sha256: str
    base_date_generated: str | None
    replacement: str
    replacement_sha256: str
    replacement_date_generated: str | None
    taxon: str
    replacement_evidence_dropped: tuple[str, ...]
    date_generated: str | None
    base_rows_kept: int
    base_rows_dropped: int
    replacement_rows_kept: int
    replacement_rows_dropped: int
    replacement_accessions: int


def sidecar_path(output: Path) -> Path:
    return output.with_name(output.name + ".provenance.json")


def read_sidecar(output: Path) -> dict | None:
    """The sidecar of a spliced GAF, or ``None`` if there is none."""
    path = sidecar_path(output)
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except ValueError:
        return None


def _open(path: Path, mode: str = "rt"):
    return (
        gzip.open(path, mode, encoding="utf-8")
        if path.suffix == ".gz"
        else open(path, mode, encoding="utf-8")
    )


def _gaf_version(path: Path) -> str | None:
    with _open(path) as handle:
        for line in handle:
            if not line.startswith("!"):
                break
            key, _, value = line[1:].partition(":")
            if key.strip() == "gaf-version":
                return value.strip()
    return None


def first_taxon(row: list[str]) -> str:
    """Column 13's first taxon (the annotated protein's; a second is a partner)."""
    return row[12].split("|")[0] if len(row) > 12 else ""


def splice_gaf(
    base: Path,
    replacement: Path,
    output: Path,
    taxon: str = HUMAN_TAXON,
    drop_evidence: frozenset[str] = BASE_DROPPED_EVIDENCE,
) -> SpliceRecord:
    """Write ``base`` with ``taxon``'s rows replaced by ``replacement``'s.

    See the module docstring for the rule. Written to a temporary file and
    renamed, so an interrupted run leaves no partial ``output``.
    """
    base, replacement, output = Path(base), Path(replacement), Path(output)
    versions = {_gaf_version(base), _gaf_version(replacement)}
    if len(versions) != 1:
        raise ValueError(f"GAF versions differ: {sorted(map(str, versions))}")
    (version,) = versions

    kept_replacement: list[str] = []
    accessions: set[str] = set()
    replacement_dropped = 0
    with _open(replacement) as handle:
        for line in handle:
            if line.startswith("!") or not line.strip():
                continue
            row = line.rstrip("\n").split("\t")
            if row[0] != BASE_DATABASE or row[6] in drop_evidence:
                replacement_dropped += 1
                continue
            kept_replacement.append(line if line.endswith("\n") else line + "\n")
            accessions.add(row[1])

    dates = {
        "base": gaf_date_generated(base),
        "replacement": gaf_date_generated(replacement),
    }
    known = [d for d in dates.values() if d]
    date_generated = max(known) if known else None
    record = dict(
        base=str(base),
        base_sha256=sha256_file(base),
        base_date_generated=dates["base"],
        replacement=str(replacement),
        replacement_sha256=sha256_file(replacement),
        replacement_date_generated=dates["replacement"],
        taxon=taxon,
        replacement_evidence_dropped=tuple(sorted(drop_evidence)),
        date_generated=date_generated,
    )

    output.parent.mkdir(parents=True, exist_ok=True)
    # Keeps the output's suffix, so it is compressed as the output is named.
    partial = output.with_name(f"{output.stem}.partial{output.suffix}")
    base_kept = base_dropped = 0
    with _open(partial, "wt") as out:
        out.write(f"!gaf-version: {version}\n")
        if date_generated:
            out.write(f"!date-generated: {date_generated}\n")
        out.write("!generated-by: scripts/splice_gaf.py\n")
        out.write(
            f"!spliced: {base} (sha256 {record['base_sha256']}, "
            f"date-generated {dates['base']}) without its {taxon} rows and "
            "the accessions below\n"
        )
        out.write(
            f"!spliced: {replacement} (sha256 {record['replacement_sha256']}, "
            f"date-generated {dates['replacement']}), {BASE_DATABASE} rows, "
            f"evidence not {', '.join(sorted(drop_evidence)) or '-'}\n"
        )
        with _open(base) as handle:
            for line in handle:
                if line.startswith("!") or not line.strip():
                    continue
                row = line.rstrip("\n").split("\t")
                if first_taxon(row) == taxon or row[1] in accessions:
                    base_dropped += 1
                    continue
                out.write(line if line.endswith("\n") else line + "\n")
                base_kept += 1
        out.writelines(kept_replacement)
    os.replace(partial, output)

    result = SpliceRecord(
        **record,
        base_rows_kept=base_kept,
        base_rows_dropped=base_dropped,
        replacement_rows_kept=len(kept_replacement),
        replacement_rows_dropped=replacement_dropped,
        replacement_accessions=len(accessions),
    )
    sidecar_path(output).write_text(
        json.dumps(asdict(result), indent=2) + "\n", encoding="utf-8"
    )
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--replacement", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--taxon", default=HUMAN_TAXON)
    parser.add_argument(
        "--keep-evidence-all",
        action="store_true",
        help="write every replacement row, IEA and ND included",
    )
    args = parser.parse_args(argv)
    for path in (args.base, args.replacement):
        if not path.exists():
            print(f"Missing input: {path}", file=sys.stderr)
            return 1
    result = splice_gaf(
        args.base,
        args.replacement,
        args.output,
        taxon=args.taxon,
        drop_evidence=frozenset() if args.keep_evidence_all else BASE_DROPPED_EVIDENCE,
    )
    print(json.dumps(asdict(result), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
