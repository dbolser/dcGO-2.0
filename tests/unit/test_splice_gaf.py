"""scripts/splice_gaf.py: one species' rows of a multi-species GAF replaced."""

import gzip
import importlib.util
import json
import sys
from pathlib import Path

import pytest

from src.goa_parser import gaf_date_generated, parse_goa

pytestmark = pytest.mark.unit

_ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "splice_gaf", _ROOT / "scripts" / "splice_gaf.py"
)
splice = importlib.util.module_from_spec(_spec)
sys.modules["splice_gaf"] = splice
_spec.loader.exec_module(splice)


def _row(acc, term, evidence, taxon, aspect="F", db="UniProtKB"):
    cols = [db, acc, acc, "enables", term, "PMID:1", evidence, "", aspect]
    cols += ["", "", "protein", taxon, "20210101", "X", "", ""]
    return "\t".join(cols) + "\n"


def _gaf(path, date, rows):
    with gzip.open(path, "wt") as handle:
        handle.write(f"!gaf-version: 2.2\n!date-generated: {date}\n")
        handle.writelines(rows)
    return path


@pytest.fixture
def files(tmp_path):
    base = _gaf(
        tmp_path / "all.gaf.gz",
        "2021-04-08 16:12",
        [
            _row("Q_MOUSE", "GO:0000001", "IDA", "taxon:10090"),
            # Human rows of the base: gone, whatever the replacement says.
            _row("P_HUMAN", "GO:0005515", "IPI", "taxon:9606"),
            _row("P_TREMBL", "GO:0000002", "IBA", "taxon:9606|taxon:10090"),
            # A human accession under another first taxon: gone too.
            _row("P_HUMAN", "GO:0000003", "IDA", "taxon:10090"),
        ],
    )
    replacement = _gaf(
        tmp_path / "human.gaf.gz",
        "2021-04-21 13:14",
        [
            _row("P_HUMAN", "GO:0000004", "IDA", "taxon:9606"),
            _row("P_HUMAN", "GO:0000005", "IEA", "taxon:9606"),
            _row("P_ND", "GO:0003674", "ND", "taxon:9606"),
            _row("CPX-1", "GO:0000006", "IDA", "taxon:9606", db="ComplexPortal"),
            _row("P_HTP", "GO:0000007", "HDA", "taxon:9606"),
        ],
    )
    return base, replacement, tmp_path / "out.gaf.gz"


def test_the_species_part_is_the_replacements(files):
    base, replacement, out = files
    record = splice.splice_gaf(base, replacement, out)

    spliced = parse_goa(out, evidence_filter="all")
    assert spliced == {
        "Q_MOUSE": {"GO:0000001"},
        "P_HUMAN": {"GO:0000004"},
        # High-throughput rows stay: the training filter decides them.
        "P_HTP": {"GO:0000007"},
    }
    assert (record.base_rows_kept, record.base_rows_dropped) == (1, 3)
    assert (record.replacement_rows_kept, record.replacement_rows_dropped) == (2, 3)


def test_the_header_dates_the_file_by_its_latest_source(files):
    base, replacement, out = files
    splice.splice_gaf(base, replacement, out)
    assert gaf_date_generated(out) == "2021-04-21 13:14"
    sidecar = json.loads(splice.sidecar_path(out).read_text())
    assert sidecar["base_date_generated"] == "2021-04-08 16:12"
    assert sidecar["replacement_sha256"] == splice.sha256_file(replacement)
    assert splice.read_sidecar(out) == sidecar
    assert not list(out.parent.glob("*.partial*"))


def test_every_replacement_row_can_be_kept(files):
    base, replacement, out = files
    record = splice.splice_gaf(base, replacement, out, drop_evidence=frozenset())
    # ComplexPortal is still not UniProtKB.
    assert record.replacement_rows_kept == 4


def test_differing_gaf_versions_are_refused(files, tmp_path):
    base, _, out = files
    other = tmp_path / "v21.gaf"
    other.write_text("!gaf-version: 2.1\n")
    with pytest.raises(ValueError, match="GAF versions differ"):
        splice.splice_gaf(base, other, out)
