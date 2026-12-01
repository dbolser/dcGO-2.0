"""End-to-end tests: run the CLI on fixtures and check the output is usable.

`ENGINEERING_SCIENTIFIC_REVIEW_TODOS.md` (P0) asks for "a small end-to-end test
that invokes the installed CLI on fixtures and verifies schema-valid output",
because "the unit and integration tests do not currently demonstrate that the
installed command works". CI already smoke-tests `dcgo --help` against a built
wheel, which proves the entry point resolves but nothing about the pipeline.

These tests drive the real command in a subprocess against a synthetic dataset
small enough to run in a second, and then assert on the output file rather than
on the exit code alone. The fixture is built so that the *correct* answer is
known in advance: `IPR_HIT` is carried by exactly the proteins annotated with
`GO:0000001` and by no others, so a working pipeline must report that pair,
must not report the deliberately uninformative `IPR_NOISE`, and must place the
true pair at the top of the ranking.

The dataset is laid out under a temporary working directory in the layout the
runner expects (`data/interim/protein2ipr_<species>.dat.gz` and
`data/raw/goa_annotations/goa_<species>.gaf.gz`), so this also pins those
conventions: if they change, this test fails rather than a user discovering it.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest
from scipy.stats import hypergeom

REPO_ROOT = Path(__file__).resolve().parents[2]

SPECIES = "fixture"

#: Columns `run_dcgo_human.py` writes for the significant-association table.
#: A consumer that reads this file by name depends on every one of them.
EXPECTED_COLUMNS = [
    "domain",
    "go_term",
    "p_value",
    "adj_p_value",
    "odds_ratio",
    "odds_ratio_ci_low",
    "odds_ratio_ci_high",
    "hyper_score",
    "domain_type",
    "constituent_domains",
    "n_observations",
    # The contingency cells, so any association can be recomputed from its row.
    "a",
    "b",
    "c",
    "d",
    # The term's information content over the run's analysable universe
    # (src/information_content.py); what the --min-ic reporting floor reads.
    "ic",
]

#: Carried by exactly the GO:0000001-annotated proteins — the pair that must be found.
IPR_HIT = "IPR000001"
#: Carried by exactly half of each group, so its rate matches the background.
IPR_NOISE = "IPR000002"
#: Carried by everyone. Its only job is to put every protein in the universe:
#: a protein with no domain at all is dropped by `restrict_to_universe`, and if
#: the dropped proteins are not label-balanced then `IPR_NOISE` stops being
#: uninformative *within the surviving universe* and is correctly reported.
IPR_UBIQUITOUS = "IPR000003"
TRUE_TERM = "GO:0000001"
OTHER_TERM = "GO:0000002"

N_POSITIVE = 60
N_NEGATIVE = 60


def _gaf_rows(n_positive: int, n_negative: int) -> list[str]:
    """GAF 2.2 rows: positives get GO:0000001, negatives get GO:0000002."""
    rows = ["!gaf-version: 2.2\n"]
    for index in range(n_positive + n_negative):
        accession = f"P{index:05d}"
        term = TRUE_TERM if index < n_positive else OTHER_TERM
        fields = [
            "UniProtKB",
            accession,
            accession,
            "",
            term,
            "PMID:1",
            "IDA",
            "",
            "F",
            "",
            "",
            "protein",
            "taxon:9606",
            "20200101",
            "UniProt",
            "",
            "",
        ]
        rows.append("\t".join(fields) + "\n")
    return rows


def _protein2ipr_rows(n_positive: int, n_negative: int) -> list[str]:
    """Domain rows, ordered along the sequence so supra-domains are well defined.

    `IPR_HIT` tracks the label exactly; `IPR_NOISE` sits on every other protein
    in *both* groups so its rate equals the background; `IPR_UBIQUITOUS` is on
    everything so no protein leaves the universe.
    """
    rows = []
    for index in range(n_positive + n_negative):
        accession = f"P{index:05d}"
        if index < n_positive:
            rows.append(f"{accession}\t{IPR_HIT}\tHit domain\tPF00001\t10\t120\n")
        if index % 2 == 0:
            rows.append(f"{accession}\t{IPR_NOISE}\tNoise domain\tPF00002\t200\t320\n")
        rows.append(f"{accession}\t{IPR_UBIQUITOUS}\tEverywhere\tPF00003\t400\t500\n")
    return rows


@pytest.fixture(scope="module")
def dataset(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A working directory laid out the way the runner expects to find inputs."""
    root = tmp_path_factory.mktemp("dcgo_e2e")
    (root / "data" / "interim").mkdir(parents=True)
    (root / "data" / "raw" / "goa_annotations").mkdir(parents=True)

    gaf = root / "data" / "raw" / "goa_annotations" / f"goa_{SPECIES}.gaf.gz"
    with gzip.open(gaf, "wt") as handle:
        handle.writelines(_gaf_rows(N_POSITIVE, N_NEGATIVE))

    ipr = root / "data" / "interim" / f"protein2ipr_{SPECIES}.dat.gz"
    with gzip.open(ipr, "wt") as handle:
        handle.writelines(_protein2ipr_rows(N_POSITIVE, N_NEGATIVE))

    return root


def _cli_command() -> list[str]:
    """Prefer the installed `dcgo` console script; fall back to the script path.

    The P0 item is specifically about the *installed* command, so when the
    project is installed (the normal `uv sync` case, and what CI builds a wheel
    for) this exercises the same entry point a user gets. The fallback keeps the
    test runnable from a bare checkout.
    """
    console_script = Path(sys.executable).parent / "dcgo"
    if console_script.exists():
        return [str(console_script)]
    return [sys.executable, str(REPO_ROOT / "run_dcgo_human.py")]


@pytest.fixture(scope="module")
def completed_run(dataset: Path) -> tuple[subprocess.CompletedProcess, Path]:
    """Run the CLI once for the whole module; the assertions all read its output."""
    output_dir = dataset / "results"
    result = subprocess.run(
        _cli_command()
        + [
            "--species",
            SPECIES,
            "--output-dir",
            str(output_dir),
            "--num-cores",
            "1",
        ],
        cwd=dataset,
        capture_output=True,
        text=True,
        timeout=300,
        env={"PYTHONPATH": str(REPO_ROOT), "PATH": "/usr/bin:/bin"},
    )
    return result, output_dir


class TestCliRun:
    def test_exits_successfully(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        result, _output_dir = completed_run
        assert result.returncode == 0, (
            f"CLI failed (exit {result.returncode})\n"
            f"--- stdout ---\n{result.stdout[-4000:]}\n"
            f"--- stderr ---\n{result.stderr[-4000:]}"
        )

    def test_writes_the_expected_files(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _result, output_dir = completed_run
        assert (output_dir / "domain_go_associations_significant.tsv").exists()
        assert (output_dir / "domain_go_associations_top100.tsv").exists()


class TestOutputSchema:
    def _rows(self, output_dir: Path) -> list[dict[str, str]]:
        path = output_dir / "domain_go_associations_significant.tsv"
        with open(path, newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_header_matches_the_documented_columns(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _result, output_dir = completed_run
        path = output_dir / "domain_go_associations_significant.tsv"
        header = path.read_text().splitlines()[0].split("\t")
        assert header == EXPECTED_COLUMNS

    def test_every_field_parses_as_its_type(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _result, output_dir = completed_run
        rows = self._rows(output_dir)
        assert rows, "no significant associations in a fixture built to have one"
        for row in rows:
            assert row["domain"].startswith("IPR")
            assert row["go_term"].startswith("GO:")
            assert 0.0 <= float(row["p_value"]) <= 1.0
            assert 0.0 <= float(row["adj_p_value"]) <= 1.0
            float(row["odds_ratio"])
            # A hypergeometric z-score: unbounded, positive for enrichment.
            assert math.isfinite(float(row["hyper_score"]))
            assert float(row["hyper_score"]) > 0.0
            assert row["domain_type"] in {"single", "supra_pair", "supra_triple"}
            assert int(row["n_observations"]) > 0
            for cell in ("a", "b", "c", "d"):
                assert int(row[cell]) >= 0
            assert float(row["ic"]) >= 0.0
            # An interval, not a point: low <= high, or both NaN.
            low, high = (
                float(row["odds_ratio_ci_low"]),
                float(row["odds_ratio_ci_high"]),
            )
            assert (low <= high) or (low != low and high != high)

    def test_q_values_are_never_smaller_than_p_values(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        """BH adjustment can only move a p-value up."""
        _result, output_dir = completed_run
        for row in self._rows(output_dir):
            assert float(row["adj_p_value"]) >= float(row["p_value"]) - 1e-12


class TestResultIsCorrect:
    """Schema-valid output is not enough; the answer has to be right."""

    def _pairs(self, output_dir: Path) -> set[tuple[str, str]]:
        path = output_dir / "domain_go_associations_significant.tsv"
        with open(path, newline="") as handle:
            return {
                (row["domain"], row["go_term"])
                for row in csv.DictReader(handle, delimiter="\t")
            }

    def test_finds_the_planted_association(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _result, output_dir = completed_run
        assert (IPR_HIT, TRUE_TERM) in self._pairs(output_dir)

    def test_does_not_report_the_uninformative_domain(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _result, output_dir = completed_run
        noise = {pair for pair in self._pairs(output_dir) if pair[0] == IPR_NOISE}
        assert not noise, f"uninformative domain reported as significant: {noise}"

    def test_supra_domains_reach_the_output(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        """Supra-domains are on by default, so the output must contain some.

        The fixture gives every protein `IPR_UBIQUITOUS` next to whatever else
        it carries, so contiguous combinations exist to be generated. Without
        this the whole supra-domain half of the pipeline could break and the
        other assertions would still pass.
        """
        _result, output_dir = completed_run
        path = output_dir / "domain_go_associations_significant.tsv"
        with open(path, newline="") as handle:
            types = {
                row["domain_type"] for row in csv.DictReader(handle, delimiter="\t")
            }
        assert "single" in types
        assert types & {"supra_pair", "supra_triple"}, (
            f"no supra-domain associations in the output (types seen: {types})"
        )

    def test_the_planted_association_ranks_first(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _result, output_dir = completed_run
        path = output_dir / "domain_go_associations_top100.tsv"
        with open(path, newline="") as handle:
            first = next(csv.DictReader(handle, delimiter="\t"))
        assert (first["domain"], first["go_term"]) == (IPR_HIT, TRUE_TERM)


class TestFailsLoudly:
    """A missing input must be an error, not an empty-but-successful run."""

    def test_missing_species_input_is_a_nonzero_exit(self, tmp_path: Path) -> None:
        result = subprocess.run(
            _cli_command()
            + [
                "--species",
                "does-not-exist",
                "--output-dir",
                str(tmp_path / "results"),
            ],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            timeout=120,
            env={"PYTHONPATH": str(REPO_ROOT), "PATH": "/usr/bin:/bin"},
        )
        assert result.returncode != 0


# ---------------------------------------------------------------------------
# The two named configurations, end to end
# ---------------------------------------------------------------------------

HIERARCHY_SPECIES = "hierfixture"

#: Root → MID_TERM → {TRUE_TERM, SIBLING_TERM}; root → OTHER_TERM. The planted
#: pair (IPR_HIT, TRUE_TERM) is therefore tested twice under relative
#: inference: against all 150 proteins, and against the 90 annotated to
#: MID_TERM once annotations are propagated.
ROOT_TERM = "GO:0000010"
MID_TERM = "GO:0000020"
SIBLING_TERM = "GO:0000003"
N_SIBLING = 30

HIERARCHY_OBO = f"""format-version: 1.2
data-version: test-e2e-configurations

[Term]
id: {ROOT_TERM}
name: root
namespace: molecular_function

[Term]
id: {MID_TERM}
name: middle
namespace: molecular_function
is_a: {ROOT_TERM} ! root

[Term]
id: {TRUE_TERM}
name: planted
namespace: molecular_function
is_a: {MID_TERM} ! middle

[Term]
id: {SIBLING_TERM}
name: sibling
namespace: molecular_function
is_a: {MID_TERM} ! middle

[Term]
id: {OTHER_TERM}
name: other
namespace: molecular_function
is_a: {ROOT_TERM} ! root
"""


@pytest.fixture(scope="module")
def hierarchy_dataset(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The base fixture plus a sibling group and a three-level hierarchy.

    60 proteins carry TRUE_TERM (and IPR_HIT), 30 carry SIBLING_TERM, 60 carry
    OTHER_TERM. Domains are laid out exactly as in the base fixture.
    """
    root = tmp_path_factory.mktemp("dcgo_e2e_hierarchy")
    (root / "data" / "interim").mkdir(parents=True)
    (root / "data" / "raw" / "goa_annotations").mkdir(parents=True)
    (root / "data" / "raw" / "go_ontology").mkdir(parents=True)

    total = N_POSITIVE + N_SIBLING + N_NEGATIVE
    gaf_rows = _gaf_rows(N_POSITIVE, N_SIBLING + N_NEGATIVE)
    # Rows 1..total follow the version header; relabel the sibling block.
    for index in range(N_POSITIVE, N_POSITIVE + N_SIBLING):
        gaf_rows[index + 1] = gaf_rows[index + 1].replace(OTHER_TERM, SIBLING_TERM)
    assert len(gaf_rows) == total + 1

    gaf = root / "data" / "raw" / "goa_annotations" / f"goa_{HIERARCHY_SPECIES}.gaf.gz"
    with gzip.open(gaf, "wt") as handle:
        handle.writelines(gaf_rows)

    ipr = root / "data" / "interim" / f"protein2ipr_{HIERARCHY_SPECIES}.dat.gz"
    with gzip.open(ipr, "wt") as handle:
        handle.writelines(_protein2ipr_rows(N_POSITIVE, N_SIBLING + N_NEGATIVE))

    # The runner's default --go-ontology path, relative to the working dir.
    obo = root / "data" / "raw" / "go_ontology" / "go-basic.obo"
    obo.write_text(HIERARCHY_OBO, encoding="utf-8")
    return root


def _run_configuration(
    dataset: Path, out: str, *flags: str
) -> tuple[subprocess.CompletedProcess, Path]:
    output_dir = dataset / out
    result = subprocess.run(
        _cli_command()
        + ["--species", HIERARCHY_SPECIES, "--output-dir", str(output_dir), *flags],
        cwd=dataset,
        capture_output=True,
        text=True,
        timeout=300,
        env={"PYTHONPATH": str(REPO_ROOT), "PATH": "/usr/bin:/bin"},
    )
    assert result.returncode == 0, (
        f"CLI failed (exit {result.returncode})\n"
        f"--- stdout ---\n{result.stdout[-4000:]}\n"
        f"--- stderr ---\n{result.stderr[-4000:]}"
    )
    return result, output_dir


@pytest.fixture(scope="module")
def overall_test_run(
    hierarchy_dataset: Path,
) -> tuple[subprocess.CompletedProcess, Path]:
    """The run with no flags."""
    return _run_configuration(hierarchy_dataset, "results_overall_test")


@pytest.fixture(scope="module")
def paper_model_run(
    hierarchy_dataset: Path,
) -> tuple[subprocess.CompletedProcess, Path]:
    return _run_configuration(hierarchy_dataset, "results_paper_model", "--paper-model")


def _significant(output_dir: Path) -> dict[tuple[str, str], dict[str, str]]:
    path = output_dir / "domain_go_associations_significant.tsv"
    with open(path, newline="") as handle:
        return {
            (row["domain"], row["go_term"]): row
            for row in csv.DictReader(handle, delimiter="\t")
        }


def _manifest(output_dir: Path) -> dict:
    return json.loads((output_dir / "run_manifest_go.json").read_text())


def _overall_z(row: dict[str, str]) -> float:
    """The overall-test z-score, recomputed from the row's exported cells."""
    a, b, c, d = (int(row[cell]) for cell in ("a", "b", "c", "d"))
    dist = hypergeom(M=a + b + c + d, n=a + c, N=a + b)
    return (a - dist.mean()) / dist.std()


#: hyper_score is written to two decimals.
ROUNDING = 0.005 + 1e-9


class TestNamedConfigurations:
    def test_the_no_flag_run_names_itself_overall_test(
        self, overall_test_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        result, output_dir = overall_test_run
        manifest = _manifest(output_dir)
        assert manifest["status"] == "completed"
        assert manifest["analysis"]["configuration"] == "overall-test"
        assert manifest["analysis"]["thresholds"]["supra_mode"] == "bag"
        log = result.stdout + result.stderr
        assert "Name: overall-test" in log
        assert "Input propagation (--propagate-annotations): OFF" in log
        assert "Relative inference (--enable-relative-inference): OFF" in log
        assert "Output propagation (--enable-true-path): OFF" in log
        assert "IC reporting floor (--min-ic): none" in log
        assert not (output_dir / "domain_go_annotations_propagated.tsv").exists()

    def test_paper_model_names_itself_and_runs_all_three_stages(
        self, paper_model_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        result, output_dir = paper_model_run
        manifest = _manifest(output_dir)
        assert manifest["status"] == "completed"
        assert manifest["analysis"]["configuration"] == "paper-model"
        assert manifest["analysis"]["thresholds"]["input_annotations_propagated"]
        assert manifest["analysis"]["ontology"]["relative_inference_enabled"]
        assert manifest["analysis"]["ontology"]["true_path_enabled"]
        log = result.stdout + result.stderr
        assert "Name: paper-model" in log
        assert "Input propagation (--propagate-annotations): ON" in log
        assert "Relative inference (--enable-relative-inference): ON" in log
        assert "Output propagation (--enable-true-path): ON" in log
        # Input propagation: the planted domain is found at the parent too.
        assert (IPR_HIT, MID_TERM) in _significant(output_dir)
        # Output propagation: the closure file is written.
        assert (output_dir / "domain_go_annotations_propagated.tsv").exists()

    def test_both_configurations_find_the_planted_association(
        self,
        overall_test_run: tuple[subprocess.CompletedProcess, Path],
        paper_model_run: tuple[subprocess.CompletedProcess, Path],
    ) -> None:
        assert (IPR_HIT, TRUE_TERM) in _significant(overall_test_run[1])
        assert (IPR_HIT, TRUE_TERM) in _significant(paper_model_run[1])


def test_a_run_with_nothing_significant_still_writes_the_propagated_file(
    hierarchy_dataset: Path,
) -> None:
    # A threshold nothing passes. The evaluators read the propagated file of
    # an output-propagation run, so it must exist (header only) and be in the
    # manifest, not be missing or left over from an earlier run.
    _, output_dir = _run_configuration(
        hierarchy_dataset,
        "results_nothing_significant",
        "--enable-true-path",
        "--fdr-threshold",
        "1e-300",
    )

    assert _significant(output_dir) == {}
    propagated = output_dir / "domain_go_annotations_propagated.tsv"
    lines = propagated.read_text().splitlines()
    assert len(lines) == 1 and lines[0].startswith("domain\tgo_term\tq_value")
    roles = {entry["role"] for entry in _manifest(output_dir)["outputs"]}
    assert "propagated_annotations" in roles


class TestManifestRecordsTheHScoreScale:
    """The run says what its h-score columns hold, for the files it wrote."""

    def test_both_configurations_record_the_hypergeometric_z_score(
        self,
        overall_test_run: tuple[subprocess.CompletedProcess, Path],
        paper_model_run: tuple[subprocess.CompletedProcess, Path],
    ) -> None:
        for _, output_dir in (overall_test_run, paper_model_run):
            assert _manifest(output_dir)["analysis"]["h_score"] == "hypergeometric_z"

    def test_the_manifest_vouches_for_the_files_the_run_wrote(
        self, paper_model_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        """What an evaluator does with a predictions file: find the manifest
        that lists these bytes and read the scale off it."""
        from src.run_manifest import manifest_for_output

        _, output_dir = paper_model_run
        for name in (
            "domain_go_associations_significant.tsv",
            "domain_go_annotations_propagated.tsv",
        ):
            manifest = manifest_for_output(output_dir / name)
            assert manifest is not None, name
            assert manifest["analysis"]["h_score"] == "hypergeometric_z"

    def test_the_evaluator_takes_the_record_for_the_runs_own_files(
        self, paper_model_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        """The manifest vouches for the run's files by SHA-256, so the loader
        takes its recorded z-score scale and reads the files as they are."""
        from validation import temporal_benchmark as tb

        _, output_dir = paper_model_run
        for name in (
            "domain_go_associations_significant.tsv",
            "domain_go_annotations_propagated.tsv",
        ):
            assert tb.recorded_h_score(output_dir / name) == "hypergeometric_z"
            scores = tb.load_domain_go_scores(output_dir / name)
            assert scores[IPR_HIT][TRUE_TERM] > 0


class TestHyperScoreIsTheSmallerOfTheTwo:
    """Under relative inference the exported h-score is min(overall, relative)."""

    def test_without_relative_inference_it_is_the_overall_score(
        self, overall_test_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        rows = _significant(overall_test_run[1])
        assert rows
        for row in rows.values():
            assert float(row["hyper_score"]) == pytest.approx(
                _overall_z(row), abs=ROUNDING
            )

    def test_it_never_exceeds_the_rows_own_overall_score(
        self, paper_model_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        rows = _significant(paper_model_run[1])
        assert rows
        for pair, row in rows.items():
            assert float(row["hyper_score"]) <= _overall_z(row) + ROUNDING, pair

    def test_it_never_exceeds_the_overall_only_run_for_the_same_pair(
        self,
        overall_test_run: tuple[subprocess.CompletedProcess, Path],
        paper_model_run: tuple[subprocess.CompletedProcess, Path],
    ) -> None:
        overall = _significant(overall_test_run[1])
        paper = _significant(paper_model_run[1])
        shared = overall.keys() & paper.keys()
        assert (IPR_HIT, TRUE_TERM) in shared
        for pair in shared:
            assert (
                float(paper[pair]["hyper_score"])
                <= float(overall[pair]["hyper_score"]) + ROUNDING
            ), pair

    def test_the_relative_score_governs_the_planted_pair(
        self,
        overall_test_run: tuple[subprocess.CompletedProcess, Path],
        paper_model_run: tuple[subprocess.CompletedProcess, Path],
    ) -> None:
        """Hand-computable: a perfect 2x2 table has z = sqrt(n - 1).

        Overall, n = 150 proteins; within the parental background (the 90
        proteins annotated to MID_TERM), n = 90. The smaller one is exported.
        """
        pair = (IPR_HIT, TRUE_TERM)
        overall = float(_significant(overall_test_run[1])[pair]["hyper_score"])
        paper = float(_significant(paper_model_run[1])[pair]["hyper_score"])
        total = N_POSITIVE + N_SIBLING + N_NEGATIVE
        assert overall == pytest.approx(math.sqrt(total - 1), abs=ROUNDING)
        assert paper == pytest.approx(
            math.sqrt(N_POSITIVE + N_SIBLING - 1), abs=ROUNDING
        )
        assert paper < overall


# ---------------------------------------------------------------------------
# Which matches form combinations (--supra-source) and repeats of a part
# (--supra-duplicates), end to end
# ---------------------------------------------------------------------------

SOURCE_SPECIES = "sourcefixture"

#: A superfamily entry over IPR_HIT's region, matched by SUPERFAMILY only: a
#: second label for one region, never a Pfam match.
IPR_FOLD = "IPR000004"
#: Matched by a PROSITE profile only, on the proteins with no Pfam match.
IPR_PROFILE = "IPR000005"
#: The last proteins of the fixture carry no Pfam match at all.
N_WITHOUT_PFAM = 10


def _mixed_signature_rows(n_positive: int, n_negative: int) -> list[str]:
    """The base fixture's entries, matched by several member databases.

    * `IPR_HIT` (Pfam) and `IPR_FOLD` (SUPERFAMILY) cover one region of every
      positive protein.
    * `IPR_NOISE` is matched by Pfam on every fourth protein and by SMART
      alone on every other fourth: Pfam-matched on some carriers, not others.
    * The last `N_WITHOUT_PFAM` proteins carry two entries and no Pfam match.
    """
    rows = []
    total = n_positive + n_negative
    for index in range(total):
        accession = f"P{index:05d}"
        if index >= total - N_WITHOUT_PFAM:
            rows.append(f"{accession}\t{IPR_FOLD}\tFold\tSSF50001\t10\t120\n")
            rows.append(f"{accession}\t{IPR_PROFILE}\tProfile\tPS50001\t200\t320\n")
            continue
        if index < n_positive:
            rows.append(f"{accession}\t{IPR_HIT}\tHit domain\tPF00001\t10\t120\n")
            rows.append(f"{accession}\t{IPR_FOLD}\tFold\tSSF50001\t8\t125\n")
        if index % 4 == 0:
            rows.append(f"{accession}\t{IPR_NOISE}\tNoise domain\tPF00002\t200\t320\n")
        elif index % 4 == 2:
            rows.append(f"{accession}\t{IPR_NOISE}\tNoise domain\tSM00002\t200\t320\n")
        rows.append(f"{accession}\t{IPR_UBIQUITOUS}\tEverywhere\tPF00003\t400\t500\n")
    return rows


@pytest.fixture(scope="module")
def source_dataset(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The base fixture's annotations over the mixed-signature domain rows."""
    root = tmp_path_factory.mktemp("dcgo_e2e_source")
    (root / "data" / "interim").mkdir(parents=True)
    (root / "data" / "raw" / "goa_annotations").mkdir(parents=True)

    gaf = root / "data" / "raw" / "goa_annotations" / f"goa_{SOURCE_SPECIES}.gaf.gz"
    with gzip.open(gaf, "wt") as handle:
        handle.writelines(_gaf_rows(N_POSITIVE, N_NEGATIVE))

    ipr = root / "data" / "interim" / f"protein2ipr_{SOURCE_SPECIES}.dat.gz"
    with gzip.open(ipr, "wt") as handle:
        handle.writelines(_mixed_signature_rows(N_POSITIVE, N_NEGATIVE))
    return root


#: What the pipeline wrote for these fixtures before --supra-source and
#: --supra-duplicates existed (captured from that code, never regenerated).
GOLDEN_BEFORE = Path(__file__).parent / "golden" / "before_supra_source"
RESULT_TABLES = (
    "domain_go_associations_significant.tsv",
    "domain_go_associations_top100.tsv",
)
PREVIOUS_BEHAVIOUR = ("--supra-source", "all", "--supra-duplicates", "keep")


def _run_species(
    dataset: Path, species: str, out: str, *flags: str
) -> tuple[subprocess.CompletedProcess, Path]:
    output_dir = dataset / out
    result = subprocess.run(
        _cli_command()
        + ["--species", species, "--output-dir", str(output_dir), *flags],
        cwd=dataset,
        capture_output=True,
        text=True,
        timeout=300,
        env={"PYTHONPATH": str(REPO_ROOT), "PATH": "/usr/bin:/bin"},
    )
    assert result.returncode == 0, (
        f"CLI failed (exit {result.returncode})\n"
        f"--- stdout ---\n{result.stdout[-4000:]}\n"
        f"--- stderr ---\n{result.stderr[-4000:]}"
    )
    return result, output_dir


@pytest.fixture(scope="module")
def source_default_run(
    source_dataset: Path,
) -> tuple[subprocess.CompletedProcess, Path]:
    """The run with no flags: Pfam-matched combinations, repeats dropped."""
    return _run_species(source_dataset, SOURCE_SPECIES, "results_default")


@pytest.fixture(scope="module")
def source_previous_run(
    source_dataset: Path,
) -> tuple[subprocess.CompletedProcess, Path]:
    return _run_species(
        source_dataset, SOURCE_SPECIES, "results_previous", *PREVIOUS_BEHAVIOUR
    )


def _lines_by_kind(output_dir: Path) -> tuple[str, list[str], list[str]]:
    """``(header, single-entry lines, combination lines)`` of the result table."""
    header, *lines = (
        (output_dir / RESULT_TABLES[0]).read_text().splitlines(keepends=True)
    )
    kind = header.rstrip("\n").split("\t").index("domain_type")
    single = [line for line in lines if line.split("\t")[kind] == "single"]
    return header, single, [line for line in lines if line not in single]


class TestThePreviousBehaviourIsStillReachable:
    """--supra-source all --supra-duplicates keep is the run of before, to the byte."""

    def test_on_the_mixed_signature_fixture(
        self, source_previous_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _, output_dir = source_previous_run
        for name in RESULT_TABLES:
            assert (output_dir / name).read_bytes() == (
                GOLDEN_BEFORE / SOURCE_SPECIES / name
            ).read_bytes(), name

    def test_on_the_base_fixture(self, dataset: Path) -> None:
        _, output_dir = _run_species(
            dataset, SPECIES, "results_previous", *PREVIOUS_BEHAVIOUR
        )
        for name in RESULT_TABLES:
            assert (output_dir / name).read_bytes() == (
                GOLDEN_BEFORE / SPECIES / name
            ).read_bytes(), name

    def test_it_is_recorded_as_such(
        self, source_previous_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        _, output_dir = source_previous_run
        manifest = _manifest(output_dir)
        for section in (manifest["parameters"], manifest["analysis"]["thresholds"]):
            assert section["supra_source"] == "all"
            assert section["supra_duplicates"] == "keep"
        summary = manifest["summary"]
        assert summary["supra_domains_dropped_as_repeats"] == 0
        assert summary["supra_domains_generated"] == summary["supra_domains_tested"]


class TestTheDefaultRunChangesOnlyCombinations:
    def test_single_entry_rows_are_the_same_lines(
        self,
        source_default_run: tuple[subprocess.CompletedProcess, Path],
        source_previous_run: tuple[subprocess.CompletedProcess, Path],
    ) -> None:
        header, single, combinations = _lines_by_kind(source_default_run[1])
        old_header, old_single, old_combinations = _lines_by_kind(
            source_previous_run[1]
        )
        assert header == old_header
        assert single and single == old_single
        assert combinations != old_combinations
        assert len(combinations) < len(old_combinations)

    def test_entries_without_a_pfam_match_are_still_tested_alone(
        self, source_default_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        rows = _significant(source_default_run[1])
        assert rows[(IPR_FOLD, TRUE_TERM)]["domain_type"] == "single"
        # Carried only by the proteins that have no Pfam match at all.
        assert rows[(IPR_PROFILE, OTHER_TERM)]["n_observations"] == str(N_WITHOUT_PFAM)

    def test_only_pfam_matched_entries_combine(
        self, source_default_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        rows = _significant(source_default_run[1])
        combinations = {pair: row for pair, row in rows.items() if "," in pair[0]}
        # IPR_FOLD and IPR_PROFILE never combine; IPR_NOISE does only on the
        # 15 positives where Pfam, not SMART, matches it.
        assert set(combinations) == {(f"{IPR_HIT},{IPR_NOISE}", TRUE_TERM)}
        (row,) = combinations.values()
        assert row["n_observations"] == "15"

    def test_the_manifest_records_the_rules_and_the_counts(
        self, source_default_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        result, output_dir = source_default_run
        manifest = _manifest(output_dir)
        thresholds = manifest["analysis"]["thresholds"]
        assert thresholds["supra_mode"] == "bag"
        assert thresholds["supra_source"] == "pfam"
        assert thresholds["supra_duplicates"] == "drop"
        summary = manifest["summary"]
        # Pfam-matched on some protein together: HIT+NOISE, HIT+UBIQUITOUS,
        # NOISE+UBIQUITOUS and the triple. HIT+UBIQUITOUS is on exactly
        # IPR_HIT's proteins and the triple on exactly HIT+NOISE's.
        assert summary["supra_domains_generated"] == 4
        assert summary["supra_domains_dropped_as_repeats"] == 2
        assert summary["supra_domains_tested"] == 2
        log = result.stdout + result.stderr
        assert "Supra-domain source (--supra-source): pfam" in log
        assert "Supra-domains repeating a part (--supra-duplicates): drop" in log
        assert "Distinct supra-domains: 4 generated" in log

    def test_the_fdr_family_is_the_combinations_that_were_tested(
        self, source_default_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        """Benjamini-Hochberg divides by tested combinations x terms, not by
        the combinations generated before the repeats were dropped."""
        _, output_dir = source_default_run
        summary = _manifest(output_dir)["summary"]
        n_single = 5
        assert summary["domains"] == n_single + summary["supra_domains_tested"]
        assert summary["tests"] == summary["domains"] * summary["terms"]
        row = _significant(output_dir)[(f"{IPR_HIT},{IPR_NOISE}", TRUE_TERM)]
        # The smallest p-value of its family: adjusted p = p x family size.
        family = summary["supra_domains_tested"] * summary["terms"]
        assert float(row["adj_p_value"]) == pytest.approx(
            float(row["p_value"]) * family, rel=1e-5
        )

    def test_the_base_fixture_drops_its_repeats(
        self, completed_run: tuple[subprocess.CompletedProcess, Path]
    ) -> None:
        """Every row there is a Pfam match, so only the duplicate rule acts:
        of four combinations, HIT+NOISE alone has its own protein set."""
        _, output_dir = completed_run
        summary = _manifest(output_dir)["summary"]
        assert summary["supra_domains_generated"] == 4
        assert summary["supra_domains_tested"] == 1
        combinations = {d for d, _ in _significant(output_dir) if "," in d}
        assert combinations == {f"{IPR_HIT},{IPR_NOISE}"}


def test_under_the_ssf_key_the_source_rule_does_not_empty_the_combinations(
    tmp_path: Path,
) -> None:
    """--supra-source defaults to pfam and no SUPERFAMILY row is a Pfam row:
    the run must combine its SUPERFAMILY matches all the same, and say so."""
    species = "ssffixture"
    (tmp_path / "data" / "interim").mkdir(parents=True)
    (tmp_path / "data" / "raw" / "goa_annotations").mkdir(parents=True)
    gaf = tmp_path / "data" / "raw" / "goa_annotations" / f"goa_{species}.gaf.gz"
    with gzip.open(gaf, "wt") as handle:
        handle.writelines(_gaf_rows(N_POSITIVE, N_NEGATIVE))
    rows = []
    for index in range(N_POSITIVE + N_NEGATIVE):
        accession = f"P{index:05d}"
        # SSF50002 on everyone, SSF50003 on a third of each group, SSF50001
        # on half the positives: SSF50001+SSF50003 is on fewer proteins than
        # either of its parts, so it is tested (the other combinations repeat
        # one of theirs).
        rows.append(f"{accession}\tIPR000003\tEverywhere\tSSF50002\t400\t500\n")
        if index % 3 == 0:
            rows.append(f"{accession}\tIPR000006\tThird\tSSF50003\t600\t700\n")
        if index < N_POSITIVE and index % 2 == 0:
            rows.append(f"{accession}\t{IPR_HIT}\tHit\tSSF50001\t10\t120\n")
    ipr = tmp_path / "data" / "interim" / f"protein2ipr_{species}.dat.gz"
    with gzip.open(ipr, "wt") as handle:
        handle.writelines(rows)

    result, output_dir = _run_species(
        tmp_path, species, "results", "--domain-key", "ssf"
    )

    manifest = _manifest(output_dir)
    assert manifest["analysis"]["thresholds"]["supra_source"] == "all"
    assert manifest["parameters"]["supra_source"] == "all"
    assert manifest["analysis"]["thresholds"]["supra_duplicates"] == "drop"
    assert manifest["summary"]["supra_domains_tested"] > 0
    log = result.stdout + result.stderr
    assert "does not apply under --domain-key ssf" in log
    with open(output_dir / "domain_ssf_go_associations_significant.tsv") as handle:
        kinds = {row["domain_type"] for row in csv.DictReader(handle, delimiter="\t")}
    assert "supra_pair" in kinds
