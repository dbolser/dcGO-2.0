"""Fixture-driven tests for validation programs that produce reported metrics."""

from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
PARENT = "GO:0000001"
CHILD = "GO:0000002"
ROOT = "GO:0000003"
UNKNOWN = "GO:9999999"


def _run(script: str, *args: object) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(REPO_ROOT / "validation" / script), *map(str, args)],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        timeout=60,
    )


@pytest.fixture
def go_obo(tmp_path: Path) -> Path:
    path = tmp_path / "go.obo"
    path.write_text(
        f"""format-version: 1.2

[Term]
id: {PARENT}
name: parent
namespace: biological_process

[Term]
id: {CHILD}
name: child
namespace: biological_process
is_a: {PARENT} ! parent

[Term]
id: {ROOT}
name: another root
namespace: biological_process
""",
        encoding="utf-8",
    )
    return path


def _gaf_row(protein: str, term: str) -> str:
    return "\t".join(
        [
            "UniProtKB",
            protein,
            protein,
            "",
            term,
            "PMID:1",
            "IDA",
            "",
            "P",
            "",
            "",
            "protein",
            "taxon:9606",
            "20200101",
            "GOA",
        ]
    )


def test_domain_centric_cli_writes_true_path_aware_metrics(
    tmp_path: Path, go_obo: Path
) -> None:
    predictions = tmp_path / "predictions.tsv"
    pd.DataFrame(
        [
            ("IPR000001", CHILD),
            ("IPR000001", UNKNOWN),
            ("IPR000002", CHILD),
        ],
        columns=["domain", "go_term"],
    ).to_csv(predictions, sep="\t", index=False)
    reference = tmp_path / "interpro2go"
    reference.write_text(
        f"InterPro:IPR000001 First > GO:child ; {CHILD}\n"
        f"InterPro:IPR000002 Second > GO:parent ; {PARENT}\n",
        encoding="utf-8",
    )
    output_dir = tmp_path / "metrics"

    result = _run(
        "domain_centric_eval.py",
        "--predictions",
        f"fixture={predictions}",
        "--reference",
        reference,
        "--go-ontology",
        go_obo,
        "--output-dir",
        output_dir,
    )

    assert result.returncode == 0, result.stderr
    row = pd.read_csv(output_dir / "domain_centric_metrics.tsv", sep="\t").iloc[0]
    assert row["config"] == "fixture"
    assert row["n_associations"] == 3
    assert row["shared_domains"] == 2
    assert row["predicted_pairs"] == 5
    assert row["recovered"] == 3
    assert row["precision_lb"] == pytest.approx(3 / 5)
    assert row["recall"] == pytest.approx(1.0)
    assert row["f1"] == pytest.approx(0.75)


def test_domain_centric_cli_rejects_missing_association_columns(
    tmp_path: Path, go_obo: Path
) -> None:
    predictions = tmp_path / "bad.tsv"
    predictions.write_text("domain\tterm\nIPR000001\tGO:0000001\n", encoding="utf-8")
    reference = tmp_path / "interpro2go"
    reference.write_text(
        f"InterPro:IPR000001 First > GO:parent ; {PARENT}\n", encoding="utf-8"
    )

    result = _run(
        "domain_centric_eval.py",
        "--predictions",
        f"bad={predictions}",
        "--reference",
        reference,
        "--go-ontology",
        go_obo,
        "--output-dir",
        tmp_path / "output",
    )

    assert result.returncode == 1
    assert "missing required columns: go_term" in result.stderr


def test_validate_results_direct_script_uses_its_own_checkout(tmp_path: Path) -> None:
    """The script must not resolve ``validation`` from another checkout/PYTHONPATH."""
    foreign_root = tmp_path / "foreign-checkout"
    foreign_package = foreign_root / "validation"
    foreign_package.mkdir(parents=True)
    (foreign_package / "__init__.py").write_text("", encoding="utf-8")

    result = subprocess.run(
        [sys.executable, str(REPO_ROOT / "validation" / "validate_results.py")],
        cwd=tmp_path,
        env={"PYTHONPATH": str(foreign_root)},
        capture_output=True,
        text=True,
        timeout=60,
    )

    assert result.returncode == 1
    assert "Missing required inputs" in result.stderr
    assert "ModuleNotFoundError" not in result.stderr


@pytest.fixture
def t0_benchmark(tmp_path: Path) -> dict[str, Path]:
    """A two-protein 2021→2026 split: P0 annotated at t0, P1 only at t1 (the
    held-out cohort), both carrying IPR_A in the protein2ipr subset."""
    t0 = tmp_path / "t0.gaf.gz"
    with gzip.open(t0, "wt") as handle:
        handle.write("!gaf-version: 2.2\n" + _gaf_row("P0", CHILD) + "\n")
    t1 = tmp_path / "t1.gaf.gz"
    with gzip.open(t1, "wt") as handle:
        handle.write("!gaf-version: 2.2\n")
        for protein in ("P0", "P1"):
            handle.write(_gaf_row(protein, CHILD) + "\n")
    interpro = tmp_path / "protein2ipr_t0.dat.gz"
    with gzip.open(interpro, "wt") as handle:
        for protein in ("P0", "P1"):
            handle.write(f"{protein}\tIPR_A\tA\tPF00001\t10\t100\n")
    return {"t0": t0, "t1": t1, "interpro": interpro}


#: The supra-domain settings a run made today records by default.
SUPRA_DEFAULTS = {
    "supra_mode": "bag",
    "supra_source": "pfam",
    "supra_duplicates": "drop",
}


def _write_run(
    directory: Path,
    interpro_sha256: str,
    gaf_sha256: str | None = None,
    h_score: float = 5.25,
    fdr_threshold: float | None = None,
) -> None:
    """A rung's two association files, with the columns the pipeline writes,
    and the manifest naming its inputs. ``h_score=30.0`` is what the old 1-100
    score gave this p-value (-10 log10 0.001). ``fdr_threshold`` is recorded
    as the pipeline records it; left out, the manifest records none. The
    supra-domain settings are the pipeline's defaults, which are also the
    evaluators'."""
    parameters: dict[str, object] = {
        "domain_key": "interpro",
        "evidence_filter": "manual",
        **SUPRA_DEFAULTS,
    }
    if fdr_threshold is not None:
        parameters["fdr_threshold"] = fdr_threshold
    directory.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        [("IPR_A", CHILD, 0.001, 0.01, h_score)],
        columns=["domain", "go_term", "p_value", "adj_p_value", "hyper_score"],
    ).to_csv(
        directory / "domain_go_associations_significant.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [("IPR_A", CHILD, 0.01, h_score), ("IPR_A", PARENT, 0.01, h_score)],
        columns=["domain", "go_term", "q_value", "association_score"],
    ).to_csv(directory / "domain_go_annotations_propagated.tsv", sep="\t", index=False)
    (directory / "run_manifest_go.json").write_text(
        json.dumps(
            {
                "parameters": parameters,
                "inputs": [
                    {"role": "domain_annotations", "sha256": interpro_sha256},
                    *([{"role": "gaf", "sha256": gaf_sha256}] if gaf_sha256 else []),
                ],
            }
        ),
        encoding="utf-8",
    )


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_temporal_benchmark_refuses_a_run_made_before_the_supra_source_rule(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    """Such a run combined every entry; scoring it under the default rule
    would give target proteins other combinations than training formed."""
    run = tmp_path / "run"
    _write_run(run, _sha256(t0_benchmark["interpro"]))
    manifest = run / "run_manifest_go.json"
    data = json.loads(manifest.read_text())
    del data["parameters"]["supra_source"], data["parameters"]["supra_duplicates"]
    manifest.write_text(json.dumps(data))

    refused = _benchmark(tmp_path, go_obo, t0_benchmark)

    assert refused.returncode == 1
    assert "run supra_source=all (not recorded" in refused.stderr
    assert "evaluator pfam" in refused.stderr
    # The duplicate rule changes what training tested, not how it is scored.
    assert "supra_duplicates" not in refused.stderr
    assert not (tmp_path / "metrics" / "temporal_benchmark_metrics.tsv").exists()

    # --allow-input-mismatch excuses other input files, not other settings.
    still = _benchmark(tmp_path, go_obo, t0_benchmark, "--allow-input-mismatch")

    assert still.returncode == 1
    assert "run supra_source=all (not recorded" in still.stderr

    # Scored on single domains alone, no supra-domain is rebuilt: no mismatch.
    single = _benchmark(tmp_path, go_obo, t0_benchmark, "--disable-supra-domains")

    assert single.returncode == 0, single.stderr

    scored = _benchmark(tmp_path, go_obo, t0_benchmark, "--supra-source", "all")

    assert scored.returncode == 0, scored.stderr


def test_temporal_benchmark_scores_through_the_architectures_training_used(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    run = tmp_path / "run"
    _write_run(run, _sha256(t0_benchmark["interpro"]))

    result = _run(
        "temporal_benchmark.py",
        "--t0-gaf",
        t0_benchmark["t0"],
        "--t1-gaf",
        t0_benchmark["t1"],
        "--predictions",
        run / "domain_go_associations_significant.tsv",
        "--interpro",
        t0_benchmark["interpro"],
        "--go-ontology",
        go_obo,
        "--n-permutations",
        1,
        "--min-ic",
        0,
        "--output-dir",
        tmp_path / "metrics",
    )

    assert result.returncode == 0, result.stderr
    metrics = pd.read_csv(
        tmp_path / "metrics" / "temporal_benchmark_metrics.tsv", sep="\t"
    )
    dcgo = metrics[metrics["method"] == "dcGO"].iloc[0]
    assert dcgo["n_eval_proteins"] == 1  # P1, transferred through IPR_A
    assert dcgo["f_max"] == pytest.approx(1.0)


def test_temporal_benchmark_refuses_other_architectures(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    run = tmp_path / "run"
    _write_run(run, "0" * 64)  # trained on some other protein2ipr

    result = _run(
        "temporal_benchmark.py",
        "--t0-gaf",
        t0_benchmark["t0"],
        "--t1-gaf",
        t0_benchmark["t1"],
        "--predictions",
        run / "domain_go_associations_significant.tsv",
        "--interpro",
        t0_benchmark["interpro"],
        "--go-ontology",
        go_obo,
        "--output-dir",
        tmp_path / "metrics",
    )

    assert result.returncode == 1
    assert "protein2ipr sha256" in result.stderr
    assert not (tmp_path / "metrics").exists()


def _benchmark(
    tmp_path: Path, go_obo: Path, inputs: dict[str, Path], *extra: object
) -> subprocess.CompletedProcess[str]:
    return _run(
        "temporal_benchmark.py",
        "--t0-gaf",
        inputs["t0"],
        "--t1-gaf",
        inputs["t1"],
        "--predictions",
        tmp_path / "run" / "domain_go_associations_significant.tsv",
        "--interpro",
        inputs["interpro"],
        "--go-ontology",
        go_obo,
        "--n-permutations",
        1,
        "--min-ic",
        0,
        "--output-dir",
        tmp_path / "metrics",
        *extra,
    )


def test_temporal_benchmark_refuses_a_run_trained_on_another_gaf(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    # A replayed command without --gaf trains on the current GAF: the t1 labels.
    _write_run(
        tmp_path / "run",
        _sha256(t0_benchmark["interpro"]),
        gaf_sha256=_sha256(t0_benchmark["t1"]),
    )

    result = _benchmark(tmp_path, go_obo, t0_benchmark)

    assert result.returncode == 1
    assert "GAF sha256" in result.stderr
    assert not (tmp_path / "metrics").exists()


def test_temporal_benchmark_scores_a_wider_universe_when_told_to(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    # The all-species arm: trained on other protein2ipr and GAF files on
    # purpose, transferred onto the human subset and scored on the human GAFs.
    _write_run(tmp_path / "run", "0" * 64, gaf_sha256="1" * 64)

    result = _benchmark(tmp_path, go_obo, t0_benchmark, "--allow-input-mismatch")

    assert result.returncode == 0, result.stderr
    assert "protein2ipr sha256" in result.stderr  # still said, as a warning
    assert "GAF sha256" in result.stderr
    assert (tmp_path / "metrics" / "temporal_benchmark_metrics.tsv").exists()


def test_temporal_benchmark_transfers_on_the_h_score_by_default(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    # A run whose hyper_score is the old 1-100 score: the default refuses to
    # sum it as a z-score, which is also what shows the default reads it.
    _write_run(tmp_path / "run", _sha256(t0_benchmark["interpro"]), h_score=30.0)

    refused = _benchmark(tmp_path, go_obo, t0_benchmark)

    assert refused.returncode == 1
    assert "old 1-100 scale" in refused.stderr
    # The way out it names is this driver's own option, and it works.
    assert "--score-column adj_p_value" in refused.stderr
    assert not (tmp_path / "metrics" / "temporal_benchmark_metrics.tsv").exists()

    by_q = _benchmark(tmp_path, go_obo, t0_benchmark, "--score-column", "adj_p_value")

    assert by_q.returncode == 0, by_q.stderr
    assert (tmp_path / "metrics" / "temporal_benchmark_metrics.tsv").exists()


@pytest.mark.parametrize("matching", [True, False])
def test_ablation_scores_only_runs_trained_on_its_protein2ipr(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path], matching: bool
) -> None:
    sha256 = _sha256(t0_benchmark["interpro"])
    for rung in (
        "single",
        "supra",
        "supra_input",
        "supra_relative",
        "supra_output",
        "supra_input_relative",
        "supra_input_output",
        "supra_relative_output",
        "full",
    ):
        recorded = sha256 if matching or rung != "full" else "0" * 64
        _write_run(tmp_path / "runs" / rung, recorded)

    result = _run(
        "ablation.py",
        "--t0-gaf",
        t0_benchmark["t0"],
        "--t1-gaf",
        t0_benchmark["t1"],
        "--run-dir",
        tmp_path / "runs",
        "--interpro",
        t0_benchmark["interpro"],
        "--go-ontology",
        go_obo,
        "--min-ic",
        0,
        "--n-bootstrap",
        2,
        "--n-permutations",
        0,
        "--output-dir",
        tmp_path / "eval",
    )

    if not matching:
        assert result.returncode == 1
        assert "full: run protein2ipr sha256=" in result.stderr
        assert not (tmp_path / "eval" / "ablation_provenance.tsv").exists()
        return
    assert result.returncode == 0, result.stderr
    provenance = pd.read_csv(tmp_path / "eval" / "ablation_provenance.tsv", sep="\t")
    assert set(provenance["interpro_file"]) == {str(t0_benchmark["interpro"])}
    assert set(provenance["interpro_sha256"]) == {sha256}
    assert set(provenance["t0_gaf_sha256"]) == {_sha256(t0_benchmark["t0"])}
    assert set(provenance["t1_gaf_sha256"]) == {_sha256(t0_benchmark["t1"])}
    # The score each method was transferred on, and the column it came from.
    scored = provenance.set_index("rung")[["score", "score_column"]]
    assert tuple(scored.loc["single"]) == ("h-score", "hyper_score")
    assert tuple(scored.loc["full"]) == ("h-score", "association_score")
    assert tuple(scored.loc["single__q"]) == ("-log10(q)", "adj_p_value")
    assert tuple(scored.loc["full__q"]) == ("-log10(q)", "q_value")
    # These fixture manifests record no FDR threshold: said, and scored.
    assert "No FDR threshold recorded for single, supra," in result.stderr
    thresholds = dict(zip(provenance["rung"], provenance["fdr_threshold"]))
    assert thresholds["full"] == thresholds["full__q"] == "not recorded"
    assert thresholds["naive"] == "-"
    metrics = pd.read_csv(tmp_path / "eval" / "ablation_metrics.tsv", sep="\t")
    assert set(metrics["method"]) == set(provenance["rung"])
    paired = pd.read_csv(tmp_path / "eval" / "ablation_paired_bootstrap.tsv", sep="\t")
    # Each rung is paired with itself on the sensitivity score.
    assert ("full", "full__q") in set(zip(paired["method_a"], paired["method_b"]))


LADDER_RUNS = (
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


@pytest.mark.parametrize("fixed_cohort", [True, False])
def test_ablation_scores_a_fixed_cohort_through_other_architectures(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path], fixed_cohort: bool
) -> None:
    """P2 joins the held-out cohort but has no domain in the t0 subset: with
    the cohort fixed by the current file it is a miss, not a dropped protein."""
    t1 = tmp_path / "t1_p2.gaf.gz"
    with gzip.open(t1, "wt") as handle:
        handle.write("!gaf-version: 2.2\n")
        for protein in ("P0", "P1", "P2"):
            handle.write(_gaf_row(protein, CHILD) + "\n")
    current = tmp_path / "protein2ipr_current.dat.gz"
    with gzip.open(current, "wt") as handle:
        for protein in ("P0", "P1", "P2"):
            handle.write(f"{protein}\tIPR_A\tA\tPF00001\t10\t100\n")
    for rung in LADDER_RUNS:
        _write_run(tmp_path / "runs" / rung, _sha256(t0_benchmark["interpro"]))

    cohort = ["--cohort-interpro", current] if fixed_cohort else []
    result = _run(
        "ablation.py",
        "--t0-gaf",
        t0_benchmark["t0"],
        "--t1-gaf",
        t1,
        "--run-dir",
        tmp_path / "runs",
        "--interpro",
        t0_benchmark["interpro"],
        *cohort,
        "--go-ontology",
        go_obo,
        "--min-ic",
        0,
        "--n-bootstrap",
        2,
        "--n-permutations",
        0,
        "--output-dir",
        tmp_path / "eval",
    )

    assert result.returncode == 0, result.stderr
    metrics = pd.read_csv(tmp_path / "eval" / "ablation_metrics.tsv", sep="\t")
    single = metrics[metrics["method"] == "single"].iloc[0]
    counts = pd.read_csv(tmp_path / "eval" / "ablation_selection_counts.tsv", sep="\t")
    missing = counts[counts["stage"] == "no_knowledge_without_transfer_architectures"]
    if fixed_cohort:
        assert single["n_eval_proteins"] == 2  # P1 hit, P2 missed
        assert single["f_max"] == pytest.approx(2 / 3)  # precision 1, recall 1/2
        assert dict(zip(missing["aspect"], missing["n_proteins"]))["BP"] == 1
    else:
        assert single["n_eval_proteins"] == 1  # P2 silently left the cohort
        assert single["f_max"] == pytest.approx(1.0)
        assert missing.empty


def test_ablation_refuses_a_run_on_the_old_h_score_scale(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    sha256 = _sha256(t0_benchmark["interpro"])
    for rung in LADDER_RUNS:
        _write_run(
            tmp_path / "runs" / rung, sha256, h_score=30.0 if rung == "full" else 5.25
        )

    result = _run(
        "ablation.py",
        "--t0-gaf",
        t0_benchmark["t0"],
        "--t1-gaf",
        t0_benchmark["t1"],
        "--run-dir",
        tmp_path / "runs",
        "--interpro",
        t0_benchmark["interpro"],
        "--go-ontology",
        go_obo,
        "--min-ic",
        0,
        "--n-bootstrap",
        2,
        "--n-permutations",
        0,
        "--output-dir",
        tmp_path / "eval",
    )

    assert result.returncode == 1
    assert "old 1-100 scale" in result.stderr
    assert "full" in result.stderr
    # The way out it names is an option ablation.py has.
    assert "--score q" in result.stderr
    assert "--score-column" not in result.stderr
    # Nothing is written, the selection counts included: --output-dir may be
    # a committed cell, and they used to be replaced before the refusal.
    assert not list((tmp_path / "eval").glob("*"))


def _ablation(
    tmp_path: Path, go_obo: Path, inputs: dict[str, Path], *extra: object
) -> subprocess.CompletedProcess[str]:
    return _run(
        "ablation.py",
        "--t0-gaf",
        inputs["t0"],
        "--t1-gaf",
        inputs["t1"],
        "--run-dir",
        tmp_path / "runs",
        "--interpro",
        inputs["interpro"],
        "--go-ontology",
        go_obo,
        "--min-ic",
        0,
        "--n-bootstrap",
        2,
        "--n-permutations",
        2,
        "--output-dir",
        tmp_path / "eval",
        *extra,
    )


def test_ablation_scores_old_scale_runs_on_q_alone_when_told_to(
    tmp_path: Path, go_obo: Path, t0_benchmark: dict[str, Path]
) -> None:
    """The cells committed before the h-score was the transfer score: every
    run on the old 1-100 scale, every rung scored on -log10(q) under its bare
    name."""
    sha256 = _sha256(t0_benchmark["interpro"])
    for rung in LADDER_RUNS:
        _write_run(tmp_path / "runs" / rung, sha256, h_score=30.0)

    assert _ablation(tmp_path, go_obo, t0_benchmark).returncode == 1
    result = _ablation(tmp_path, go_obo, t0_benchmark, "--score", "q")

    assert result.returncode == 0, result.stderr
    provenance = pd.read_csv(tmp_path / "eval" / "ablation_provenance.tsv", sep="\t")
    assert set(provenance["rung"]) == {*LADDER_RUNS, "naive"}  # no <rung>__q
    scored = provenance.set_index("rung")[["score", "score_column"]]
    for rung in LADDER_RUNS:
        column = "q_value" if rung.endswith(("output", "full")) else "adj_p_value"
        assert tuple(scored.loc[rung]) == ("-log10(q)", column), rung
    metrics = pd.read_csv(tmp_path / "eval" / "ablation_metrics.tsv", sep="\t")
    assert set(metrics["method"]) == set(provenance["rung"])
    paired = pd.read_csv(tmp_path / "eval" / "ablation_paired_bootstrap.tsv", sep="\t")
    assert not paired["method_b"].str.endswith("__q").any()
    # The permutation null ran on the q scores (the h-score would be refused).
    assert (tmp_path / "eval" / "ablation_permutation_null.tsv").exists()


@pytest.mark.parametrize("odd_one_out", [None, "full"])
def test_ablation_scores_only_rungs_trained_at_one_fdr_threshold(
    tmp_path: Path,
    go_obo: Path,
    t0_benchmark: dict[str, Path],
    odd_one_out: str | None,
) -> None:
    sha256 = _sha256(t0_benchmark["interpro"])
    for rung in LADDER_RUNS:
        _write_run(
            tmp_path / "runs" / rung,
            sha256,
            fdr_threshold=0.01 if rung == odd_one_out else 0.001,
        )

    result = _ablation(tmp_path, go_obo, t0_benchmark)

    if odd_one_out:
        assert result.returncode == 1
        assert "different FDR thresholds" in result.stderr
        assert "0.01 (full)" in result.stderr
        assert "0.001 (single, supra, " in result.stderr
        assert not (tmp_path / "eval" / "ablation_provenance.tsv").exists()
        return
    assert result.returncode == 0, result.stderr
    assert "No FDR threshold recorded" not in result.stderr
    provenance = pd.read_csv(
        tmp_path / "eval" / "ablation_provenance.tsv", sep="\t", dtype=str
    )
    by_rung = dict(zip(provenance["rung"], provenance["fdr_threshold"]))
    assert {by_rung[rung] for rung in LADDER_RUNS} == {"0.001"}
    assert by_rung["full__q"] == "0.001"
    assert by_rung["naive"] == "-"


def _metrics_table(directory: Path, score: str) -> Path:
    """An ablation_metrics.tsv with the method names a table scored on
    ``score`` has (h: every rung also as <rung>__q; q: bare names, with the
    <rung>__p rows of the cells committed before 2026-11-30)."""
    directory.mkdir(parents=True, exist_ok=True)
    suffix = "__q" if score == "h" else "__p"
    methods = [*LADDER_RUNS, *(f"{rung}{suffix}" for rung in LADDER_RUNS), "naive"]
    pd.DataFrame(
        [("BP", 0.0, method, 0.5, 0.5, 1.0) for method in methods],
        columns=["aspect", "min_ic", "method", "f_max", "auprc", "s_min"],
    ).to_csv(directory / "ablation_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["aspect", "min_ic", "method_a", "method_b", "metric"]).to_csv(
        directory / "ablation_paired_bootstrap.tsv", sep="\t", index=False
    )
    return directory / "ablation_metrics.tsv"


def _reproduction_args(script: str, committed: Path, tmp_path: Path) -> list[object]:
    """How each driver that rebuilds a committed table is pointed at one.
    The other inputs need not exist: the table's score is checked first."""
    common = ["--t0-gaf", tmp_path / "t0.gaf.gz", "--t1-gaf", tmp_path / "t1.gaf.gz"]
    if script == "compare_t0_interpro.py":
        arms = []
        for arm in ("baseline", "selctrl", "t0"):
            arms += ["--arm", arm, tmp_path / "runs", tmp_path / "ipr", committed]
        return [*common, *arms, "--output", tmp_path / "out.tsv"]
    if script == "check_metric_conventions.py":
        return [*common, "--run-dir", tmp_path / "runs", "--committed-dir", committed]
    if script == "ablation_pr_decomposition.py":
        return [
            *common,
            "--run-dir",
            tmp_path / "runs",
            "--committed-metrics",
            committed / "ablation_metrics.tsv",
            "--output",
            tmp_path / "out.tsv",
        ]
    return [
        *common,
        "--run-dir",
        tmp_path / "runs",
        "--work-dir",
        tmp_path / "work",
        "--committed-metrics",
        committed / "ablation_metrics.tsv",
    ]


@pytest.mark.parametrize(
    "script, default",
    [
        ("check_metric_conventions.py", "q"),
        ("compare_t0_interpro.py", "q"),
        ("check_evaluator_cafaeval.py", "h"),
        ("ablation_pr_decomposition.py", "h"),
    ],
)
def test_a_table_scored_on_the_other_score_is_refused_by_option_name(
    tmp_path: Path, script: str, default: str
) -> None:
    """Before the option, the h-score layout met a -log10(q) table as a
    KeyError on <rung>__q or as an uncaught ValueError on old-scale runs."""
    other = "h" if default == "q" else "q"
    committed = tmp_path / "committed"
    table = _metrics_table(committed, other)

    by_default = _run(script, *_reproduction_args(script, committed, tmp_path))

    assert by_default.returncode == 1, by_default.stderr
    assert f"pass --score {other}" in by_default.stderr
    assert str(table) in by_default.stderr
    assert "Traceback" not in by_default.stderr

    # The same refusal for an explicit wrong choice against the other layout.
    _metrics_table(committed, default)
    explicit = _run(
        script, *_reproduction_args(script, committed, tmp_path), "--score", other
    )
    assert explicit.returncode == 1, explicit.stderr
    assert f"pass --score {default}" in explicit.stderr
    assert "Traceback" not in explicit.stderr


def _validation_module(name: str):
    """A validation/ script imported as the module its siblings import."""
    import importlib.util

    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        name, REPO_ROOT / "validation" / f"{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


# --------------------------------------------------------------------------- #
# The two drivers that reproduce a pre-2026-10-15 cell, end to end             #
# --------------------------------------------------------------------------- #
#: namespace -> (root, the informative term, the common term)
ASPECT_TERMS = {
    "biological_process": ("GO:0008150", "GO:0000011", "GO:0000012"),
    "molecular_function": ("GO:0003674", "GO:0000021", "GO:0000022"),
    "cellular_component": ("GO:0005575", "GO:0000031", "GO:0000032"),
}
REPRODUCTION_BOOTSTRAP = 20


@pytest.fixture
def old_cell(tmp_path: Path) -> dict[str, Path]:
    """A cell as the ones committed before 2026-10-15 are: nine rung runs
    whose h-score is on the old 1-100 scale, truth in all three aspects at
    every IC floor (the informative term is carried by 1 of 32 training
    proteins: 5 bits), and the two tables ablation.py committed for it —
    every rung scored on -log10(q) under ``min_tau=0, anchor_origin=True``,
    with the <rung>__p rows those tables carry."""
    obo = tmp_path / "old_go.obo"
    obo.write_text(
        "format-version: 1.2\n"
        + "".join(
            f"\n[Term]\nid: {term}\nname: {term}\nnamespace: {namespace}\n"
            + (f"is_a: {root}\n" if term != root else "")
            for namespace, (root, *terms) in ASPECT_TERMS.items()
            for term in (root, *terms)
        ),
        encoding="utf-8",
    )
    informative = [terms[1] for terms in ASPECT_TERMS.values()]
    common = [terms[2] for terms in ASPECT_TERMS.values()]
    training = {"T00": informative, **{f"T{i:02d}": common for i in range(1, 32)}}
    held_out = {"P1": informative, "P2": common, "P3": informative}
    t0, t1 = tmp_path / "old_t0.gaf.gz", tmp_path / "old_t1.gaf.gz"
    for path, annotated in ((t0, training), (t1, {**training, **held_out})):
        with gzip.open(path, "wt") as handle:
            handle.write("!gaf-version: 2.2\n")
            handle.writelines(
                _gaf_row(protein, term) + "\n"
                for protein, terms in annotated.items()
                for term in terms
            )
    interpro = tmp_path / "old_protein2ipr.dat.gz"
    with gzip.open(interpro, "wt") as handle:
        for protein in ("T00", "P1", "P3"):
            handle.write(f"{protein}\tIPR_A\tA\tPF00001\t10\t100\n")
        for protein in (*(f"T{i:02d}" for i in range(1, 32)), "P2", "P3"):
            handle.write(f"{protein}\tIPR_B\tB\tPF00002\t120\t200\n")

    # (domain, term, p, q, h): h is min(100, max(1, -10 log10 p)).
    associations = [
        row
        for _, child, other in ASPECT_TERMS.values()
        for row in (
            ("IPR_A", child, 1e-3, 1e-2, 30.0),
            ("IPR_B", other, 1e-4, 2e-3, 40.0),
            ("IPR_B", child, 1e-2, 4e-2, 20.0),
        )
    ]
    # Bag-mode runs from before --supra-source and --supra-duplicates existed:
    # every entry combined, repeats kept. Reproduced with --supra-source all.
    manifest = {
        "parameters": {
            "domain_key": "interpro",
            "evidence_filter": "manual",
            "fdr_threshold": 0.01,
            "supra_mode": "bag",
        },
        "inputs": [
            {"role": "domain_annotations", "sha256": _sha256(interpro)},
            {"role": "gaf", "sha256": _sha256(t0)},
        ],
    }
    runs = tmp_path / "old_runs"
    for rung in LADDER_RUNS:
        directory = runs / rung
        directory.mkdir(parents=True)
        pd.DataFrame(
            associations,
            columns=["domain", "go_term", "p_value", "adj_p_value", "hyper_score"],
        ).to_csv(
            directory / "domain_go_associations_significant.tsv", sep="\t", index=False
        )
        pd.DataFrame(
            [(d, t, q, h) for d, t, _p, q, h in associations],
            columns=["domain", "go_term", "q_value", "association_score"],
        ).to_csv(
            directory / "domain_go_annotations_propagated.tsv", sep="\t", index=False
        )
        (directory / "run_manifest_go.json").write_text(
            json.dumps(manifest), encoding="utf-8"
        )

    # The committed tables, scored the way ablation.py scored before 2026-10-15.
    abl = _validation_module("ablation")
    rs = abl.rs

    def scored_then(panel, index=None):
        return rs.panel_metrics(panel, index, min_tau=0.0, anchor_origin=True)

    inputs = abl.load_benchmark_inputs(
        t0, t1, interpro, obo, "interpro", "manual", supra_source="all"
    )
    methods, _, _ = abl.build_methods(runs, inputs, score="q")
    metric_rows, paired_rows = [], []
    for aspect in ("BP", "MF", "CC"):
        for min_ic in (0.0, 2.0, 4.0):
            panels, observed = {}, {}
            for name, preds in methods.items():
                pred_a = abl.tb.restrict_to_aspect(preds, aspect, inputs.term_aspect)
                truth_f, pred_f, taus = abl.floor_cell(
                    inputs.benchmark[aspect], pred_a, inputs.ic, min_ic
                )
                panels[name] = rs.build_panel(pred_f, truth_f, inputs.ic, taus)
                observed[name] = scored_then(panels[name])
                for method in (name, *([] if name == "naive" else [f"{name}__p"])):
                    metric_rows.append(
                        {
                            "aspect": aspect,
                            "min_ic": min_ic,
                            "method": method,
                            **observed[name],
                        }
                    )
            replicates = rs.paired_bootstrap(
                panels,
                metrics=("f_max", "auprc"),
                n_replicates=REPRODUCTION_BOOTSTRAP,
                seed=abl.bootstrap_seed(0, aspect, min_ic),
                evaluate=scored_then,
            )
            for a, b in (("supra", "single"), ("full", "naive")):
                for metric in ("f_max", "auprc"):
                    paired_rows.append(
                        {
                            "aspect": aspect,
                            "min_ic": min_ic,
                            **rs.summarise_paired(
                                replicates,
                                a,
                                b,
                                metric,
                                observed[a][metric],
                                observed[b][metric],
                            ),
                        }
                    )
    committed = tmp_path / "old_committed"
    committed.mkdir()
    pd.DataFrame(metric_rows).to_csv(
        committed / "ablation_metrics.tsv", sep="\t", index=False
    )
    pd.DataFrame(paired_rows).to_csv(
        committed / "ablation_paired_bootstrap.tsv", sep="\t", index=False
    )
    return {
        "t0": t0,
        "t1": t1,
        "interpro": interpro,
        "obo": obo,
        "runs": runs,
        "committed": committed,
    }


def _reproduce(script: str, cell: dict[str, Path], *args: object):
    return _run(
        script,
        "--t0-gaf",
        cell["t0"],
        "--t1-gaf",
        cell["t1"],
        "--go-ontology",
        cell["obo"],
        "--n-bootstrap",
        REPRODUCTION_BOOTSTRAP,
        "--workers",
        2,
        *args,
    )


def test_metric_conventions_reproduces_a_cell_scored_on_q_from_old_scale_runs(
    tmp_path: Path, old_cell: dict[str, Path]
) -> None:
    """Its default cell is such a cell. While the h-score was the only score
    it stopped on the old-scale runs with an uncaught ValueError, and on
    z-score runs with a KeyError on <rung>__q."""
    cell = old_cell
    result = _reproduce(
        "check_metric_conventions.py",
        cell,
        "--run-dir",
        cell["runs"],
        "--interpro",
        cell["interpro"],
        "--committed-dir",
        cell["committed"],
        "--output-dir",
        tmp_path / "conventions",
        "--supra-source",
        "all",
    )

    assert result.returncode == 0, result.stderr
    assert f"Reproduced {cell['committed']}" in result.stderr
    measured = pd.read_csv(
        tmp_path / "conventions" / "metric_conventions.tsv", sep="\t"
    )
    assert set(measured["method"]) == {*LADDER_RUNS, "naive"}
    assert set(zip(measured["aspect"], measured["min_ic"])) == {
        (aspect, floor) for aspect in ("BP", "MF", "CC") for floor in (0.0, 2.0, 4.0)
    }
    committed = pd.read_csv(cell["committed"] / "ablation_metrics.tsv", sep="\t")
    keys = ["aspect", "min_ic", "method"]
    both = measured.merge(committed, on=keys, suffixes=("", "_committed"))
    assert len(both) == len(measured)
    for metric in ("f_max", "auprc", "s_min"):
        assert (both[metric] - both[f"{metric}_committed"]).abs().max() < 1e-9
    paired = pd.read_csv(
        tmp_path / "conventions" / "metric_conventions_paired.tsv", sep="\t"
    )
    assert set(paired["metric"]) == {"f_max_cafa_floor", "auprc_no_anchor"}


def test_t0_interpro_comparison_reproduces_arms_scored_on_q_from_old_scale_runs(
    tmp_path: Path, old_cell: dict[str, Path]
) -> None:
    """The three committed arms are such cells. Here the arms are one cell
    three times over, so once each reproduces its table every paired
    difference is exactly zero."""
    cell = old_cell
    arms: list[object] = []
    for arm in ("baseline", "selctrl", "t0"):
        arms += ["--arm", arm, cell["runs"], cell["interpro"], cell["committed"]]
    output = tmp_path / "comparison.tsv"
    result = _reproduce(
        "compare_t0_interpro.py",
        cell,
        *arms,
        "--cohort-interpro",
        cell["interpro"],
        "--output",
        output,
        "--supra-source",
        "all",
    )

    assert result.returncode == 0, result.stderr
    assert "Every arm reproduces its committed ablation_metrics.tsv" in result.stderr
    comparison = pd.read_csv(output, sep="\t")
    assert set(comparison["method"]) == {
        "supra_input",
        "supra_input_relative",
        "supra_input_output",
        "full",
        "naive",
    }
    assert len(comparison) == 9 * 3 * 5 * 2  # cells x contrasts x methods x metrics
    assert (comparison["observed_diff"] == 0).all()


# --------------------------------------------------------------------------- #
# The CAFA-evaluator cross-check, end to end                                   #
# --------------------------------------------------------------------------- #
BP_ROOT = "GO:0008150"
OTHER = "GO:0000004"


@pytest.fixture
def crosscheck_cell(tmp_path: Path) -> dict[str, Path]:
    """Nine identical rung runs over a cell small enough for cafaeval in
    seconds, yet with truth left at every IC floor (CHILD is carried by 1 of
    32 training proteins: 5 bits) and a top cutoff that is a hit, so the two
    AUPRC conventions give different numbers."""
    pytest.importorskip("cafaeval")
    obo = tmp_path / "go3.obo"
    terms = [
        (BP_ROOT, "biological_process", None),
        (PARENT, "biological_process", BP_ROOT),
        (CHILD, "biological_process", PARENT),
        (OTHER, "biological_process", BP_ROOT),
        ("GO:0003674", "molecular_function", None),
        ("GO:0005575", "cellular_component", None),
    ]
    obo.write_text(
        "format-version: 1.2\n"
        + "".join(
            f"\n[Term]\nid: {term}\nname: {term}\nnamespace: {namespace}\n"
            + (f"is_a: {parent}\n" if parent else "")
            for term, namespace, parent in terms
        ),
        encoding="utf-8",
    )
    training = [("T00", CHILD), *((f"T{i:02d}", OTHER) for i in range(1, 32))]
    held_out = [("P1", CHILD), ("P2", OTHER), ("P3", CHILD)]
    t0, t1 = tmp_path / "cc_t0.gaf.gz", tmp_path / "cc_t1.gaf.gz"
    for path, rows in ((t0, training), (t1, training + held_out)):
        with gzip.open(path, "wt") as handle:
            handle.write("!gaf-version: 2.2\n")
            handle.writelines(_gaf_row(p, term) + "\n" for p, term in rows)
    interpro = tmp_path / "cc_protein2ipr.dat.gz"
    with gzip.open(interpro, "wt") as handle:
        for protein in ("T00", "P1", "P3"):
            handle.write(f"{protein}\tIPR_A\tA\tPF00001\t10\t100\n")
        for protein in (*(f"T{i:02d}" for i in range(1, 32)), "P2", "P3"):
            handle.write(f"{protein}\tIPR_B\tB\tPF00002\t120\t200\n")

    manifest = {
        "parameters": {
            "domain_key": "interpro",
            "evidence_filter": "manual",
            "fdr_threshold": 0.01,
            **SUPRA_DEFAULTS,
        },
        "inputs": [
            {"role": "domain_annotations", "sha256": _sha256(interpro)},
            {"role": "gaf", "sha256": _sha256(t0)},
            {"role": "go_obo", "sha256": _sha256(obo)},
        ],
    }
    (tmp_path / "cc_manifests").mkdir()
    for rung in LADDER_RUNS:
        directory = tmp_path / "cc_runs" / rung
        directory.mkdir(parents=True)
        pd.DataFrame(
            [
                ("IPR_A", CHILD, 1e-3, 1e-2, 5.25),
                ("IPR_B", OTHER, 1e-4, 2e-3, 3.5),
                ("IPR_B", CHILD, 1e-2, 4e-2, 1.25),
            ],
            columns=["domain", "go_term", "p_value", "adj_p_value", "hyper_score"],
        ).to_csv(
            directory / "domain_go_associations_significant.tsv", sep="\t", index=False
        )
        pd.DataFrame(
            [
                ("IPR_A", CHILD, 1e-2, 5.25),
                ("IPR_A", PARENT, 1e-2, 5.25),
                ("IPR_B", OTHER, 2e-3, 3.5),
                ("IPR_B", CHILD, 4e-2, 1.25),
                ("IPR_B", PARENT, 4e-2, 1.25),
            ],
            columns=["domain", "go_term", "q_value", "association_score"],
        ).to_csv(
            directory / "domain_go_annotations_propagated.tsv", sep="\t", index=False
        )
        for path in (
            directory / "run_manifest_go.json",
            tmp_path / "cc_manifests" / f"{rung}.json",
        ):
            path.write_text(json.dumps(manifest), encoding="utf-8")
    return {
        "t0": t0,
        "t1": t1,
        "interpro": interpro,
        "obo": obo,
        "runs": tmp_path / "cc_runs",
        "manifests": tmp_path / "cc_manifests",
    }


def _crosscheck(
    cell: dict[str, Path], committed: Path, output: Path, *extra: object
) -> subprocess.CompletedProcess[str]:
    return _run(
        "check_evaluator_cafaeval.py",
        "--t0-gaf",
        cell["t0"],
        "--t1-gaf",
        cell["t1"],
        "--run-dir",
        cell["runs"],
        "--interpro",
        cell["interpro"],
        "--go-ontology",
        cell["obo"],
        "--manifest-dir",
        cell["manifests"],
        "--work-dir",
        output.parent / "cafa_work",
        "--committed-metrics",
        committed,
        "--output",
        output,
        "--workers",
        2,
        "--threads",
        1,
        *extra,
    )


BEFORE_2026_10_15 = ("--min-tau", 0, "--anchor-origin")


@pytest.mark.parametrize("score", ["h", "q"])
def test_cafaeval_cross_check_reproduces_a_table_ablation_writes_today(
    tmp_path: Path, crosscheck_cell: dict[str, Path], score: str
) -> None:
    """With no convention option: it used to score every table under the
    pre-2026-10-15 conventions, which no table written today reproduces."""
    cell = crosscheck_cell
    written = _run(
        "ablation.py",
        "--t0-gaf",
        cell["t0"],
        "--t1-gaf",
        cell["t1"],
        "--run-dir",
        cell["runs"],
        "--interpro",
        cell["interpro"],
        "--go-ontology",
        cell["obo"],
        "--n-bootstrap",
        2,
        "--n-permutations",
        0,
        "--output-dir",
        tmp_path / "eval",
        "--score",
        score,
    )
    assert written.returncode == 0, written.stderr
    committed = tmp_path / "eval" / "ablation_metrics.tsv"
    output = tmp_path / "crosscheck.tsv"

    checked = _crosscheck(cell, committed, output, "--score", score)

    assert checked.returncode == 0, checked.stderr
    assert f"cells reproduce {committed}" in checked.stderr
    crosscheck = pd.read_csv(output, sep="\t")
    assert set(crosscheck["method"]) == set(pd.read_csv(committed, sep="\t")["method"])
    assert set(crosscheck["min_ic"]) == {0.0, 2.0, 4.0}
    assert (crosscheck["truth_mismatch"] == 0).all()
    assert (crosscheck["prediction_mismatch"] == 0).all()
    assert crosscheck["curve_max_abs_diff"].max() < 1e-9

    # Under the old conventions the same table is not reproduced, and the
    # refusal says which conventions were tried.
    output.unlink()
    old = _crosscheck(cell, committed, output, "--score", score, *BEFORE_2026_10_15)
    assert old.returncode == 1
    assert "!= committed" in old.stderr
    assert "--min-tau 0 --anchor-origin" in old.stderr
    assert not output.exists()


def test_cafaeval_cross_check_still_reproduces_a_table_scored_before_2026_10_15(
    tmp_path: Path, crosscheck_cell: dict[str, Path]
) -> None:
    """A table scored on -log10(q) under ``min_tau=0, anchor_origin=True`` —
    the call the cross-check made unconditionally before it had the options —
    passes with them and is refused without."""
    abl = _validation_module("ablation")
    cell = crosscheck_cell
    inputs = abl.load_benchmark_inputs(
        cell["t0"], cell["t1"], cell["interpro"], cell["obo"], "interpro", "manual"
    )
    methods, _, _ = abl.build_methods(cell["runs"], inputs, score="q")
    rows = []
    for name, preds in methods.items():
        pred_a = abl.tb.restrict_to_aspect(preds, "BP", inputs.term_aspect)
        for min_ic in (0.0, 2.0, 4.0):
            truth_f, pred_f, taus = abl.floor_cell(
                inputs.benchmark["BP"], pred_a, inputs.ic, min_ic
            )
            panel = abl.rs.build_panel(pred_f, truth_f, inputs.ic, taus)
            scored = abl.rs.panel_metrics(panel, min_tau=0.0, anchor_origin=True)
            rows.append({"aspect": "BP", "min_ic": min_ic, "method": name, **scored})
    committed = tmp_path / "ablation_metrics.tsv"
    pd.DataFrame(rows).to_csv(committed, sep="\t", index=False)
    output = tmp_path / "crosscheck.tsv"

    matching = _crosscheck(cell, committed, output, "--score", "q", *BEFORE_2026_10_15)

    assert matching.returncode == 0, matching.stderr
    crosscheck = pd.read_csv(output, sep="\t").set_index(["method", "min_ic"])
    # *_ours are the table's own numbers, under its own conventions.
    for row in rows:
        ours = crosscheck.loc[(row["method"], row["min_ic"])]
        assert ours["auprc_ours"] == pytest.approx(row["auprc"], abs=1e-12)
        assert ours["f_max_ours"] == pytest.approx(row["f_max"], abs=1e-12)
    # The anchor is in ours and not in cafaeval's: the documented AUPRC gap.
    assert (crosscheck["auprc_diff"] < 0).any()

    output.unlink()
    todays_conventions = _crosscheck(cell, committed, output, "--score", "q")
    assert todays_conventions.returncode == 1
    assert "!= committed" in todays_conventions.stderr
    assert not output.exists()
