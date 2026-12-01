"""The runner records the inputs the selected ontology actually declares.

These tests exist because the manifest's value is entirely in it being complete:
a per-ontology ``if/elif`` would silently omit inputs for the ontologies nobody
remembered to add. ``start_run_manifest`` instead reads ``needs`` /
``hierarchy_needs`` off the registry entry, so this checks that contract for a
hierarchy-carrying ontology (GO), a hierarchy-free one (EC), and one that lists
the same file in both roles (subcellular).
"""

import argparse
import json
from pathlib import Path

import pytest

import run_dcgo_human
from run_dcgo_human import build_ontology_paths, start_run_manifest
from src.ontology_registry import ONTOLOGIES, get_ontology
from src.run_manifest import H_SCORE_HYPERGEOMETRIC_Z


@pytest.fixture
def fake_inputs(tmp_path):
    """A stand-in file for every path the runner can resolve.

    The key set comes from ``build_ontology_paths`` rather than a copy kept
    here. A hand-maintained copy went stale the first time an ontology was
    added (``doid``): the guard below then failed for a registry entry that was
    wired up correctly, which invites fixing the fixture instead of the runner —
    the opposite of what the guard is for.
    """
    template = build_ontology_paths(make_args(tmp_path))
    paths = {}
    for name, path in template.items():
        stand_in = tmp_path / Path(path).name
        stand_in.write_text(f"contents of {name}\n", encoding="utf-8")
        paths[name] = stand_in
    return paths


def make_args(tmp_path, **overrides):
    defaults = dict(
        species="human",
        ontology="go",
        evidence_filter="manual",
        fdr_threshold=0.01,
        min_support=0,
        min_ic=0.0,
        enable_true_path=False,
        enable_relative_inference=False,
        propagate_annotations=False,
        enable_supra_domains=True,
        supra_mode="bag",
        supra_source="pfam",
        supra_duplicates="drop",
        num_cores=4,
        batch_size=50000,
        output_dir=tmp_path / "out",
        # The path options `build_ontology_paths` reads. Values are irrelevant
        # (the fixture substitutes stand-ins by basename); the *names* are the
        # point — renaming an option without updating this raises AttributeError
        # here, which is the drift signal we want.
        go_ontology=Path("data/raw/go_ontology/go-basic.obo"),
        enzyme_dat=Path("data/raw/enzyme/enzyme.dat"),
        uniprot_dat=Path("data/raw/uniprot_sprot_dat/uniprot_sprot.dat.gz"),
        reactome_relations=Path("data/raw/reactome_relations/rel.txt"),
        keyword_list=Path("data/raw/uniprot_keywlist/keywlist.txt"),
        subcell=Path("data/raw/uniprot_subcell/subcell.txt"),
        chebi_obo=Path("data/raw/chebi/chebi_lite.obo"),
        doid_obo=Path("data/raw/disease_ontology/doid.obo"),
        mondo_obo=Path("data/raw/mondo/mondo.obo"),
        hpo_genes_to_phenotype=Path("data/raw/hpo/genes_to_phenotype.txt"),
        hpo_obo=Path("data/raw/hpo/hp.obo"),
        gwas_associations=Path(
            "data/raw/gwas_catalog/gwas-catalog-associations_ontology-annotated-full.zip"
        ),
        efo_obo=Path("data/raw/efo/efo.obo"),
        hpa_single_cell=Path("data/raw/hpa/rna_single_cell_type.tsv.zip"),
        civic_evidence=Path("data/raw/civic/nightly-ClinicalEvidenceSummaries.tsv"),
        ncit_obo=Path("data/raw/ncit/ncit.obo"),
        oncotree_json=Path("data/raw/oncotree/oncotree_tumortypes.json"),
        syngo_zip=Path("data/raw/syngo/syngo1.3_complete_data.zip"),
        mgi_genepheno=Path("data/raw/mgi_reports/MGI_GenePheno.rpt"),
        mgi_marker_swissprot=Path("data/raw/mgi_reports/MRK_SwissProt_TrEMBL.rpt"),
        mp_obo=Path("data/raw/mp_ontology/mp.obo"),
        wb_phenotype=Path("data/raw/wormbase/phenotype_association.WS298.wb.gz"),
        wb_anatomy=Path("data/raw/wormbase/anatomy_association.WS298.wb.gz"),
        worm_idmapping=Path("data/raw/uniprot_idmapping/CAEEL_6239_idmapping.dat.gz"),
        wbphenotype_obo=Path("data/raw/wormbase_ontology/wbphenotype.obo"),
        wbbt_obo=Path("data/raw/wormbase_ontology/wbbt.obo"),
        zfin_phenotype=Path("data/raw/zfin/phenoGeneCleanData_fish.txt"),
        zfin_uniprot=Path("data/raw/zfin/uniprot.txt"),
        zfa_obo=Path("data/raw/zfin_ontology/zfa.obo"),
        fb_genotype_phenotype=Path(
            "data/raw/flybase/genotype_phenotype_data_fb_2026_02.tsv.gz"
        ),
        fbal_to_fbgn=Path("data/raw/flybase/fbal_to_fbgn_fb_2026_02.tsv.gz"),
        fbgn_uniprot=Path("data/raw/flybase/fbgn_NAseq_Uniprot_fb_2026_02.tsv.gz"),
        fbbt_obo=Path("data/raw/flybase_ontology/fbbt.obo"),
        fbcv_obo=Path("data/raw/flybase_ontology/fbcv.obo"),
    )
    defaults.update(overrides)
    return argparse.Namespace(**defaults)


def run_manifest_json(tmp_path, fake_inputs, **overrides):
    interpro = tmp_path / "protein2ipr_human.dat.gz"
    interpro.write_text("domains\n", encoding="utf-8")
    args = make_args(tmp_path, **overrides)
    entry = get_ontology(args.ontology)
    manifest = start_run_manifest(
        args,
        ontology_entry=entry,
        ontology_label=args.ontology,
        ontology_paths=fake_inputs,
        interpro_file=interpro,
    )
    return manifest, json.loads(manifest.path.read_text(encoding="utf-8"))


def test_go_run_records_the_gaf_and_nothing_else_without_true_path(
    tmp_path, fake_inputs
):
    manifest, data = run_manifest_json(tmp_path, fake_inputs, ontology="go")

    assert manifest.path.name == "run_manifest_go.json"
    assert data["status"] == "running"
    assert [record["role"] for record in data["inputs"]] == [
        "domain_annotations",
        "gaf",
    ]
    assert all(record["sha256"] for record in data["inputs"])
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == []
    assert data["analysis"]["ontology"]["supports_true_path"] is True


def test_go_run_with_true_path_records_the_ontology_file(tmp_path, fake_inputs):
    _, data = run_manifest_json(
        tmp_path, fake_inputs, ontology="go", enable_true_path=True
    )

    roles = [record["role"] for record in data["inputs"]]
    assert roles == ["domain_annotations", "gaf", "go_obo"]
    obo = next(record for record in data["inputs"] if record["role"] == "go_obo")
    assert obo["path"] == str(fake_inputs["go_obo"])
    assert obo["sha256"]
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == ["go_obo"]
    assert data["analysis"]["ontology"]["true_path_enabled"] is True
    # Propagation no longer implies the parental-background filter: the two are
    # separate flags, so the manifest names only the stage this one describes.
    assert data["analysis"]["ontology"]["propagation"] == "go_dag"
    # The edge-type policy is part of provenance: pre-#67 artifacts were
    # propagated over a DAG that included the regulates family, and the
    # presence of this key is what distinguishes the eras.
    assert data["analysis"]["ontology"]["propagation_relations"] == [
        "is_a",
        "part_of",
    ]
    assert data["analysis"]["ontology"]["relative_inference_enabled"] is False


def test_relative_inference_is_recorded_and_pulls_in_the_obo(tmp_path, fake_inputs):
    """The filter reads the GO DAG too, so it alone makes the OBO an input."""
    _, data = run_manifest_json(
        tmp_path, fake_inputs, ontology="go", enable_relative_inference=True
    )

    assert [record["role"] for record in data["inputs"]] == [
        "domain_annotations",
        "gaf",
        "go_obo",
    ]
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == ["go_obo"]
    assert data["analysis"]["ontology"]["relative_inference_enabled"] is True
    assert data["analysis"]["ontology"]["true_path_enabled"] is False


def test_ec_run_records_enzyme_dat_and_an_implicit_hierarchy(tmp_path, fake_inputs):
    _, data = run_manifest_json(
        tmp_path, fake_inputs, ontology="ec", enable_true_path=True
    )

    assert [record["role"] for record in data["inputs"]] == [
        "domain_annotations",
        "enzyme_dat",
    ]
    # EC's hierarchy is implicit in the numbering, so there is no extra input.
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == []
    assert data["analysis"]["ontology"]["propagation"] == "ancestor_closure"
    # Registry closures declare their edges in their loaders, not here.
    assert data["analysis"]["ontology"]["propagation_relations"] is None


def test_an_input_used_for_both_roles_is_recorded_once(tmp_path, fake_inputs):
    """`subcellular` declares subcell.txt as annotation *and* hierarchy input."""
    _, data = run_manifest_json(
        tmp_path, fake_inputs, ontology="subcellular", enable_true_path=True
    )

    assert [record["role"] for record in data["inputs"]] == [
        "domain_annotations",
        "uniprot_dat",
        "subcell",
    ]
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == ["subcell"]


def test_every_registered_ontology_can_be_recorded(tmp_path, fake_inputs):
    """No registered ontology may declare an input the runner cannot resolve."""
    for key, entry in ONTOLOGIES.items():
        declared = set(entry.needs) | set(entry.hierarchy_needs)
        assert declared <= set(fake_inputs), (
            f"--ontology {key} declares input(s) {declared - set(fake_inputs)} "
            "that run_dcgo_human.py does not resolve into ontology_paths"
        )


def test_thresholds_are_recorded(tmp_path, fake_inputs):
    _, data = run_manifest_json(tmp_path, fake_inputs, fdr_threshold=0.05)

    thresholds = data["analysis"]["thresholds"]
    assert thresholds["fdr_threshold"] == 0.05
    assert thresholds["evidence_filter"] == "manual"
    # Single domains and supra-domains are corrected as separate families.
    assert thresholds["fdr_families"] == ["single", "supra"]
    # No support filter unless --min-support is given.
    assert thresholds["min_proteins_per_association"] is None
    # No IC floor unless --min-ic is given; a bare run's ic column is estimated
    # from the direct (unpropagated) map, and the manifest says so.
    assert thresholds["min_ic"] is None
    assert thresholds["ic_source"] == "direct"
    assert thresholds["max_supra_domain_length"] == 3
    assert thresholds["fisher_alternative"] == "greater"
    # Every parameter of the invocation is preserved verbatim as well.
    assert data["parameters"]["fdr_threshold"] == 0.05
    assert data["parameters"]["output_dir"] == str(tmp_path / "out")


def test_ic_floor_is_recorded_and_pulls_in_the_hierarchy(tmp_path, fake_inputs):
    """--min-ic alone reads the hierarchy: its frequencies must be propagated.

    An unpropagated P(t) inflates mid-level IC, so a floored run estimates IC
    from the propagated map even when --propagate-annotations is off — which
    makes the OBO an input worth hashing, and the source worth recording.
    """
    _, data = run_manifest_json(tmp_path, fake_inputs, ontology="go", min_ic=2.0)

    thresholds = data["analysis"]["thresholds"]
    assert thresholds["min_ic"] == 2.0
    assert thresholds["ic_source"] == "propagated"
    assert [record["role"] for record in data["inputs"]] == [
        "domain_annotations",
        "gaf",
        "go_obo",
    ]
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == ["go_obo"]


def test_ic_source_is_direct_for_a_flat_vocabulary_even_with_a_floor(
    tmp_path, fake_inputs
):
    """No hierarchy → the direct map is the propagated map; the floor still runs."""
    _, data = run_manifest_json(tmp_path, fake_inputs, ontology="disease", min_ic=1.0)

    thresholds = data["analysis"]["thresholds"]
    assert thresholds["min_ic"] == 1.0
    assert thresholds["ic_source"] == "direct"
    # A flat vocabulary has no hierarchy inputs for the floor to pull in.
    assert data["analysis"]["ontology"]["hierarchy_inputs"] == []


def test_hierarchy_stage_flags_make_the_ic_source_propagated(tmp_path, fake_inputs):
    """Any hierarchy-engaging run estimates the ic column from the propagated map."""
    _, data = run_manifest_json(
        tmp_path, fake_inputs, ontology="go", enable_relative_inference=True
    )
    assert data["analysis"]["thresholds"]["ic_source"] == "propagated"
    assert data["analysis"]["thresholds"]["min_ic"] is None


UPSTREAM = {
    "gaf": "https://example.org/goa_human.gaf.gz",
    "interpro_mappings": "https://example.org/protein2ipr.dat.gz",
}


def test_default_inputs_are_labelled_with_their_upstream_source(
    tmp_path, fake_inputs, monkeypatch
):
    monkeypatch.setattr(run_dcgo_human, "input_source_urls", lambda _: dict(UPSTREAM))
    _, data = run_manifest_json(tmp_path, fake_inputs)

    by_role = {record["role"]: record for record in data["inputs"]}
    assert by_role["gaf"]["source_url"] == UPSTREAM["gaf"]
    assert (
        by_role["domain_annotations"]["derived_from"] == UPSTREAM["interpro_mappings"]
    )


def test_overridden_inputs_are_hashed_without_the_species_url(
    tmp_path, fake_inputs, monkeypatch
):
    """An archived GAF is not the file at the current-release URL; say nothing
    rather than the wrong thing. The hash still identifies the bytes."""
    monkeypatch.setattr(run_dcgo_human, "input_source_urls", lambda _: dict(UPSTREAM))
    interpro = tmp_path / "protein2ipr_t0.dat.gz"
    _, data = run_manifest_json(
        tmp_path, fake_inputs, gaf=fake_inputs["gaf"], interpro=interpro
    )

    by_role = {record["role"]: record for record in data["inputs"]}
    assert "source_url" not in by_role["gaf"]
    assert "derived_from" not in by_role["domain_annotations"]
    assert by_role["gaf"]["sha256"] and by_role["domain_annotations"]["sha256"]
    assert data["parameters"]["gaf"] == str(fake_inputs["gaf"])
    assert data["parameters"]["interpro"] == str(interpro)


class TestConfigurationNameIsRecorded:
    """analysis.configuration names the mix of the three hierarchy stages."""

    def test_the_no_flag_run_is_overall_test(self, tmp_path, fake_inputs):
        _, data = run_manifest_json(tmp_path, fake_inputs)
        assert data["analysis"]["configuration"] == "overall-test"

    def test_all_three_stages_are_the_paper_model(self, tmp_path, fake_inputs):
        _, data = run_manifest_json(
            tmp_path,
            fake_inputs,
            propagate_annotations=True,
            enable_relative_inference=True,
            enable_true_path=True,
        )
        assert data["analysis"]["configuration"] == "paper-model"
        # The name summarises the per-stage records; it does not replace them.
        assert data["analysis"]["thresholds"]["input_annotations_propagated"] is True
        assert data["analysis"]["ontology"]["relative_inference_enabled"] is True
        assert data["analysis"]["ontology"]["true_path_enabled"] is True

    def test_a_partial_mix_is_custom(self, tmp_path, fake_inputs):
        _, data = run_manifest_json(
            tmp_path,
            fake_inputs,
            enable_relative_inference=True,
            enable_true_path=True,
        )
        assert data["analysis"]["configuration"] == "custom"

    def test_the_ic_floor_does_not_change_the_name(self, tmp_path, fake_inputs):
        _, data = run_manifest_json(tmp_path, fake_inputs, min_ic=1.0)
        assert data["analysis"]["configuration"] == "overall-test"
        assert data["analysis"]["thresholds"]["min_ic"] == 1.0


class TestHScoreScaleIsRecorded:
    """analysis.h_score says what the exported h-score columns hold."""

    @pytest.mark.parametrize("ontology", ["go", "ec"])
    def test_every_run_records_the_hypergeometric_z_score(
        self, tmp_path, fake_inputs, ontology
    ):
        _, data = run_manifest_json(tmp_path, fake_inputs, ontology=ontology)
        assert data["analysis"]["h_score"] == "hypergeometric_z"
        assert data["analysis"]["h_score"] == H_SCORE_HYPERGEOMETRIC_Z

    def test_it_is_not_a_parameter(self, tmp_path, fake_inputs):
        """The reuse rule reads ``command`` and ``parameters``
        (same_command, parameter_mismatches); the field is under ``analysis``
        and adds nothing to either."""
        _, data = run_manifest_json(tmp_path, fake_inputs)
        assert "h_score" not in data["parameters"]


class TestParsedCommandLinesReachTheManifest:
    """From argv, through the real parser, to the manifest on disk."""

    def _manifest_for(self, tmp_path, fake_inputs, argv):
        interpro = tmp_path / "protein2ipr_human.dat.gz"
        interpro.write_text("domains\n", encoding="utf-8")
        args, _ = run_dcgo_human.parse_arguments(
            ["--output-dir", str(tmp_path / "out"), *argv]
        )
        manifest = start_run_manifest(
            args,
            ontology_entry=get_ontology(args.ontology),
            ontology_label=args.ontology,
            ontology_paths=fake_inputs,
            interpro_file=interpro,
        )
        return args, json.loads(manifest.path.read_text(encoding="utf-8"))

    def test_supra_mode_defaults_to_bag_and_is_recorded(self, tmp_path, fake_inputs):
        args, data = self._manifest_for(tmp_path, fake_inputs, [])
        assert args.supra_mode == "bag"
        assert data["parameters"]["supra_mode"] == "bag"
        assert data["analysis"]["thresholds"]["supra_mode"] == "bag"
        assert data["analysis"]["configuration"] == "overall-test"
        assert data["parameters"]["paper_model"] is False

    def test_a_chosen_supra_mode_is_recorded(self, tmp_path, fake_inputs):
        _, data = self._manifest_for(
            tmp_path, fake_inputs, ["--supra-mode", "contiguous"]
        )
        assert data["parameters"]["supra_mode"] == "contiguous"
        assert data["analysis"]["thresholds"]["supra_mode"] == "contiguous"

    def test_the_supra_source_and_duplicate_rules_default_and_are_recorded(
        self, tmp_path, fake_inputs
    ):
        """Next to supra_mode, in both places a reader looks."""
        args, data = self._manifest_for(tmp_path, fake_inputs, [])
        assert (args.supra_source, args.supra_duplicates) == ("pfam", "drop")
        for section in (data["parameters"], data["analysis"]["thresholds"]):
            assert section["supra_source"] == "pfam"
            assert section["supra_duplicates"] == "drop"

    def test_the_previous_behaviour_is_recorded_when_asked_for(
        self, tmp_path, fake_inputs
    ):
        _, data = self._manifest_for(
            tmp_path,
            fake_inputs,
            ["--supra-source", "all", "--supra-duplicates", "keep"],
        )
        for section in (data["parameters"], data["analysis"]["thresholds"]):
            assert section["supra_source"] == "all"
            assert section["supra_duplicates"] == "keep"

    @pytest.mark.parametrize("domain_key", ["ssf", "pfam"])
    @pytest.mark.parametrize("asked", [[], ["--supra-source", "pfam"]])
    def test_under_a_signature_key_the_source_in_force_is_recorded(
        self, tmp_path, fake_inputs, domain_key, asked
    ):
        """The source rule does not apply there: every match takes part, and
        that — not the option's default — is what the manifest says. The
        duplicate rule applies under every key."""
        args, data = self._manifest_for(
            tmp_path, fake_inputs, ["--domain-key", domain_key, *asked]
        )
        assert args.supra_source == "all"
        for section in (data["parameters"], data["analysis"]["thresholds"]):
            assert section["supra_source"] == "all"
            assert section["supra_duplicates"] == "drop"

    def test_a_manifest_of_today_is_not_mistaken_for_an_older_run(
        self, tmp_path, fake_inputs
    ):
        from src.run_manifest import parameter_mismatches

        _, data = self._manifest_for(tmp_path, fake_inputs, [])
        path = tmp_path / "out" / "run_manifest_go.json"
        today = {
            "supra_mode": "bag",
            "supra_source": "pfam",
            "supra_duplicates": "drop",
        }
        assert parameter_mismatches(path, today) == []
        assert parameter_mismatches(path, {"supra_source": "all"}) == [
            "run supra_source=pfam, evaluator all"
        ]

    def test_paper_model_records_the_name_and_the_effective_stage_flags(
        self, tmp_path, fake_inputs
    ):
        """Readers of ``parameters`` see the stages, however they were spelled."""
        _, data = self._manifest_for(tmp_path, fake_inputs, ["--paper-model"])
        assert data["analysis"]["configuration"] == "paper-model"
        params = data["parameters"]
        assert params["paper_model"] is True
        assert params["propagate_annotations"] is True
        assert params["enable_relative_inference"] is True
        assert params["enable_true_path"] is True
        assert data["analysis"]["ontology"]["hierarchy_inputs"] == ["go_obo"]
