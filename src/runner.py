"""Species- and ontology-generic public runner boundary.

The root :mod:`run_dcgo_human` module remains the implementation and script
compatibility entry point while orchestration stages move here incrementally.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from src.domain_annotation_parser import effective_supra_source
from src.ontology_registry import OntologyEntry, get_ontology, missing_inputs
from src.run_manifest import parameter_mismatches, same_command

#: The named run configurations. A name is a function of the three hierarchy
#: stages only: input propagation (``--propagate-annotations``), the relative
#: test (``--enable-relative-inference``) and output propagation
#: (``--enable-true-path``). ``--min-ic`` is a reporting floor and belongs to
#: no name. "baseline" is deliberately not one of them: the validation documents
#: use that word for the CAFA naive predictor.
OVERALL_TEST = "overall-test"
PAPER_MODEL = "paper-model"
CUSTOM = "custom"

#: What each configuration name means, in the words the help, the run log and
#: the documents share.
CONFIGURATION_DESCRIPTIONS = {
    OVERALL_TEST: (
        "the overall Fisher test alone: no input propagation, no relative "
        "test, no output propagation"
    ),
    PAPER_MODEL: (
        "the Fang & Gough 2013 model: input propagation, relative test and "
        "output propagation"
    ),
    CUSTOM: (
        "some, but not all, of input propagation, relative test and output propagation"
    ),
}

#: The options ``--paper-model`` turns on, and that together define it.
PAPER_MODEL_FLAGS = (
    "--propagate-annotations",
    "--enable-relative-inference",
    "--enable-true-path",
)


def configuration_name(
    *,
    propagate_annotations: bool,
    enable_relative_inference: bool,
    enable_true_path: bool,
) -> str:
    """Name a run by which of the three hierarchy stages are on.

    The single authority for the name: the help, the run log, the run manifest
    and the production-matrix labels all call this.
    """
    stages = (propagate_annotations, enable_relative_inference, enable_true_path)
    if all(stages):
        return PAPER_MODEL
    if not any(stages):
        return OVERALL_TEST
    return CUSTOM


@dataclass(frozen=True, slots=True)
class RunRequest:
    """Typed, growing subset of options consumed by extracted run stages."""

    species: str
    ontology: str
    domain_key: str
    evidence_filter: str
    output_dir: Path
    fdr_threshold: float
    min_support: int
    min_ic: float
    enable_true_path: bool
    enable_relative_inference: bool
    propagate_annotations: bool
    enable_supra_domains: bool
    #: ``--supra-mode``, ``--supra-source`` (the rule in force: ``all`` under a
    #: signature key) and ``--supra-duplicates``.
    supra_mode: str
    supra_source: str
    supra_duplicates: str
    xref_db: str | None
    #: ``--gaf`` / ``--interpro``; ``None`` means the species' default file.
    gaf: Path | None
    interpro: Path | None
    go_ontology: Path
    enzyme_dat: Path
    uniprot_dat: Path
    reactome_relations: Path
    keyword_list: Path
    subcell: Path
    chebi_obo: Path
    doid_obo: Path
    mondo_obo: Path
    hpo_g2p: Path
    hpo_obo: Path
    gwas_associations: Path
    efo_obo: Path
    hpa_single_cell: Path
    civic_evidence: Path
    ncit_obo: Path
    oncotree_json: Path
    syngo_zip: Path
    mgi_genepheno: Path
    mgi_marker_swissprot: Path
    mp_obo: Path
    wb_phenotype: Path
    wb_anatomy: Path
    worm_idmapping: Path
    wbphenotype_obo: Path
    wbbt_obo: Path
    zfin_phenotype: Path
    zfin_uniprot: Path
    zfa_obo: Path
    fb_genotype_phenotype: Path
    fbal_to_fbgn: Path
    fbgn_uniprot: Path
    fbbt_obo: Path
    fbcv_obo: Path

    @property
    def engages_hierarchy(self) -> bool:
        """Whether any stage of this run reads the ontology's hierarchy.

        True for input-map propagation (``--propagate-annotations``), either
        Stage 5.5/4.5 hierarchy stage (``--enable-true-path``,
        ``--enable-relative-inference``), and the ``--min-ic`` floor, whose
        frequencies are estimated over the propagated map. The single
        authority for "this run needs the hierarchy inputs": input
        resolution, the manifest's hierarchy_inputs record, and the ic_source
        decision all read this predicate.
        """
        return (
            self.propagate_annotations
            or self.enable_true_path
            or self.enable_relative_inference
            or self.min_ic > 0
        )

    @property
    def configuration(self) -> str:
        """This run's configuration name — see :func:`configuration_name`."""
        return configuration_name(
            propagate_annotations=self.propagate_annotations,
            enable_relative_inference=self.enable_relative_inference,
            enable_true_path=self.enable_true_path,
        )

    @property
    def supra_settings(self) -> dict[str, str]:
        """How this run forms and selects supra-domains, by parameter name.

        The three settings that decide which combinations exist as features.
        A finished run is the run this request would make only if its manifest
        records the same three (``src.run_manifest.parameter_mismatches``): a
        default among them has changed without the command line changing.
        """
        return {
            "supra_mode": self.supra_mode,
            "supra_source": self.supra_source,
            "supra_duplicates": self.supra_duplicates,
        }

    @classmethod
    def from_namespace(cls, args: argparse.Namespace) -> "RunRequest":
        """Translate the compatibility parser's namespace into generic names."""
        return cls(
            species=args.species,
            ontology=args.ontology,
            domain_key=getattr(args, "domain_key", "interpro"),
            evidence_filter=args.evidence_filter,
            output_dir=args.output_dir,
            fdr_threshold=args.fdr_threshold,
            min_support=args.min_support,
            min_ic=getattr(args, "min_ic", 0.0),
            enable_true_path=args.enable_true_path,
            enable_relative_inference=getattr(args, "enable_relative_inference", False),
            propagate_annotations=getattr(args, "propagate_annotations", False),
            enable_supra_domains=args.enable_supra_domains,
            supra_mode=getattr(args, "supra_mode", "bag"),
            supra_source=effective_supra_source(
                getattr(args, "domain_key", "interpro"),
                getattr(args, "supra_source", "pfam"),
            ),
            supra_duplicates=getattr(args, "supra_duplicates", "drop"),
            xref_db=getattr(args, "xref_db", None),
            gaf=getattr(args, "gaf", None),
            interpro=getattr(args, "interpro", None),
            go_ontology=args.go_ontology,
            enzyme_dat=args.enzyme_dat,
            uniprot_dat=args.uniprot_dat,
            reactome_relations=args.reactome_relations,
            keyword_list=args.keyword_list,
            subcell=args.subcell,
            chebi_obo=args.chebi_obo,
            doid_obo=args.doid_obo,
            mondo_obo=args.mondo_obo,
            hpo_g2p=args.hpo_genes_to_phenotype,
            hpo_obo=args.hpo_obo,
            gwas_associations=args.gwas_associations,
            efo_obo=args.efo_obo,
            hpa_single_cell=args.hpa_single_cell,
            civic_evidence=args.civic_evidence,
            ncit_obo=args.ncit_obo,
            oncotree_json=args.oncotree_json,
            syngo_zip=args.syngo_zip,
            mgi_genepheno=args.mgi_genepheno,
            mgi_marker_swissprot=args.mgi_marker_swissprot,
            mp_obo=args.mp_obo,
            wb_phenotype=args.wb_phenotype,
            wb_anatomy=args.wb_anatomy,
            worm_idmapping=args.worm_idmapping,
            wbphenotype_obo=args.wbphenotype_obo,
            wbbt_obo=args.wbbt_obo,
            zfin_phenotype=args.zfin_phenotype,
            zfin_uniprot=args.zfin_uniprot,
            zfa_obo=args.zfa_obo,
            fb_genotype_phenotype=args.fb_genotype_phenotype,
            fbal_to_fbgn=args.fbal_to_fbgn,
            fbgn_uniprot=args.fbgn_uniprot,
            fbbt_obo=args.fbbt_obo,
            fbcv_obo=args.fbcv_obo,
        )

    @property
    def interpro_file(self) -> Path:
        """The protein2ipr file that defines the domain architectures."""
        return self.interpro or Path(f"data/interim/protein2ipr_{self.species}.dat.gz")

    def ontology_paths(self) -> dict[str, Path]:
        """Return every registry-addressable ontology input path."""
        return {
            "gaf": self.gaf
            or Path(f"data/raw/goa_annotations/goa_{self.species}.gaf.gz"),
            "go_obo": self.go_ontology,
            "enzyme_dat": self.enzyme_dat,
            "uniprot_dat": self.uniprot_dat,
            "reactome_relations": self.reactome_relations,
            "keywlist": self.keyword_list,
            "subcell": self.subcell,
            "chebi_obo": self.chebi_obo,
            "doid_obo": self.doid_obo,
            "mondo_obo": self.mondo_obo,
            "hpo_g2p": self.hpo_g2p,
            "hpo_obo": self.hpo_obo,
            "gwas_associations": self.gwas_associations,
            "efo_obo": self.efo_obo,
            "hpa_single_cell": self.hpa_single_cell,
            "civic_evidence": self.civic_evidence,
            "ncit_obo": self.ncit_obo,
            "oncotree_json": self.oncotree_json,
            "syngo_zip": self.syngo_zip,
            "mgi_genepheno": self.mgi_genepheno,
            "mgi_marker_swissprot": self.mgi_marker_swissprot,
            "mp_obo": self.mp_obo,
            "wb_phenotype": self.wb_phenotype,
            "wb_anatomy": self.wb_anatomy,
            "worm_idmapping": self.worm_idmapping,
            "wbphenotype_obo": self.wbphenotype_obo,
            "wbbt_obo": self.wbbt_obo,
            "zfin_phenotype": self.zfin_phenotype,
            "zfin_uniprot": self.zfin_uniprot,
            "zfa_obo": self.zfa_obo,
            "fb_genotype_phenotype": self.fb_genotype_phenotype,
            "fbal_to_fbgn": self.fbal_to_fbgn,
            "fbgn_uniprot": self.fbgn_uniprot,
            "fbbt_obo": self.fbbt_obo,
            "fbcv_obo": self.fbcv_obo,
        }


@dataclass(frozen=True, slots=True)
class InputResolution:
    """Registry identity and validated paths needed before expensive stages."""

    ontology_entry: OntologyEntry
    ontology_label: str
    ontology_paths: dict[str, Path]
    interpro_file: Path
    true_path_unsupported: bool
    missing_inputs: tuple[str, ...]


def resolve_inputs(request: RunRequest) -> InputResolution:
    """Resolve the ontology registry entry and all inputs for *request*."""
    entry = get_ontology(request.ontology)
    paths = request.ontology_paths()
    return InputResolution(
        ontology_entry=entry,
        ontology_label=(
            request.xref_db.lower()
            if request.ontology == "xref" and request.xref_db
            else request.ontology
        ),
        ontology_paths=paths,
        interpro_file=request.interpro_file,
        true_path_unsupported=(
            request.enable_true_path and not entry.supports_true_path
        ),
        # Anything that engages the hierarchy (see RunRequest.engages_hierarchy)
        # makes the hierarchy inputs mandatory up front.
        missing_inputs=tuple(
            missing_inputs(
                entry,
                paths,
                for_hierarchy=request.engages_hierarchy,
            )
        ),
    )


def parse_run_request(argv: list[str] | None = None) -> RunRequest:
    """Parse *argv* into the stable package-facing request type."""
    from run_dcgo_human import parse_arguments

    args, _parser = parse_arguments(argv)
    return RunRequest.from_namespace(args)


def reuse_problems(manifest_path: Path, command: Sequence[str]) -> list[str]:
    """Why the finished run a manifest records is not the run ``command`` makes.

    For resumable drivers. ``command`` is the full pipeline command
    (interpreter, script, arguments). The run can be reused — the list is
    empty — only if both hold:

    * its recorded command is this one (``same_command``);
    * its supra-domain settings are the ones this command has today
      (:attr:`RunRequest.supra_settings`). The command line alone cannot show
      that: the defaults of ``--supra-source`` and ``--supra-duplicates``
      differ from what runs did before the options existed, and a manifest
      that records neither was made the old way
      (``src.run_manifest.UNRECORDED_PARAMETERS``).
    """
    problems = []
    if not same_command(manifest_path, command):
        problems.append("it records another command")
    settings = parse_run_request(list(command[2:])).supra_settings
    problems += parameter_mismatches(manifest_path, settings, reader="this run")
    return problems


def main(argv: list[str] | None = None) -> int:
    """Run domain/ontology inference for any supported species and ontology."""
    from run_dcgo_human import main as legacy_main

    return legacy_main(argv)
