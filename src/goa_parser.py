"""
GOA (Gene Ontology Annotation) file parser with evidence code filtering.

This module parses GAF (Gene Association Format) files and provides
filtering based on evidence codes to control annotation quality.

Evidence Code Categories:
- Experimental (high confidence): EXP, IDA, IPI, IMP, IGI, IEP
- Computational analysis: ISS, ISO, ISA, ISM, IGC, IBA, IBD, IKR, IRD, RCA
- Author statements: TAS, NAS
- Curator statements: IC
- No biological data: ND (root-only placeholders; only in 'all')
- Electronic annotation (automated): IEA
- High-throughput: HTP, HDA, HMP, HGI, HEP (kept by 'manual_htp', which is
  'manual' plus these five, and by 'all', which does not filter)

Author: dcGO Pipeline
"""

import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set

from loguru import logger


# Standard evidence code sets for filtering
EXPERIMENTAL_EVIDENCE = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP"}
COMPUTATIONAL_EVIDENCE = {
    "ISS",
    "ISO",
    "ISA",
    "ISM",
    "IGC",
    "IBA",
    "IBD",
    "IKR",
    "IRD",
    "RCA",
}
AUTHOR_EVIDENCE = {"TAS", "NAS"}
CURATOR_EVIDENCE = {"IC"}
# ND = "no biological data available": a placeholder on a root term recording
# that the curator looked and found nothing. It is not an annotation, so it
# is excluded from the 'manual' and 'experimental' presets and kept only by
# 'all'.
NO_DATA_EVIDENCE = {"ND"}
ELECTRONIC_EVIDENCE = {"IEA"}
# The high-throughput counterparts of the experimental codes (GO's HTP family:
# inferred from high-throughput experiment / direct assay / mutant phenotype /
# genetic interaction / expression pattern). 'manual' leaves them out.
HIGH_THROUGHPUT_EVIDENCE = {"HTP", "HDA", "HMP", "HGI", "HEP"}

# Common evidence code presets
MANUAL_EVIDENCE = (
    EXPERIMENTAL_EVIDENCE | COMPUTATIONAL_EVIDENCE | AUTHOR_EVIDENCE | CURATOR_EVIDENCE
)
NON_IEA_EVIDENCE = (
    EXPERIMENTAL_EVIDENCE | COMPUTATIONAL_EVIDENCE | AUTHOR_EVIDENCE | CURATOR_EVIDENCE
)
#: 'manual_htp': 'manual' plus the high-throughput codes (decision D7 of
#: 2026-12-21: train with and without them and compare).
MANUAL_HTP_EVIDENCE = NON_IEA_EVIDENCE | HIGH_THROUGHPUT_EVIDENCE
ALL_EVIDENCE = (
    EXPERIMENTAL_EVIDENCE
    | COMPUTATIONAL_EVIDENCE
    | AUTHOR_EVIDENCE
    | CURATOR_EVIDENCE
    | NO_DATA_EVIDENCE
    | ELECTRONIC_EVIDENCE
    | HIGH_THROUGHPUT_EVIDENCE
)

#: ``--evidence-filter`` presets: name -> the evidence codes kept (``None``:
#: no filtering). Every ``--evidence-filter`` option takes its choices from here.
EVIDENCE_PRESETS: Dict[str, Optional[frozenset]] = {
    "all": None,
    "manual": frozenset(NON_IEA_EVIDENCE),
    "manual_htp": frozenset(MANUAL_HTP_EVIDENCE),
    "experimental": frozenset(EXPERIMENTAL_EVIDENCE),
}
EVIDENCE_FILTERS = tuple(EVIDENCE_PRESETS)


def gaf_date_generated(gaf_path: Path) -> Optional[str]:
    """The ``!date-generated:`` header value of a GAF (``None``: no such line).

    Only the leading ``!`` header block is read. GOA writes the value as
    ``YYYY-MM-DD HH:MM``, so two of them compare as strings in date order.
    """
    gaf_path = Path(gaf_path)
    open_func = gzip.open if gaf_path.suffix == ".gz" else open
    with open_func(gaf_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("!"):
                break
            key, _, value = line[1:].partition(":")
            if key.strip() == "date-generated":
                return value.strip()
    return None


def has_not_qualifier(qualifier: str) -> bool:
    """True when a GAF qualifier field negates the annotation.

    GAF qualifiers are ``|``-separated tokens, and negation is the literal
    token ``NOT`` (``NOT|enables``, ``NOT|involved_in`` …). This checks for
    that exact token rather than the substring ``"NOT"``: on the GAF 2.2
    qualifier vocabulary the two are equivalent (measured on the 2026 human
    GOA: every qualifier containing "NOT" is a ``NOT|…`` composite — 0 lines
    differ), but the token check cannot be fooled by a future relation that
    merely contains those letters. Shared by the GOA parser and the WormBase
    phenotype layer, whose file is GAF too.
    """
    return "NOT" in qualifier.upper().split("|")


@dataclass
class GOAAnnotation:
    """Represents a single GO annotation from a GAF file."""

    protein_id: str
    go_term: str
    evidence_code: str
    aspect: (
        str  # P (biological process), F (molecular function), C (cellular component)
    )
    db_reference: str
    taxon_id: str

    def __post_init__(self):
        """Validate GO term format."""
        if not self.go_term.startswith("GO:"):
            raise ValueError(f"Invalid GO term format: {self.go_term}")


class GOAParser:
    """
    Parser for GOA (Gene Ontology Annotation) files in GAF format.

    Supports evidence code filtering to control annotation quality and
    aspect filtering to focus on specific GO categories.
    """

    def __init__(
        self,
        evidence_codes: Optional[Set[str]] = None,
        aspects: Optional[Set[str]] = None,
        exclude_qualifiers: bool = True,
    ):
        """
        Initialize GOA parser with filtering options.

        Args:
            evidence_codes: Set of evidence codes to include (None = all)
                           Use EXPERIMENTAL_EVIDENCE, MANUAL_EVIDENCE, etc.
            aspects: Set of GO aspects to include (None = all)
                    'P' = biological process
                    'F' = molecular function
                    'C' = cellular component
            exclude_qualifiers: Exclude annotations with qualifiers like 'NOT'
        """
        self.evidence_codes = evidence_codes
        self.aspects = aspects or {"P", "F", "C"}
        self.exclude_qualifiers = exclude_qualifiers

        self.annotations: List[GOAAnnotation] = []
        self.protein_go_map: Dict[str, Set[str]] = defaultdict(set)
        self.statistics: Dict[str, int] = defaultdict(int)

        logger.info("GOAParser initialized:")
        if evidence_codes:
            logger.info(f"  Evidence codes: {sorted(evidence_codes)}")
        else:
            logger.info("  Evidence codes: ALL")
        logger.info(f"  Aspects: {sorted(self.aspects)}")
        logger.info(f"  Exclude qualifiers: {exclude_qualifiers}")

    def parse_gaf_file(self, gaf_path: Path) -> Dict[str, Set[str]]:
        """
        Parse a GAF file and return protein-GO mappings.

        Args:
            gaf_path: Path to GAF file (can be gzipped)

        Returns:
            Dictionary mapping protein IDs to sets of GO terms
        """
        logger.info(f"Parsing GAF file: {gaf_path}")

        if not gaf_path.exists():
            raise FileNotFoundError(f"GAF file not found: {gaf_path}")

        # Determine if file is gzipped
        open_func = gzip.open if gaf_path.suffix == ".gz" else open

        line_count = 0
        with open_func(gaf_path, "rt") as f:
            for line in f:
                line_count += 1

                # Skip comments and header lines
                if line.startswith("!"):
                    continue

                # Parse GAF 2.2 format
                try:
                    fields = line.strip().split("\t")
                    if len(fields) < 15:
                        self.statistics["malformed_lines"] += 1
                        continue

                    # Extract relevant fields (GAF 2.2 format)
                    db_object_id = fields[1]
                    qualifier = fields[3]
                    go_id = fields[4]
                    db_reference = fields[5]
                    evidence_code = fields[6]
                    taxon = fields[12]
                    aspect = fields[8]

                    # Create protein ID (typically UniProt accession)
                    protein_id = db_object_id

                    # Apply filters
                    # 1. Exclude negated ('NOT') annotations if requested
                    if self.exclude_qualifiers and qualifier:
                        if has_not_qualifier(qualifier):
                            self.statistics["excluded_qualifiers"] += 1
                            continue

                    # 2. Filter by evidence code
                    if self.evidence_codes and evidence_code not in self.evidence_codes:
                        self.statistics["filtered_evidence"] += 1
                        if evidence_code in NO_DATA_EVIDENCE:
                            self.statistics["filtered_nd"] += 1
                        continue

                    # 3. Filter by aspect
                    if aspect not in self.aspects:
                        self.statistics["filtered_aspect"] += 1
                        continue

                    # Create annotation
                    annotation = GOAAnnotation(
                        protein_id=protein_id,
                        go_term=go_id,
                        evidence_code=evidence_code,
                        aspect=aspect,
                        db_reference=db_reference,
                        taxon_id=taxon,
                    )

                    self.annotations.append(annotation)
                    self.protein_go_map[protein_id].add(go_id)
                    self.statistics["accepted_annotations"] += 1
                    self.statistics[f"evidence_{evidence_code}"] += 1
                    self.statistics[f"aspect_{aspect}"] += 1

                except (IndexError, ValueError) as e:
                    self.statistics["parse_errors"] += 1
                    logger.debug(f"Error parsing line {line_count}: {e}")
                    continue

        # Log statistics
        logger.info("GAF parsing complete:")
        logger.info(f"  Total lines: {line_count:,}")
        logger.info(
            f"  Accepted annotations: {self.statistics['accepted_annotations']:,}"
        )
        logger.info(f"  Unique proteins: {len(self.protein_go_map):,}")
        logger.info(f"  Filtered by evidence: {self.statistics['filtered_evidence']:,}")
        logger.info(
            f"    of which ND (no biological data): {self.statistics['filtered_nd']:,}"
        )
        logger.info(f"  Filtered by aspect: {self.statistics['filtered_aspect']:,}")
        logger.info(
            f"  Excluded qualifiers: {self.statistics['excluded_qualifiers']:,}"
        )

        # Show evidence code distribution
        evidence_stats = {
            k: v for k, v in self.statistics.items() if k.startswith("evidence_")
        }
        if evidence_stats:
            logger.info("  Evidence code distribution:")
            for code, count in sorted(
                evidence_stats.items(), key=lambda x: x[1], reverse=True
            )[:10]:
                logger.info(f"    {code.replace('evidence_', '')}: {count:,}")

        return dict(self.protein_go_map)

    def get_annotations_by_protein(self, protein_id: str) -> List[GOAAnnotation]:
        """Get all annotations for a specific protein."""
        return [ann for ann in self.annotations if ann.protein_id == protein_id]

    def get_proteins_with_go_term(self, go_term: str) -> Set[str]:
        """Get all proteins annotated with a specific GO term."""
        return {ann.protein_id for ann in self.annotations if ann.go_term == go_term}


def parse_goa(
    gaf_path: Path, evidence_filter: str = "manual", aspects: Optional[Set[str]] = None
) -> Dict[str, Set[str]]:
    """
    Convenience function to parse a GOA GAF file with common evidence presets.

    GAF 2.2 is a species-agnostic format, so this works for any organism's GOA
    file (``goa_human.gaf.gz``, ``goa_mouse.gaf.gz``, …) — nothing here is
    human-specific.

    Args:
        gaf_path: Path to a ``goa_<species>.gaf.gz`` file
        evidence_filter: Evidence filter preset. 'manual' and 'experimental'
            are allow-lists, so a code they do not name is dropped:
            'all' - No filtering: every evidence code, IEA, ND and the
                high-throughput codes included
            'manual' - Keeps EXP, IDA, IPI, IMP, IGI, IEP (experimental);
                ISS, ISO, ISA, ISM, IGC, IBA, IBD, IKR, IRD, RCA
                (computational analysis); TAS, NAS (author statements) and
                IC (curator). Drops IEA (electronic), ND (no data) and the
                high-throughput codes HTP, HDA, HMP, HGI, HEP
            'manual_htp' - 'manual' plus the high-throughput codes HTP,
                HDA, HMP, HGI, HEP; still drops IEA and ND
            'experimental' - Keeps EXP, IDA, IPI, IMP, IGI, IEP only (the
                high-throughput experimental codes are dropped here too)
            An unrecognised preset name is treated as 'manual'.
        aspects: GO aspects to include (default: all)

    Returns:
        Dictionary mapping protein IDs to GO term sets
    """
    # Select evidence codes based on preset
    evidence_codes = EVIDENCE_PRESETS.get(evidence_filter, EVIDENCE_PRESETS["manual"])
    if evidence_codes is not None:
        evidence_codes = set(evidence_codes)

    parser = GOAParser(
        evidence_codes=evidence_codes, aspects=aspects or {"P", "F", "C"}
    )

    return parser.parse_gaf_file(gaf_path)


# Backward-compatible alias: the parser was always species-agnostic despite the
# name. Existing callers and tests import ``parse_goa_human``.
parse_goa_human = parse_goa
