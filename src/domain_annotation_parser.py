"""
Domain Annotation Parser for dcGO Pipeline

This module parses pre-computed domain annotations from InterPro's protein2ipr.dat file
instead of running InterProScan locally. This is the recommended approach for the dcGO
methodology when using UniProt proteins with existing domain annotations.

The protein2ipr.dat file format:
- Tab-separated values
- Fields: UniProt_accession, InterPro_accession, InterPro_name, signature_accession, start_location, end_location
- One line per domain annotation
- Gzipped file (~20GB compressed)

A "domain" can be keyed either by the integrated InterPro entry (field 2, the
default) or by a member-database signature (field 4) via ``domain_key``; the
``ssf`` key reproduces the SCOP superfamily universe the published dcGO used,
and ``pfam`` keys on Pfam families.

Supra-domains (``supra_mode``):

* ``bag`` (default) — a protein is a bag of *distinct* domain ids. Every
  unordered combination of 2..``max_supra_domain_length`` of them is a
  supra-domain, keyed canonically as the sorted ids joined by ``,``, regardless
  of position or adjacency. An id repeated on a protein (a repeated domain, a
  fingerprint split across several rows) therefore cannot produce an
  ``IPRx,IPRx`` feature, and ``single_domains`` lists each id once (first
  occurrence by start). Two *different* entries that describe one region (a
  family entry over the whole protein and a domain entry inside it, a
  homologous-superfamily entry for the same fold, a parent and its child) do
  combine in this mode; ``supra_source`` is what keeps them apart.
* ``contiguous`` — the historical behaviour: windows of 2..max consecutive
  rows in start order, keyed in N→C order. Windows containing a repeated id are
  dropped (that part is new); ``single_domains`` keeps every row.

Which rows form supra-domains (``supra_source``), for ``domain_key="interpro"``:

* ``pfam`` (default) — an InterPro entry takes part in a combination on a
  protein only if a Pfam signature matches it there. This is InterPro's own
  definition of a protein's domain architecture (its Pfam matches), and it
  stops several labels for one region counting as a combination of domains.
  The key is still the InterPro entry ids. The rows of other member databases
  are left out before combinations (or, in ``contiguous`` mode, windows) are
  formed. Single-domain features are not affected: every entry on a protein is
  one, whatever signature matched it.
* ``all`` — every entry takes part (the behaviour before the option existed).

Under a signature key (``ssf``, ``pfam``) the rows are already those of one
member database, one level of description, and all of them take part:
``supra_source`` does not apply and is ``all`` whatever was asked
(:func:`effective_supra_source`).

Repeats of a part (:func:`repeated_supra_domains`) are a property of a protein
universe, not of one protein, so they are not removed here: the architectures
keep every combination, and whoever builds the tested feature map drops the
repeats once its universe is fixed.

Author: dcGO Pipeline
"""

import gzip
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Collection, Dict, List, Mapping, Optional, Sequence, Set

from loguru import logger

# Which column of ``protein2ipr`` names a "domain".
#
# ``interpro`` (the default, and the only behaviour before this option existed)
# keys on the integrated InterPro entry in column 2. The others key on a
# member-database signature in column 4, selected by accession prefix:
#
# * ``ssf`` — SUPERFAMILY, ``SSFnnnnn``, whose numeric part is the SCOP sunid.
#   That is the domain universe the published dcGO (Fang & Gough 2013) used, so
#   it is what makes VALIDATION_PLAN §3 an apples-to-apples comparison rather
#   than a cross-namespace one.
# * ``pfam`` — Pfam, ``PFnnnnn``.
#
# The prefix test must be exact enough not to catch a neighbouring database:
# SUPERFAMILY vs the Structure-Function Linkage Database (``SFLDF``/``SFLDS``/
# ``SFLDG`` start with ``SF`` but not ``SSF``), and Pfam vs PIRSF (``PIRSF``),
# PRINTS (``PR``), ProSite (``PS``) and PANTHER (``PTHR``) — over the human
# protein2ipr the only two-letter signature prefix starting ``PF`` is Pfam's.
SIGNATURE_PREFIXES: Dict[str, str] = {"ssf": "SSF", "pfam": "PF"}

DOMAIN_KEYS = ("interpro", *sorted(SIGNATURE_PREFIXES))

# How a protein's domains are combined into supra-domains; see module docstring.
SUPRA_MODES = ("bag", "contiguous")

# Which InterPro entries of a protein may take part in a supra-domain: those a
# Pfam signature matches there, or all of them; see module docstring.
SUPRA_SOURCES = ("pfam", "all")

# What the tested feature map does with a combination carried by exactly the
# proteins of one of its own parts; see repeated_supra_domains.
SUPRA_DUPLICATES = ("drop", "keep")


def effective_supra_source(domain_key: str, supra_source: str) -> str:
    """The source rule in force for a run keyed by ``domain_key``.

    ``pfam`` restricts combinations to the InterPro entries a Pfam signature
    matches, so it only means something when domains are InterPro entries.
    Under a signature key (``ssf``, ``pfam``) every row is already a match of
    that one member database and all of them take part: the answer is ``all``
    whatever was asked. Run manifests record this value, and tools that
    rebuild a run's architectures compare against it.
    """
    if supra_source not in SUPRA_SOURCES:
        raise ValueError(
            f"Unknown supra_source {supra_source!r}; expected one of "
            + ", ".join(SUPRA_SOURCES)
        )
    return supra_source if domain_key == "interpro" else "all"


def superfamily_sunid(signature_id: str) -> Optional[int]:
    """SCOP sunid behind a SUPERFAMILY signature (``SSF53649`` → ``53649``).

    InterPro's SUPERFAMILY member database is built on the SCOP 1.75 HMM library
    and its accessions are the SCOP sunid with an ``SSF`` prefix, which is what
    lets our domains be joined directly to the published dcGO tables (keyed by
    bare sunid). Returns ``None`` for anything that is not such an accession, so
    callers can filter rather than guess.
    """
    if not signature_id.startswith("SSF"):
        return None
    suffix = signature_id[3:]
    if not suffix.isdigit():
        return None
    return int(suffix)


@dataclass
class DomainAnnotation:
    """Represents a single domain annotation from InterPro."""

    protein_id: str
    interpro_id: str
    interpro_name: str
    signature_id: str
    start: int
    end: int

    @property
    def length(self) -> int:
        """Calculate domain length."""
        return self.end - self.start + 1


@dataclass
class ProteinDomainArchitecture:
    """Represents the complete domain architecture of a protein."""

    protein_id: str
    single_domains: List[str]  # Individual domain IDs
    supra_domains: List[str]  # Domain combinations (see DomainAnnotationParser)
    domain_annotations: List[DomainAnnotation]

    @property
    def all_domains(self) -> List[str]:
        """Get all domains including single and supra-domains."""
        return self.single_domains + self.supra_domains


class DomainAnnotationParser:
    """
    Parser for pre-computed InterPro domain annotations.

    This class handles parsing of protein2ipr.dat files and generates both
    single domain and supra-domain annotations for the dcGO analysis.
    """

    def __init__(
        self,
        max_supra_domain_length: int = 3,
        min_domain_length: int = 10,
        species_filter: Optional[Set[str]] = None,
        domain_key: str = "interpro",
        supra_mode: str = "bag",
        supra_source: str = "pfam",
    ):
        """
        Initialize the domain annotation parser.

        Args:
            max_supra_domain_length: Maximum number of domains in a supra-domain
            min_domain_length: Minimum domain length to consider
            species_filter: Set of UniProt accession prefixes to filter by species
                           (e.g., human proteins typically start with specific patterns)
            domain_key: Which ``protein2ipr`` column defines a domain —
                        ``interpro`` (column 2, the integrated entry; the
                        default and historical behaviour), ``ssf`` (column 4's
                        SUPERFAMILY/SCOP signature) or ``pfam`` (column 4's
                        Pfam signature). See ``DOMAIN_KEYS``.
            supra_mode: ``bag`` (default: unordered combinations of distinct
                        ids, canonically sorted) or ``contiguous`` (positional
                        windows). See ``SUPRA_MODES`` and the module docstring.
            supra_source: ``pfam`` (default: under ``domain_key="interpro"``
                        only the entries a Pfam signature matches on the
                        protein form combinations) or ``all`` (every entry).
                        Single-domain features are the same either way. Does
                        not apply under a signature key; ``self.supra_source``
                        holds the rule in force (``effective_supra_source``).
        """
        if domain_key not in DOMAIN_KEYS:
            raise ValueError(
                f"Unknown domain_key {domain_key!r}; expected one of "
                + ", ".join(DOMAIN_KEYS)
            )
        if supra_mode not in SUPRA_MODES:
            raise ValueError(
                f"Unknown supra_mode {supra_mode!r}; expected one of "
                + ", ".join(SUPRA_MODES)
            )

        self.max_supra_domain_length = max_supra_domain_length
        self.min_domain_length = min_domain_length
        self.species_filter = species_filter
        self.domain_key = domain_key
        self.signature_prefix = SIGNATURE_PREFIXES.get(domain_key)
        self.supra_mode = supra_mode
        self.supra_source = effective_supra_source(domain_key, supra_source)

        # Storage for parsed annotations
        self.protein_domains: Dict[str, List[DomainAnnotation]] = defaultdict(list)
        self.domain_counts: Dict[str, int] = defaultdict(int)
        # Signature → InterPro entry, recorded while parsing so a signature-keyed
        # run can still be cross-referenced against an InterPro-keyed one without
        # a second pass over the 20 GB source. Empty for ``interpro`` keying.
        self.key_to_interpro: Dict[str, Set[str]] = defaultdict(set)

        logger.info("DomainAnnotationParser initialized:")
        logger.info(f"  Domain key: {domain_key}")
        logger.info(f"  Supra-domain mode: {supra_mode}")
        logger.info(
            "  Supra-domain source: "
            + (
                "Pfam-matched entries only"
                if self.supra_source == "pfam"
                else f"every {domain_key} match"
            )
        )
        logger.info(f"  Max supra-domain length: {max_supra_domain_length}")
        logger.info(f"  Min domain length: {min_domain_length}")
        if species_filter:
            logger.info(f"  Species filter: {len(species_filter)} patterns")

    def domain_key_of(self, annotation: DomainAnnotation) -> str:
        """The domain identifier this parser keys ``annotation`` by."""
        if self.signature_prefix is None:
            return annotation.interpro_id
        return annotation.signature_id

    def interpro_for(self, domain_id: str) -> str:
        """InterPro entry (or comma-joined entries, for a supra-domain) for a key.

        For ``interpro`` keying this is the identity. For ``ssf`` keying it is
        the entry InterPro integrates that signature into, which over human data
        is a 1:1 bijection — so it is a free cross-reference column rather than a
        lossy mapping. Unmappable parts are reported as ``-``; genuinely
        ambiguous ones are joined with ``|``.
        """
        if self.signature_prefix is None:
            return domain_id
        parts = []
        for part in domain_id.split(","):
            entries = self.key_to_interpro.get(part)
            parts.append("|".join(sorted(entries)) if entries else "-")
        return ",".join(parts)

    def parse_protein2ipr_file(
        self,
        protein2ipr_path: Path,
        max_proteins: Optional[int] = None,
        protein_filter: Optional[Set[str]] = None,
    ) -> Dict[str, ProteinDomainArchitecture]:
        """
        Parse the protein2ipr.dat file to extract domain annotations.

        Args:
            protein2ipr_path: Path to protein2ipr.dat.gz file
            max_proteins: Maximum number of proteins to process (for testing)
            protein_filter: Set of protein IDs to include (all others ignored for memory efficiency)

        Returns:
            Dictionary mapping protein IDs to their domain architectures
        """
        logger.info(f"Parsing domain annotations from {protein2ipr_path}")
        if protein_filter:
            logger.info(f"  Filtering to {len(protein_filter):,} specific proteins")

        if not protein2ipr_path.exists():
            raise FileNotFoundError(f"protein2ipr file not found: {protein2ipr_path}")

        # Parse annotations
        protein_count = 0
        annotation_count = 0
        filtered_count = 0
        skipped_count = 0

        # Determine if file is gzipped
        open_func = gzip.open if protein2ipr_path.suffix == ".gz" else open

        with open_func(protein2ipr_path, "rt") as f:
            for line_num, line in enumerate(f, 1):
                if line_num % 1000000 == 0:
                    logger.info(
                        f"Processed {line_num:,} lines, {protein_count:,} proteins, "
                        f"{annotation_count:,} annotations, {skipped_count:,} skipped"
                    )

                # Skip empty lines
                line = line.strip()
                if not line:
                    continue

                # Parse tab-separated fields
                try:
                    fields = line.split("\t")
                    if len(fields) < 6:
                        logger.debug(
                            f"Skipping malformed line {line_num}: insufficient fields"
                        )
                        continue

                    protein_id = fields[0]

                    # Skip proteins not in filter set (for memory efficiency)
                    if protein_filter and protein_id not in protein_filter:
                        skipped_count += 1
                        continue

                    interpro_id = fields[1]
                    interpro_name = fields[2]
                    signature_id = fields[3]

                    # Signature-keyed runs drop the other member databases HERE,
                    # at parse time — before the row is appended to
                    # self.protein_domains and therefore before
                    # _generate_domain_architectures sorts by start position.
                    # Filtering later would leave the discarded rows interleaved
                    # in the positional ordering, so _generate_supra_domains
                    # would treat domains separated by a dropped row as
                    # "contiguous" and emit combinations that do not exist in the
                    # architecture. See tests/unit/test_domain_annotation_parser.py
                    # ::TestSuperfamilyDomainKey::test_supra_domains_ignore_dropped_rows.
                    if (
                        self.signature_prefix is not None
                        and not signature_id.startswith(self.signature_prefix)
                    ):
                        skipped_count += 1
                        continue

                    start = int(fields[4])
                    end = int(fields[5])

                except (ValueError, IndexError) as e:
                    logger.warning(f"Error parsing line {line_num}: {e}")
                    continue

                # Apply species filter if provided
                if self.species_filter:
                    if not any(
                        protein_id.startswith(prefix) for prefix in self.species_filter
                    ):
                        filtered_count += 1
                        continue

                # Create domain annotation
                annotation = DomainAnnotation(
                    protein_id=protein_id,
                    interpro_id=interpro_id,
                    interpro_name=interpro_name,
                    signature_id=signature_id,
                    start=start,
                    end=end,
                )

                # Filter by minimum domain length
                if annotation.length < self.min_domain_length:
                    continue

                # Store annotation
                if protein_id not in self.protein_domains:
                    protein_count += 1

                    # Check max proteins limit
                    if max_proteins and protein_count > max_proteins:
                        logger.info(f"Reached maximum protein limit: {max_proteins}")
                        break

                self.protein_domains[protein_id].append(annotation)
                self.domain_counts[self.domain_key_of(annotation)] += 1
                if self.signature_prefix is not None:
                    self.key_to_interpro[signature_id].add(interpro_id)
                annotation_count += 1

        logger.info("Parsing complete:")
        logger.info(f"  Total proteins: {protein_count:,}")
        logger.info(f"  Total annotations: {annotation_count:,}")
        logger.info(f"  Unique domains: {len(self.domain_counts):,}")
        if self.species_filter:
            logger.info(f"  Filtered out: {filtered_count:,} annotations")

        # Generate domain architectures
        return self._generate_domain_architectures()

    def _generate_domain_architectures(self) -> Dict[str, ProteinDomainArchitecture]:
        """
        Generate domain architectures including supra-domains.

        Returns:
            Dictionary mapping protein IDs to their complete domain architectures
        """
        logger.info("Generating domain architectures with supra-domains...")

        architectures = {}

        for protein_id, annotations in self.protein_domains.items():
            # Sort annotations by start position
            sorted_annotations = sorted(annotations, key=lambda x: x.start)

            single_domains = self._single_domains(sorted_annotations)
            supra_domains = self._generate_supra_domains(
                self._supra_source_ids(sorted_annotations, single_domains)
            )

            # Create architecture
            architecture = ProteinDomainArchitecture(
                protein_id=protein_id,
                single_domains=single_domains,
                supra_domains=supra_domains,
                domain_annotations=sorted_annotations,
            )

            architectures[protein_id] = architecture

        # Calculate statistics
        total_supra_domains = sum(
            len(arch.supra_domains) for arch in architectures.values()
        )
        logger.info(f"Generated {len(architectures):,} domain architectures")
        logger.info(f"  Total supra-domains: {total_supra_domains:,}")
        # A file whose signature column holds no Pfam accession gives no
        # supra-domain at all under the Pfam source rule. Said here, where the
        # cause is known, so an empty combination family is not left to be
        # noticed downstream.
        if (
            self.supra_source == "pfam"
            and architectures
            and not any(
                self.combination_rows(annotations)
                for annotations in self.protein_domains.values()
            )
        ):
            logger.warning(
                "No row is matched by a Pfam signature (accession starting "
                f"{SIGNATURE_PREFIXES['pfam']!r}), so no supra-domain is "
                "formed: supra_source='pfam' combines Pfam-matched entries "
                "only. Use supra_source='all' (--supra-source all) to combine "
                "every entry."
            )

        return architectures

    def _single_domains(self, sorted_annotations: List[DomainAnnotation]) -> List[str]:
        """Domain ids of a protein's start-sorted rows, as this mode sees them.

        ``bag``: each id once, in order of first occurrence. ``contiguous``:
        one id per row, repeats included (the positional list the windows run
        over).
        """
        ids = [self.domain_key_of(ann) for ann in sorted_annotations]
        if self.supra_mode == "bag":
            return list(dict.fromkeys(ids))
        return ids

    def combination_rows(
        self, annotations: Sequence[DomainAnnotation]
    ) -> List[DomainAnnotation]:
        """The rows of one protein that supra-domains are formed from.

        Every row under ``supra_source="all"`` (always the case for a
        signature key); only the Pfam-matched rows under ``pfam``. Order is
        kept. For tools that need a combination's matched regions, so they
        look at the rows the combination was built from.
        """
        if self.supra_source == "all":
            return list(annotations)
        pfam = SIGNATURE_PREFIXES["pfam"]
        return [ann for ann in annotations if ann.signature_id.startswith(pfam)]

    def _supra_source_ids(
        self, sorted_annotations: List[DomainAnnotation], single_domains: List[str]
    ) -> List[str]:
        """Domain ids supra-domains are formed from, as this mode sees them.

        ``single_domains`` itself when every row takes part; otherwise the
        same list computed over :meth:`combination_rows` alone, so in
        ``contiguous`` mode the windows run over the kept rows only.
        """
        if self.supra_source == "all":
            return single_domains
        return self._single_domains(self.combination_rows(sorted_annotations))

    def _generate_supra_domains(self, domain_ids: List[str]) -> List[str]:
        """
        Generate supra-domains from a list of domain IDs.

        Args:
            domain_ids: List of domain IDs in positional order (``bag`` mode
                        ignores the order and any repeats)

        Returns:
            List of supra-domain strings (comma-separated domain IDs). ``bag``
            keys are sorted ids — the canonical spelling of an unordered
            combination — so the same set of domains on two proteins always
            yields the same feature. ``contiguous`` keys are in N→C order.
        """
        if self.supra_mode == "bag":
            distinct = sorted(set(domain_ids))
            return [
                ",".join(combo)
                for length in range(
                    2, min(len(distinct), self.max_supra_domain_length) + 1
                )
                for combo in combinations(distinct, length)
            ]

        supra_domains = []
        for length in range(
            2, min(len(domain_ids) + 1, self.max_supra_domain_length + 1)
        ):
            for i in range(len(domain_ids) - length + 1):
                window = domain_ids[i : i + length]
                # A repeated id in a window is a nested/overlapping entry or a
                # fingerprint split across rows, not a domain combination.
                if len(set(window)) < length:
                    continue
                supra_domains.append(",".join(window))

        return supra_domains

    def get_protein_domain_map(self) -> Dict[str, List[str]]:
        """
        Get a simple mapping from protein IDs to all their domains.

        Returns:
            Dictionary mapping protein IDs to lists of domain IDs (including supra-domains)
        """
        protein_domain_map = {}

        for protein_id, annotations in self.protein_domains.items():
            sorted_annotations = sorted(annotations, key=lambda x: x.start)
            single_domains = self._single_domains(sorted_annotations)
            supra_domains = self._generate_supra_domains(
                self._supra_source_ids(sorted_annotations, single_domains)
            )
            protein_domain_map[protein_id] = single_domains + supra_domains

        return protein_domain_map

    def get_domain_statistics(self) -> Dict[str, Dict[str, int]]:
        """
        Get statistics about parsed domains.

        Returns:
            Dictionary with domain statistics including counts and coverage
        """
        return {
            "total_proteins": len(self.protein_domains),
            "total_unique_domains": len(self.domain_counts),
            "domain_counts": dict(
                sorted(self.domain_counts.items(), key=lambda x: x[1], reverse=True)[
                    :100
                ]
            ),  # Top 100 domains
        }

    def filter_by_human_uniprot(self) -> None:
        """
        Filter annotations to keep only human UniProt proteins.

        Human reviewed (Swiss-Prot) proteins can be identified by their
        accession patterns, though the most reliable way is to use the
        human-specific GOA file which already contains only human proteins.
        """
        # This is a simplified filter - in practice, we'll rely on the
        # intersection with the human GOA file
        logger.info("Note: For human-only analysis, use human-specific GOA file")
        logger.info(
            "The pipeline will automatically intersect domain and GO annotations"
        )


def repeated_supra_domains(
    architectures: Mapping[str, ProteinDomainArchitecture],
    universe: Collection[str],
) -> Set[str]:
    """Supra-domains carried by exactly the proteins of one of their own parts.

    Such a combination has the same 2x2 table as that part for every term, so
    testing it adds a second name for a result and nothing else. The parts of
    a combination are:

    * each constituent id taken as a single-domain feature: the ``universe``
      proteins with that id in ``single_domains``, whichever rows put it there
      (so under ``supra_source="pfam"`` an entry counts on every protein that
      carries it, not only where Pfam matches it);
    * each proper sub-combination of two or more of its ids, spelled in the
      combination's own order, taken as a supra-domain feature: the
      ``universe`` proteins with it in ``supra_domains``. For a triple these
      are its sub-pairs. A sub-combination no protein carries as a feature
      (possible in ``contiguous`` mode) is not a part.

    Carriers are counted over ``universe`` only, which is why this is applied
    by whoever builds the tested feature map, after its protein universe is
    fixed, and not by the parser: the same combination can repeat a part in
    one universe and not in another, and the architectures must keep every
    combination (the surprise score needs the carriers of a dropped
    sub-pair).

    Every combination is compared against the whole family as generated, in
    one pass: a triple is compared with its sub-pairs whether or not those are
    themselves repeats. The outcome would be the same if repeated sub-pairs
    were removed first, because a sub-pair that repeats a part repeats a part
    of the triple.

    Returns the set of repeated supra-domain keys; remove them from the
    feature map to get the family that is tested.
    """
    proteins = sorted(p for p in universe if p in architectures)
    single_carriers: Dict[str, List[int]] = defaultdict(list)
    supra_carriers: Dict[str, List[int]] = defaultdict(list)
    # Proteins are visited in index order and each feature is added once per
    # protein, so every carrier list is sorted and two features have the same
    # carriers exactly when their lists are equal.
    for index, protein in enumerate(proteins):
        arch = architectures[protein]
        for domain in dict.fromkeys(arch.single_domains):
            single_carriers[domain].append(index)
        for feature in dict.fromkeys(arch.supra_domains):
            supra_carriers[feature].append(index)

    repeats: Set[str] = set()
    for feature, carriers in supra_carriers.items():
        parts = feature.split(",")
        if any(single_carriers.get(part) == carriers for part in parts) or any(
            supra_carriers.get(",".join(sub)) == carriers
            for size in range(2, len(parts))
            for sub in combinations(parts, size)
        ):
            repeats.add(feature)
    return repeats


def parse_human_domains(
    protein2ipr_path: Path,
    max_supra_domain_length: int = 3,
    max_proteins: Optional[int] = None,
) -> Dict[str, ProteinDomainArchitecture]:
    """
    Convenience function to parse human domain annotations.

    Args:
        protein2ipr_path: Path to protein2ipr.dat.gz file
        max_supra_domain_length: Maximum supra-domain length
        max_proteins: Maximum proteins to process (for testing)

    Returns:
        Dictionary mapping protein IDs to their domain architectures
    """
    parser = DomainAnnotationParser(max_supra_domain_length=max_supra_domain_length)

    return parser.parse_protein2ipr_file(protein2ipr_path, max_proteins=max_proteins)
