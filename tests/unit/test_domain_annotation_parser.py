"""
Unit tests for domain annotation parser.

Tests parsing of InterPro protein2ipr.dat files and supra-domain generation.
"""

import pytest
import gzip
from pathlib import Path

from src.domain_annotation_parser import (
    DOMAIN_KEYS,
    SUPRA_DUPLICATES,
    SUPRA_MODES,
    SUPRA_SOURCES,
    DomainAnnotation,
    ProteinDomainArchitecture,
    DomainAnnotationParser,
    effective_supra_source,
    repeated_supra_domains,
    superfamily_sunid,
)


class TestDomainAnnotation:
    """Test suite for DomainAnnotation dataclass."""

    def test_creation(self):
        """Test basic domain annotation creation."""
        annotation = DomainAnnotation(
            protein_id="P12345",
            interpro_id="IPR001234",
            interpro_name="Test Domain",
            signature_id="PF001234",
            start=100,
            end=200,
        )

        assert annotation.protein_id == "P12345"
        assert annotation.interpro_id == "IPR001234"
        assert annotation.start == 100
        assert annotation.end == 200

    def test_length_property(self):
        """Test domain length calculation."""
        annotation = DomainAnnotation(
            protein_id="P12345",
            interpro_id="IPR001234",
            interpro_name="Test Domain",
            signature_id="PF001234",
            start=100,
            end=200,
        )

        assert annotation.length == 101  # 200 - 100 + 1


class TestProteinDomainArchitecture:
    """Test suite for ProteinDomainArchitecture."""

    def test_creation(self):
        """Test architecture creation."""
        arch = ProteinDomainArchitecture(
            protein_id="P12345",
            single_domains=["IPR001", "IPR002", "IPR003"],
            supra_domains=["IPR001,IPR002", "IPR002,IPR003"],
            domain_annotations=[],
        )

        assert arch.protein_id == "P12345"
        assert len(arch.single_domains) == 3
        assert len(arch.supra_domains) == 2

    def test_all_domains_property(self):
        """Test all_domains property combines single and supra-domains."""
        arch = ProteinDomainArchitecture(
            protein_id="P12345",
            single_domains=["IPR001", "IPR002"],
            supra_domains=["IPR001,IPR002"],
            domain_annotations=[],
        )

        all_domains = arch.all_domains
        assert len(all_domains) == 3
        assert "IPR001" in all_domains
        assert "IPR002" in all_domains
        assert "IPR001,IPR002" in all_domains


class TestDomainAnnotationParser:
    """Test suite for DomainAnnotationParser class."""

    @pytest.fixture
    def sample_protein2ipr_file(self, tmp_path):
        """Create a sample protein2ipr.dat file for testing."""
        file_path = tmp_path / "protein2ipr.dat.gz"

        # Sample data in protein2ipr.dat format
        # Format: protein_id, interpro_id, interpro_name, signature_id, start, end
        data = [
            "P00001\tIPR001234\tDomain A\tPF001234\t10\t110",
            "P00001\tIPR005678\tDomain B\tPF005678\t150\t250",
            "P00002\tIPR001234\tDomain A\tPF001234\t20\t120",
            "P00002\tIPR009876\tDomain C\tPF009876\t200\t300",
            "P00002\tIPR005678\tDomain B\tPF005678\t350\t450",
            "P00003\tIPR001234\tDomain A\tPF001234\t5\t105",
            # Small domain that should be filtered
            "P00003\tIPR999999\tSmall\tPF999999\t110\t115",
        ]

        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))

        return file_path

    def test_parser_initialization(self):
        """Test parser initialization with default parameters."""
        parser = DomainAnnotationParser()

        assert parser.max_supra_domain_length == 3
        assert parser.min_domain_length == 10
        assert parser.species_filter is None
        assert parser.supra_mode == "bag"
        assert parser.supra_source == "pfam"

    def test_parser_custom_parameters(self):
        """Test parser with custom parameters."""
        parser = DomainAnnotationParser(
            max_supra_domain_length=5, min_domain_length=20, species_filter={"P0"}
        )

        assert parser.max_supra_domain_length == 5
        assert parser.min_domain_length == 20
        assert parser.species_filter == {"P0"}

    def test_parse_file(self, sample_protein2ipr_file):
        """Test parsing of protein2ipr file."""
        parser = DomainAnnotationParser(min_domain_length=10)
        architectures = parser.parse_protein2ipr_file(sample_protein2ipr_file)

        # Should have 3 proteins
        assert len(architectures) == 3
        assert "P00001" in architectures
        assert "P00002" in architectures
        assert "P00003" in architectures

    def test_domain_filtering_by_length(self, sample_protein2ipr_file):
        """Test that small domains are filtered out."""
        parser = DomainAnnotationParser(min_domain_length=10)
        architectures = parser.parse_protein2ipr_file(sample_protein2ipr_file)

        # P00003 should have IPR001234 but not IPR999999 (too small)
        arch_p00003 = architectures["P00003"]
        assert "IPR001234" in arch_p00003.single_domains
        assert "IPR999999" not in arch_p00003.single_domains

    def test_protein_filter(self, sample_protein2ipr_file):
        """Test filtering to specific proteins."""
        parser = DomainAnnotationParser()
        protein_filter = {"P00001", "P00002"}

        architectures = parser.parse_protein2ipr_file(
            sample_protein2ipr_file, protein_filter=protein_filter
        )

        # Should only have filtered proteins
        assert len(architectures) == 2
        assert "P00001" in architectures
        assert "P00002" in architectures
        assert "P00003" not in architectures

    def test_max_proteins_limit(self, sample_protein2ipr_file):
        """Test limiting maximum number of proteins."""
        parser = DomainAnnotationParser()
        architectures = parser.parse_protein2ipr_file(
            sample_protein2ipr_file, max_proteins=2
        )

        # Should stop after 2 proteins
        assert len(architectures) == 2

    def test_supra_domain_generation(self):
        """Test generation of supra-domains."""
        parser = DomainAnnotationParser(max_supra_domain_length=3)

        # Test with 3 domains
        domains = ["IPR001", "IPR002", "IPR003"]
        supra_domains = parser._generate_supra_domains(domains)

        # Bag mode: every unordered combination of the distinct domains.
        # - 2-domain: IPR001,IPR002 | IPR001,IPR003 | IPR002,IPR003
        # - 3-domain: IPR001,IPR002,IPR003
        assert supra_domains == [
            "IPR001,IPR002",
            "IPR001,IPR003",
            "IPR002,IPR003",
            "IPR001,IPR002,IPR003",
        ]

    def test_supra_domain_max_length(self):
        """Test that supra-domain length is limited correctly."""
        parser = DomainAnnotationParser(max_supra_domain_length=2)

        domains = ["IPR001", "IPR002", "IPR003", "IPR004"]
        supra_domains = parser._generate_supra_domains(domains)

        # Should only generate 2-domain combinations
        assert all(supra.count(",") == 1 for supra in supra_domains)
        assert len(supra_domains) == 6  # C(4, 2) unordered pairs

    def test_supra_domain_single_domain(self):
        """Test supra-domain generation with single domain."""
        parser = DomainAnnotationParser(max_supra_domain_length=3)

        domains = ["IPR001"]
        supra_domains = parser._generate_supra_domains(domains)

        # Should not generate any supra-domains (need at least 2)
        assert len(supra_domains) == 0

    def test_get_protein_domain_map(self, sample_protein2ipr_file):
        """Test getting simple protein-domain mapping."""
        parser = DomainAnnotationParser(max_supra_domain_length=2)
        parser.parse_protein2ipr_file(sample_protein2ipr_file)

        protein_domain_map = parser.get_protein_domain_map()

        # Check that mapping includes both single and supra-domains
        assert "P00001" in protein_domain_map
        domains_p00001 = protein_domain_map["P00001"]

        # Should have single domains
        assert "IPR001234" in domains_p00001
        assert "IPR005678" in domains_p00001

        # Should have supra-domain
        assert "IPR001234,IPR005678" in domains_p00001

    def test_get_domain_statistics(self, sample_protein2ipr_file):
        """Test getting domain statistics."""
        parser = DomainAnnotationParser()
        parser.parse_protein2ipr_file(sample_protein2ipr_file)

        stats = parser.get_domain_statistics()

        assert stats["total_proteins"] == 3
        assert stats["total_unique_domains"] > 0
        assert "domain_counts" in stats

        # IPR001234 appears in all 3 proteins
        assert stats["domain_counts"]["IPR001234"] == 3

    def test_file_not_found(self):
        """Test handling of missing file."""
        parser = DomainAnnotationParser()

        with pytest.raises(FileNotFoundError):
            parser.parse_protein2ipr_file(Path("/nonexistent/file.dat.gz"))

    def test_malformed_lines(self, tmp_path):
        """Test handling of malformed input lines."""
        file_path = tmp_path / "malformed.dat.gz"

        data = [
            "P00001\tIPR001234\tDomain A\tPF001234\t10\t110",  # Valid
            "P00002\tIPR005678",  # Missing fields
            "",  # Empty line
            "P00003\tIPR009876\tDomain C\tPF009876\t200\t300",  # Valid
        ]

        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))

        parser = DomainAnnotationParser()
        architectures = parser.parse_protein2ipr_file(file_path)

        # Should successfully parse valid lines
        assert len(architectures) >= 2

    def test_non_gzipped_file(self, tmp_path):
        """Test parsing of non-gzipped file."""
        file_path = tmp_path / "protein2ipr.dat"

        data = [
            "P00001\tIPR001234\tDomain A\tPF001234\t10\t110",
            "P00002\tIPR005678\tDomain B\tPF005678\t20\t120",
        ]

        with open(file_path, "w") as f:
            f.write("\n".join(data))

        parser = DomainAnnotationParser()
        architectures = parser.parse_protein2ipr_file(file_path)

        assert len(architectures) == 2


class TestSuperfamilySunid:
    """SSFnnnnn ↔ SCOP sunid, the join key for the published dcGO tables."""

    def test_extracts_sunid(self):
        assert superfamily_sunid("SSF53649") == 53649
        assert superfamily_sunid("SSF52540") == 52540

    def test_leading_zeros_and_short_ids(self):
        # dcGO's tables store bare integers, so the round trip has to be numeric
        # rather than string-prefix based.
        assert superfamily_sunid("SSF0053649") == 53649

    def test_rejects_other_member_databases(self):
        for signature in ("PF00001", "IPR000001", "G3DSA:1.10.10.10", "cd00001"):
            assert superfamily_sunid(signature) is None

    def test_rejects_structure_function_linkage_db(self):
        # SFLD signatures start with "SF" too — mistaking them for SUPERFAMILY
        # would inject non-SCOP domains into the §3 comparison.
        for signature in ("SFLDF00001", "SFLDS00001", "SFLDG01135"):
            assert superfamily_sunid(signature) is None

    def test_rejects_non_numeric_suffix(self):
        assert superfamily_sunid("SSFabcde") is None
        assert superfamily_sunid("SSF") is None


class TestSuperfamilyDomainKey:
    """The ``--domain-key ssf`` parse path (VALIDATION_PLAN §3)."""

    @pytest.fixture
    def mixed_member_db_file(self, tmp_path):
        """protein2ipr rows mixing SUPERFAMILY with other member databases.

        The SSF rows are deliberately *not* the positionally-adjacent ones: for
        PROT1 a Pfam-only entry sits between the two SUPERFAMILY matches, and the
        rows are listed out of positional order (as the real file often is).
        """
        file_path = tmp_path / "protein2ipr.dat.gz"
        data = [
            # protein, InterPro entry, name, signature, start, end
            "PROT1\tIPR000100\tSF domain A\tSSF50001\t10\t110",
            "PROT1\tIPR000200\tPfam-only domain\tPF00200\t150\t250",
            "PROT1\tIPR000300\tSF domain B\tSSF50003\t300\t400",
            "PROT1\tIPR000400\tSF domain C\tSSF50004\t450\t550",
            # A second signature for the same InterPro entry (the real file
            # lists one row per member signature).
            "PROT1\tIPR000100\tSF domain A\tSM00100\t10\t110",
            "PROT2\tIPR000100\tSF domain A\tSSF50001\t20\t120",
            "PROT2\tIPR000500\tCDD-only domain\tcd00500\t200\t300",
            # SFLD looks like SUPERFAMILY on a sloppy prefix test.
            "PROT2\tIPR000600\tSFLD domain\tSFLDG01135\t400\t500",
        ]
        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))
        return file_path

    def test_domain_key_is_validated(self):
        assert DOMAIN_KEYS == ("interpro", "pfam", "ssf")
        with pytest.raises(ValueError, match="Unknown domain_key"):
            DomainAnnotationParser(domain_key="cdd")

    def test_default_key_is_interpro(self, mixed_member_db_file):
        """The default keying must be untouched by the new option."""
        parser = DomainAnnotationParser()
        architectures = parser.parse_protein2ipr_file(mixed_member_db_file)

        # Bag mode lists each entry once (IPR000100 has two signature rows).
        assert architectures["PROT1"].single_domains == [
            "IPR000100",
            "IPR000200",
            "IPR000300",
            "IPR000400",
        ]
        assert parser.key_to_interpro == {}

    def test_ssf_key_uses_the_signature(self, mixed_member_db_file):
        parser = DomainAnnotationParser(domain_key="ssf")
        architectures = parser.parse_protein2ipr_file(mixed_member_db_file)

        assert architectures["PROT1"].single_domains == [
            "SSF50001",
            "SSF50003",
            "SSF50004",
        ]
        assert set(parser.domain_counts) == {"SSF50001", "SSF50003", "SSF50004"}

    def test_ssf_key_drops_other_member_databases(self, mixed_member_db_file):
        parser = DomainAnnotationParser(domain_key="ssf")
        architectures = parser.parse_protein2ipr_file(mixed_member_db_file)

        every_domain = {
            domain for arch in architectures.values() for domain in arch.single_domains
        }
        assert all(domain.startswith("SSF") for domain in every_domain)
        # SFLD starts with "SF" but is not SUPERFAMILY.
        assert "SFLDG01135" not in every_domain
        # PROT2's only SSF row is SSF50001; its CDD and SFLD rows are gone.
        assert architectures["PROT2"].single_domains == ["SSF50001"]

    def test_dropped_rows_are_not_in_domain_annotations(self, mixed_member_db_file):
        """The filter must apply to the stored annotations, not just the keys.

        ``domain_annotations`` is what the surprise score re-reads to locate a
        feature's matched regions; a non-SSF row surviving there would shift
        every positional lookup.
        """
        parser = DomainAnnotationParser(domain_key="ssf")
        architectures = parser.parse_protein2ipr_file(mixed_member_db_file)

        signatures = [
            ann.signature_id for ann in architectures["PROT1"].domain_annotations
        ]
        assert signatures == ["SSF50001", "SSF50003", "SSF50004"]

    def test_supra_domains_ignore_dropped_rows(self, mixed_member_db_file):
        """The drop-before-sort trap, in contiguous mode.

        PROT1's architecture is SSF50001 · (Pfam-only) · SSF50003 · SSF50004.
        Keyed by SSF, SSF50001 and SSF50003 *are* adjacent, because the Pfam row
        is not a domain in this universe. If the non-SSF rows were dropped after
        the sort-by-start — or left in the positional list and filtered later —
        the contiguous windows would be computed over a mixed ordering and the
        supra-domains would be wrong (e.g. no ``SSF50001,SSF50003`` pair, or a
        3-mer spanning the discarded Pfam row).
        """
        parser = DomainAnnotationParser(
            domain_key="ssf", max_supra_domain_length=3, supra_mode="contiguous"
        )
        architectures = parser.parse_protein2ipr_file(mixed_member_db_file)

        supra = architectures["PROT1"].supra_domains
        assert set(supra) == {
            "SSF50001,SSF50003",
            "SSF50003,SSF50004",
            "SSF50001,SSF50003,SSF50004",
        }
        # Nothing from another member database may leak into a combination.
        assert all("PF" not in feature and "cd" not in feature for feature in supra)

    def test_supra_domains_follow_position_not_file_order(self, tmp_path):
        """Contiguity is by start coordinate, even when the file is unordered."""
        file_path = tmp_path / "unordered.dat.gz"
        data = [
            "PROT1\tIPR000300\tC\tSSF50003\t300\t400",
            "PROT1\tIPR000200\tPfam-only\tPF00200\t150\t250",
            "PROT1\tIPR000100\tA\tSSF50001\t10\t110",
        ]
        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))

        parser = DomainAnnotationParser(domain_key="ssf", max_supra_domain_length=3)
        architectures = parser.parse_protein2ipr_file(file_path)

        assert architectures["PROT1"].single_domains == ["SSF50001", "SSF50003"]
        assert architectures["PROT1"].supra_domains == ["SSF50001,SSF50003"]

    def test_proteins_without_any_ssf_hit_are_absent(self, tmp_path):
        """Coverage cost of SSF keying: SSF-less proteins leave the universe."""
        file_path = tmp_path / "no_ssf.dat.gz"
        data = [
            "PROT1\tIPR000100\tA\tSSF50001\t10\t110",
            "PROT2\tIPR000200\tPfam-only\tPF00200\t10\t110",
        ]
        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))

        parser = DomainAnnotationParser(domain_key="ssf")
        architectures = parser.parse_protein2ipr_file(file_path)

        assert set(architectures) == {"PROT1"}

    def test_interpro_cross_reference(self, mixed_member_db_file):
        """SSF→InterPro is emitted alongside, for joining the two keyings."""
        parser = DomainAnnotationParser(domain_key="ssf")
        parser.parse_protein2ipr_file(mixed_member_db_file)

        assert parser.interpro_for("SSF50001") == "IPR000100"
        assert parser.interpro_for("SSF50001,SSF50003") == "IPR000100,IPR000300"
        assert parser.interpro_for("SSF99999") == "-"

    def test_interpro_cross_reference_is_identity_for_interpro_key(
        self, mixed_member_db_file
    ):
        parser = DomainAnnotationParser()
        parser.parse_protein2ipr_file(mixed_member_db_file)

        assert parser.interpro_for("IPR000100") == "IPR000100"

    def test_get_protein_domain_map_uses_the_key(self, mixed_member_db_file):
        parser = DomainAnnotationParser(domain_key="ssf", max_supra_domain_length=2)
        parser.parse_protein2ipr_file(mixed_member_db_file)

        mapping = parser.get_protein_domain_map()
        assert "SSF50001" in mapping["PROT1"]
        assert "SSF50001,SSF50003" in mapping["PROT1"]
        assert not any(feature.startswith("IPR") for feature in mapping["PROT1"])


class TestIntegration:
    """Integration tests for domain annotation parsing workflow."""

    def test_complete_workflow(self, tmp_path):
        """Test complete workflow from file parsing to domain mapping."""
        # Create test file
        file_path = tmp_path / "test.dat.gz"

        data = [
            "PROT1\tIPR001\tDomain 1\tPF001\t10\t100",
            "PROT1\tIPR002\tDomain 2\tPF002\t150\t250",
            "PROT1\tIPR003\tDomain 3\tPF003\t300\t400",
            "PROT2\tIPR001\tDomain 1\tPF001\t10\t100",
            "PROT2\tIPR004\tDomain 4\tPF004\t150\t250",
        ]

        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))

        # Parse with supra-domains
        parser = DomainAnnotationParser(max_supra_domain_length=3)
        architectures = parser.parse_protein2ipr_file(file_path)

        # Verify architectures
        assert len(architectures) == 2

        # PROT1 should have 3 single domains
        assert len(architectures["PROT1"].single_domains) == 3

        # PROT1 should have supra-domains
        supra = architectures["PROT1"].supra_domains
        assert len(supra) > 0
        assert "IPR001,IPR002" in supra
        assert "IPR002,IPR003" in supra
        assert "IPR001,IPR002,IPR003" in supra

        # Test protein-domain map
        protein_domain_map = parser.get_protein_domain_map()
        assert len(protein_domain_map["PROT1"]) == 7  # 3 single + 4 supra

        # Test statistics
        stats = parser.get_domain_statistics()
        assert stats["total_proteins"] == 2
        assert stats["total_unique_domains"] == 4


class TestSupraMode:
    """``supra_mode``: bag of distinct domains (default) vs positional windows."""

    @pytest.fixture
    def repeated_rows_file(self, tmp_path):
        """A protein whose entries repeat and are listed out of start order.

        Start-sorted the rows read B · A · A · C · B: IPR_A twice (a nested
        entry, or a fingerprint split into two rows) and IPR_B at both ends.
        """
        file_path = tmp_path / "repeats.dat.gz"
        data = [
            "PROT1\tIPR_C\tC\tPF0003\t300\t400",
            "PROT1\tIPR_A\tA\tPF0001\t50\t150",
            "PROT1\tIPR_B\tB\tPF0002\t10\t40",
            "PROT1\tIPR_A\tA\tPR0001\t60\t140",
            "PROT1\tIPR_B\tB\tPF0002\t500\t600",
        ]
        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))
        return file_path

    def test_mode_is_validated_and_recorded(self):
        assert SUPRA_MODES == ("bag", "contiguous")
        assert DomainAnnotationParser(supra_mode="contiguous").supra_mode == (
            "contiguous"
        )
        with pytest.raises(ValueError, match="Unknown supra_mode"):
            DomainAnnotationParser(supra_mode="adjacent")

    def test_bag_single_domains_are_distinct_in_first_occurrence_order(
        self, repeated_rows_file
    ):
        arch = DomainAnnotationParser().parse_protein2ipr_file(repeated_rows_file)[
            "PROT1"
        ]
        assert arch.single_domains == ["IPR_B", "IPR_A", "IPR_C"]
        # The rows themselves are untouched: the surprise score reads them.
        assert len(arch.domain_annotations) == 5

    def test_bag_supra_domains_are_sorted_combinations_without_repeats(
        self, repeated_rows_file
    ):
        arch = DomainAnnotationParser().parse_protein2ipr_file(repeated_rows_file)[
            "PROT1"
        ]
        assert arch.supra_domains == [
            "IPR_A,IPR_B",
            "IPR_A,IPR_C",
            "IPR_B,IPR_C",
            "IPR_A,IPR_B,IPR_C",
        ]
        assert not any(
            len(set(f.split(","))) < f.count(",") + 1 for f in arch.supra_domains
        )

    def test_bag_key_is_canonical_regardless_of_position(self, tmp_path):
        """A,B on one protein and B,A on another are the same feature."""
        file_path = tmp_path / "order.dat.gz"
        data = [
            "P1\tIPR_A\tA\tPF0001\t10\t100",
            "P1\tIPR_B\tB\tPF0002\t200\t300",
            "P2\tIPR_B\tB\tPF0002\t10\t100",
            "P2\tIPR_A\tA\tPF0001\t200\t300",
        ]
        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))
        archs = DomainAnnotationParser().parse_protein2ipr_file(file_path)
        assert archs["P1"].supra_domains == archs["P2"].supra_domains == ["IPR_A,IPR_B"]
        assert archs["P2"].single_domains == ["IPR_B", "IPR_A"]

    def test_bag_respects_max_length(self):
        parser = DomainAnnotationParser(max_supra_domain_length=2)
        assert parser._generate_supra_domains(["C", "A", "B", "A"]) == [
            "A,B",
            "A,C",
            "B,C",
        ]

    def test_contiguous_keeps_positional_windows_but_drops_repeats(
        self, repeated_rows_file
    ):
        # Every row takes part: the fixture's second IPR_A row is a PRINTS one.
        parser = DomainAnnotationParser(supra_mode="contiguous", supra_source="all")
        arch = parser.parse_protein2ipr_file(repeated_rows_file)["PROT1"]
        # Positional list keeps every row, as before.
        assert arch.single_domains == ["IPR_B", "IPR_A", "IPR_A", "IPR_C", "IPR_B"]
        # Windows: B,A | A,A x | A,C | C,B | B,A,A x | A,A,C x | A,C,B
        assert arch.supra_domains == [
            "IPR_B,IPR_A",
            "IPR_A,IPR_C",
            "IPR_C,IPR_B",
            "IPR_A,IPR_C,IPR_B",
        ]

    def test_protein_domain_map_matches_architectures(self, repeated_rows_file):
        for mode in SUPRA_MODES:
            parser = DomainAnnotationParser(supra_mode=mode)
            archs = parser.parse_protein2ipr_file(repeated_rows_file)
            assert parser.get_protein_domain_map()["PROT1"] == (
                archs["PROT1"].all_domains
            )


def _write_rows(tmp_path, rows, name="rows.dat.gz"):
    file_path = tmp_path / name
    with gzip.open(file_path, "wt") as f:
        f.write("\n".join(rows))
    return file_path


class TestSupraSource:
    """``supra_source``: which rows form combinations. Single domains never change."""

    @pytest.fixture
    def nested_file(self, tmp_path):
        """One region under several labels, and Pfam matches that come and go.

        P1  IPR_FAM (PANTHER, whole protein) · IPR_DOM (Pfam + ProSite profile,
            one region) · IPR_FOLD (SUPERFAMILY, same region) · IPR_SH3 (Pfam)
        P2  IPR_DOM matched by the ProSite profile only · IPR_SH3 (Pfam) ·
            IPR_KIN (Pfam)
        P3  no Pfam match at all: IPR_FAM (PANTHER) · IPR_FOLD (SUPERFAMILY)
        """
        return _write_rows(
            tmp_path,
            [
                "P1\tIPR_FAM\tFamily\tPTHR10001\t1\t600",
                "P1\tIPR_DOM\tDomain\tPS50001\t95\t260",
                "P1\tIPR_DOM\tDomain\tPF00001\t100\t250",
                "P1\tIPR_FOLD\tFold\tSSF50001\t90\t255",
                "P1\tIPR_SH3\tSH3\tPF00018\t400\t450",
                "P2\tIPR_DOM\tDomain\tPS50001\t95\t260",
                "P2\tIPR_SH3\tSH3\tPF00018\t400\t450",
                "P2\tIPR_KIN\tKinase\tPF00069\t500\t700",
                "P3\tIPR_FAM\tFamily\tPTHR10001\t1\t600",
                "P3\tIPR_FOLD\tFold\tSSF50001\t90\t255",
            ],
        )

    def test_sources_are_validated_and_the_default_is_pfam(self):
        assert SUPRA_SOURCES == ("pfam", "all")
        assert SUPRA_DUPLICATES == ("drop", "keep")
        assert DomainAnnotationParser().supra_source == "pfam"
        assert DomainAnnotationParser(supra_source="all").supra_source == "all"
        with pytest.raises(ValueError, match="Unknown supra_source"):
            DomainAnnotationParser(supra_source="smart")

    def test_an_entry_combines_only_where_pfam_matches_it(self, nested_file):
        archs = DomainAnnotationParser().parse_protein2ipr_file(nested_file)
        # P1: IPR_DOM has a Pfam row (and a profile row); the family and
        # superfamily entries over the same region have none.
        assert archs["P1"].supra_domains == ["IPR_DOM,IPR_SH3"]
        # P2: the same entry, matched by the profile alone, takes no part.
        assert archs["P2"].supra_domains == ["IPR_KIN,IPR_SH3"]

    def test_a_protein_without_a_pfam_match_has_no_combination(self, nested_file):
        archs = DomainAnnotationParser().parse_protein2ipr_file(nested_file)
        assert archs["P3"].supra_domains == []
        assert archs["P3"].single_domains == ["IPR_FAM", "IPR_FOLD"]

    def test_single_domains_and_rows_are_the_same_under_either_source(
        self, nested_file
    ):
        pfam = DomainAnnotationParser().parse_protein2ipr_file(nested_file)
        every = DomainAnnotationParser(supra_source="all").parse_protein2ipr_file(
            nested_file
        )
        assert set(pfam) == set(every) == {"P1", "P2", "P3"}
        for protein in pfam:
            assert pfam[protein].single_domains == every[protein].single_domains
            assert pfam[protein].domain_annotations == (
                every[protein].domain_annotations
            )
        assert pfam["P1"].single_domains == [
            "IPR_FAM",
            "IPR_FOLD",
            "IPR_DOM",
            "IPR_SH3",
        ]

    def test_all_combines_every_entry(self, nested_file):
        archs = DomainAnnotationParser(supra_source="all").parse_protein2ipr_file(
            nested_file
        )
        # C(4, 2) + C(4, 3) labels for what is two regions.
        assert len(archs["P1"].supra_domains) == 10
        assert "IPR_DOM,IPR_FOLD" in archs["P1"].supra_domains
        assert archs["P2"].supra_domains == [
            "IPR_DOM,IPR_KIN",
            "IPR_DOM,IPR_SH3",
            "IPR_KIN,IPR_SH3",
            "IPR_DOM,IPR_KIN,IPR_SH3",
        ]
        assert archs["P3"].supra_domains == ["IPR_FAM,IPR_FOLD"]

    def test_contiguous_windows_run_over_the_pfam_rows_only(self, tmp_path):
        """The other rows leave before the windows are formed, so two Pfam
        matches with a non-Pfam row between them are neighbours."""
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tPF00001\t10\t100",
                "P1\tIPR_X\tX\tSM00001\t150\t250",
                "P1\tIPR_B\tB\tPF00002\t300\t400",
                "P1\tIPR_Y\tY\tG3DSA:1.10.10.10\t420\t480",
                "P1\tIPR_C\tC\tPF00003\t500\t600",
            ],
        )
        pfam = DomainAnnotationParser(supra_mode="contiguous").parse_protein2ipr_file(
            file_path
        )["P1"]
        assert pfam.single_domains == ["IPR_A", "IPR_X", "IPR_B", "IPR_Y", "IPR_C"]
        assert pfam.supra_domains == [
            "IPR_A,IPR_B",
            "IPR_B,IPR_C",
            "IPR_A,IPR_B,IPR_C",
        ]
        every = DomainAnnotationParser(
            supra_mode="contiguous", supra_source="all"
        ).parse_protein2ipr_file(file_path)["P1"]
        assert every.single_domains == pfam.single_domains
        assert every.supra_domains[:4] == [
            "IPR_A,IPR_X",
            "IPR_X,IPR_B",
            "IPR_B,IPR_Y",
            "IPR_Y,IPR_C",
        ]
        assert "IPR_A,IPR_B" not in every.supra_domains

    def test_contiguous_pfam_windows_still_drop_repeated_ids(self, tmp_path):
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tPF00001\t10\t100",
                "P1\tIPR_A\tA\tPF00001\t110\t200",
                "P1\tIPR_A\tA\tPS50001\t5\t205",
                "P1\tIPR_B\tB\tPF00002\t300\t400",
            ],
        )
        arch = DomainAnnotationParser(supra_mode="contiguous").parse_protein2ipr_file(
            file_path
        )["P1"]
        assert arch.single_domains == ["IPR_A", "IPR_A", "IPR_A", "IPR_B"]
        assert arch.supra_domains == ["IPR_A,IPR_B"]

    @pytest.mark.parametrize("mode", SUPRA_MODES)
    @pytest.mark.parametrize("source", SUPRA_SOURCES)
    def test_protein_domain_map_matches_architectures(self, nested_file, mode, source):
        parser = DomainAnnotationParser(supra_mode=mode, supra_source=source)
        archs = parser.parse_protein2ipr_file(nested_file)
        mapping = parser.get_protein_domain_map()
        for protein, arch in archs.items():
            assert mapping[protein] == arch.all_domains

    def test_combination_rows_are_the_rows_combinations_come_from(self, nested_file):
        pfam = DomainAnnotationParser()
        rows = pfam.parse_protein2ipr_file(nested_file)["P1"].domain_annotations
        assert [a.signature_id for a in pfam.combination_rows(rows)] == [
            "PF00001",
            "PF00018",
        ]
        every = DomainAnnotationParser(supra_source="all")
        assert every.combination_rows(rows) == rows

    @pytest.mark.parametrize("mode", SUPRA_MODES)
    @pytest.mark.parametrize("asked", SUPRA_SOURCES)
    def test_the_rule_does_not_apply_under_the_ssf_key(self, tmp_path, mode, asked):
        """SUPERFAMILY rows are one member database, one structural level:
        all of them combine, and asking for ``pfam`` must not empty the
        combinations (no SUPERFAMILY row is a Pfam row)."""
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tSSF50001\t10\t100",
                "P1\tIPR_A\tA\tPF00001\t12\t98",
                "P1\tIPR_B\tB\tSSF50002\t200\t300",
            ],
        )
        parser = DomainAnnotationParser(
            domain_key="ssf", supra_mode=mode, supra_source=asked
        )
        assert parser.supra_source == "all"
        arch = parser.parse_protein2ipr_file(file_path)["P1"]
        assert arch.single_domains == ["SSF50001", "SSF50002"]
        assert arch.supra_domains == ["SSF50001,SSF50002"]
        assert parser.combination_rows(arch.domain_annotations) == (
            arch.domain_annotations
        )

    @pytest.mark.parametrize("mode", SUPRA_MODES)
    @pytest.mark.parametrize("asked", SUPRA_SOURCES)
    def test_the_rule_changes_nothing_under_the_pfam_key(self, tmp_path, mode, asked):
        """Every row is already a Pfam row."""
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tPF00001\t10\t100",
                "P1\tIPR_A\tA\tSSF50001\t12\t98",
                "P1\tIPR_B\tB\tPF00002\t200\t300",
            ],
        )
        parser = DomainAnnotationParser(
            domain_key="pfam", supra_mode=mode, supra_source=asked
        )
        assert parser.supra_source == "all"
        arch = parser.parse_protein2ipr_file(file_path)["P1"]
        assert arch.single_domains == ["PF00001", "PF00002"]
        assert arch.supra_domains == ["PF00001,PF00002"]

    def test_the_source_in_force_by_domain_key(self):
        assert effective_supra_source("interpro", "pfam") == "pfam"
        assert effective_supra_source("interpro", "all") == "all"
        for key in ("ssf", "pfam"):
            for asked in SUPRA_SOURCES:
                assert effective_supra_source(key, asked) == "all"
        with pytest.raises(ValueError, match="Unknown supra_source"):
            effective_supra_source("ssf", "smart")

    def test_other_member_databases_starting_with_p_are_not_pfam(self, tmp_path):
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tPIRSF000001\t10\t100",
                "P1\tIPR_B\tB\tPR00001\t150\t250",
                "P1\tIPR_C\tC\tPS50001\t300\t400",
                "P1\tIPR_D\tD\tPTHR10001\t1\t600",
            ],
        )
        arch = DomainAnnotationParser().parse_protein2ipr_file(file_path)["P1"]
        assert len(arch.single_domains) == 4
        assert arch.supra_domains == []

    def test_a_file_without_any_pfam_row_is_warned_about(self, tmp_path, nested_file):
        """The Pfam rule then forms no combination at all; the parser says
        why instead of leaving an empty family to be found downstream."""
        from loguru import logger

        no_pfam = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tSM00001\t10\t100",
                "P1\tIPR_B\tB\tSSF50001\t150\t250",
            ],
            name="no_pfam.dat.gz",
        )
        messages: list[str] = []
        sink = logger.add(
            lambda m: messages.append(m.record["message"]), level="WARNING"
        )
        try:
            DomainAnnotationParser().parse_protein2ipr_file(no_pfam)
            assert len(messages) == 1
            assert "No row is matched by a Pfam signature" in messages[0]
            assert "--supra-source all" in messages[0]
            # Not when every entry combines, under a signature key (the rule
            # does not apply), or when some protein has a Pfam match.
            del messages[:]
            DomainAnnotationParser(supra_source="all").parse_protein2ipr_file(no_pfam)
            DomainAnnotationParser(domain_key="ssf").parse_protein2ipr_file(no_pfam)
            DomainAnnotationParser().parse_protein2ipr_file(nested_file)
            assert messages == []
        finally:
            logger.remove(sink)


def _architectures(features):
    """``{protein: (singles, supras)}`` as bare architectures (no rows)."""
    return {
        protein: ProteinDomainArchitecture(
            protein_id=protein,
            single_domains=list(singles),
            supra_domains=list(supras),
            domain_annotations=[],
        )
        for protein, (singles, supras) in features.items()
    }


class TestRepeatedSupraDomains:
    """A combination carried by exactly the proteins of one of its own parts."""

    def test_a_pair_carried_like_one_of_its_domains_is_a_repeat(self):
        # A is only ever seen with B; B is also seen alone.
        archs = _architectures(
            {
                "P1": (["A", "B"], ["A,B"]),
                "P2": (["A", "B"], ["A,B"]),
                "P3": (["B"], []),
            }
        )
        assert repeated_supra_domains(archs, set(archs)) == {"A,B"}

    def test_a_pair_carried_by_fewer_proteins_than_either_domain_is_kept(self):
        archs = _architectures(
            {
                "P1": (["A", "B"], ["A,B"]),
                "P2": (["A"], []),
                "P3": (["B"], []),
            }
        )
        assert repeated_supra_domains(archs, set(archs)) == set()

    def test_a_triple_carried_like_one_of_its_sub_pairs_is_a_repeat(self):
        # A,B is on P1-P3 and A, B alone elsewhere, so the pairs are kept;
        # C only ever joins A,B on P1 and P2, as does every pair with C.
        triple = ["A,B", "A,C", "B,C", "A,B,C"]
        archs = _architectures(
            {
                "P1": (["A", "B", "C"], triple),
                "P2": (["A", "B", "C"], triple),
                "P3": (["A", "B"], ["A,B"]),
                "P4": (["A"], []),
                "P5": (["B"], []),
                "P6": (["C"], []),
            }
        )
        # A,C and B,C have their own protein set (P1, P2); the triple has
        # theirs, so it is the repeat. A,B (P1-P3) is nobody's repeat.
        assert repeated_supra_domains(archs, set(archs)) == {"A,B,C"}

    def test_a_triple_is_compared_with_sub_pairs_that_are_themselves_repeats(self):
        """One pass over the family as generated: A,B repeats A (A is on P1
        and P2 only), and the triple is still compared with A,B. It repeats A
        as well, which is why removing A,B first would change nothing. B,C is
        on fewer proteins than B or C and is kept."""
        triple = ["A,B", "A,C", "B,C", "A,B,C"]
        archs = _architectures(
            {
                "P1": (["A", "B", "C"], triple),
                "P2": (["A", "B", "C"], triple),
                "P3": (["B"], []),
                "P4": (["C"], []),
            }
        )
        assert repeated_supra_domains(archs, set(archs)) == {"A,B", "A,C", "A,B,C"}

    def test_a_combination_equal_to_an_unrelated_one_is_kept(self):
        """Only its own parts count: A,B and C,D sit on the same proteins,
        and neither is a part of the other."""
        both = ["A,B", "A,C", "A,D", "B,C", "B,D", "C,D"]
        archs = _architectures(
            {
                "P1": (["A", "B", "C", "D"], both),
                "P2": (["A", "B", "C", "D"], both),
                "P3": (["A"], []),
                "P4": (["B"], []),
                "P5": (["C"], []),
                "P6": (["D"], []),
            }
        )
        assert repeated_supra_domains(archs, set(archs)) == set()

    def test_what_is_a_repeat_depends_on_the_universe(self):
        archs = _architectures(
            {
                "P1": (["A", "B"], ["A,B"]),
                "P2": (["A", "B"], ["A,B"]),
                "P3": (["A"], []),
                "P4": (["B"], []),
            }
        )
        assert repeated_supra_domains(archs, set(archs)) == set()
        # Without P3, every protein with A has B.
        assert repeated_supra_domains(archs, {"P1", "P2", "P4"}) == {"A,B"}
        # A combination no universe protein carries is not reported at all.
        assert repeated_supra_domains(archs, {"P3", "P4"}) == set()
        # Proteins the architectures do not know are ignored.
        assert repeated_supra_domains(archs, {"P1", "P2", "P4", "P9"}) == {"A,B"}

    def test_a_single_domain_counts_wherever_it_is_carried(self, tmp_path):
        """The part is the single-domain feature as tested: every protein with
        the entry, also those where no Pfam signature matches it. IPR_A is on
        P1-P3 but combines (Pfam-matched) on P1 and P2 only; IPR_B is on P4
        too. The pair has neither part's proteins."""
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_A\tA\tPF00001\t10\t100",
                "P1\tIPR_B\tB\tPF00002\t200\t300",
                "P2\tIPR_A\tA\tPF00001\t10\t100",
                "P2\tIPR_B\tB\tPF00002\t200\t300",
                "P3\tIPR_A\tA\tSM00001\t10\t100",
                "P3\tIPR_B\tB\tPF00002\t200\t300",
                "P4\tIPR_B\tB\tPF00002\t200\t300",
            ],
        )
        pfam = DomainAnnotationParser().parse_protein2ipr_file(file_path)
        assert repeated_supra_domains(pfam, set(pfam)) == set()
        # With every entry combining, the pair is on P1-P3: exactly IPR_A's.
        every = DomainAnnotationParser(supra_source="all").parse_protein2ipr_file(
            file_path
        )
        assert repeated_supra_domains(every, set(every)) == {"IPR_A,IPR_B"}

    def test_contiguous_keys_and_repeated_rows(self, tmp_path):
        """Keys in N→C order, single_domains with one id per row: carriers
        are still counted once per protein."""
        file_path = _write_rows(
            tmp_path,
            [
                "P1\tIPR_B\tB\tPF00002\t10\t100",
                "P1\tIPR_A\tA\tPF00001\t200\t300",
                "P1\tIPR_A\tA\tPF00001\t310\t400",
                "P1\tIPR_C\tC\tPF00003\t500\t600",
                "P2\tIPR_B\tB\tPF00002\t10\t100",
                "P2\tIPR_C\tC\tPF00003\t500\t600",
            ],
        )
        archs = DomainAnnotationParser(supra_mode="contiguous").parse_protein2ipr_file(
            file_path
        )
        assert archs["P1"].supra_domains == ["IPR_B,IPR_A", "IPR_A,IPR_C"]
        assert archs["P2"].supra_domains == ["IPR_B,IPR_C"]
        # IPR_A is on P1 only, as are both of its windows.
        assert repeated_supra_domains(archs, set(archs)) == {
            "IPR_B,IPR_A",
            "IPR_A,IPR_C",
        }

    def test_the_architectures_keep_the_repeats(self):
        """Nothing is removed from the architectures: the surprise score
        reads the carriers of a repeated sub-pair from them."""
        archs = _architectures(
            {"P1": (["A", "B"], ["A,B"]), "P2": (["B"], [])},
        )
        assert repeated_supra_domains(archs, set(archs)) == {"A,B"}
        assert archs["P1"].supra_domains == ["A,B"]

    def test_an_empty_universe_has_no_repeats(self):
        assert repeated_supra_domains({}, set()) == set()


class TestPfamDomainKey:
    """``--domain-key pfam``: Pfam signatures only, no prefix collisions."""

    @pytest.fixture
    def member_db_file(self, tmp_path):
        file_path = tmp_path / "members.dat.gz"
        data = [
            "P1\tIPR000100\tA\tPF00001\t10\t110",
            "P1\tIPR000200\tB\tPIRSF000200\t150\t250",  # PIRSF, not Pfam
            "P1\tIPR000300\tC\tPS50300\t300\t400",  # ProSite
            "P1\tIPR000400\tD\tPR00400\t300\t400",  # PRINTS
            "P1\tIPR000500\tE\tPTHR10500\t300\t400",  # PANTHER
            "P1\tIPR000600\tF\tPF00006\t450\t550",
            "P2\tIPR000100\tA\tSSF50001\t10\t110",  # no Pfam row at all
        ]
        with gzip.open(file_path, "wt") as f:
            f.write("\n".join(data))
        return file_path

    def test_only_pfam_rows_define_domains(self, member_db_file):
        parser = DomainAnnotationParser(domain_key="pfam")
        archs = parser.parse_protein2ipr_file(member_db_file)
        assert set(archs) == {"P1"}
        assert archs["P1"].single_domains == ["PF00001", "PF00006"]
        assert archs["P1"].supra_domains == ["PF00001,PF00006"]
        assert [a.signature_id for a in archs["P1"].domain_annotations] == [
            "PF00001",
            "PF00006",
        ]

    def test_interpro_cross_reference(self, member_db_file):
        parser = DomainAnnotationParser(domain_key="pfam")
        parser.parse_protein2ipr_file(member_db_file)
        assert parser.interpro_for("PF00001,PF00006") == "IPR000100,IPR000600"
