"""Tests for the ViennaRNA accessibility features.

These check internal consistency and sign conventions, not biological truth.
The honest benchmark — how well accessibility alone ranks the approved drugs —
lives in scripts/benchmark_accessibility.py, because it is a finding to look at
rather than a property to assert.
"""

from __future__ import annotations

import pytest

from dmdskip.features import accessibility as acc
from dmdskip.sequence import default_paths, load_genome

_fasta, _spans = default_paths()

pytestmark = [
    pytest.mark.skipif(acc.RNA is None, reason="ViennaRNA not installed"),
    pytest.mark.skipif(
        not (_fasta.exists() and _spans.exists()),
        reason="sequence data not built",
    ),
]


@pytest.fixture(scope="module")
def genome():
    return load_genome()


@pytest.fixture(scope="module")
def scanner(genome):
    return acc.AccessibilityScanner(genome.exon_context(51).sequence)


class TestDuplexEnergy:
    def test_perfect_complement_is_favourable(self):
        target = "ACGUACGUACGUACGUACGUACGUA"
        aso = "UACGUACGUACGUACGUACGUACGU"
        assert acc.duplex_energy(aso, target) < 0

    def test_gc_rich_duplex_beats_au_rich(self):
        gc = acc.duplex_energy("GCGCGCGCGCGCGCGCGCGC", "GCGCGCGCGCGCGCGCGCGC")
        au = acc.duplex_energy("AUAUAUAUAUAUAUAUAUAU", "AUAUAUAUAUAUAUAUAUAU")
        assert gc < au

    def test_dna_input_is_accepted(self):
        """T is translated to U, so DNA-alphabet ASOs work unchanged."""
        assert acc.duplex_energy("ACGT", "ACGT") == acc.duplex_energy("ACGU", "ACGU")


class TestSelfStructure:
    def test_hairpin_is_more_stable_than_unstructured(self):
        hairpin = acc.self_structure_energy("GGGGGGAAAACCCCCC")
        flat = acc.self_structure_energy("AAAAAAAAAAAAAAAA")
        assert hairpin < flat

    def test_unstructured_sequence_is_near_zero(self):
        assert acc.self_structure_energy("AAAAAAAAAAAAAAAA") == pytest.approx(0, abs=1)


class TestOpeningEnergy:
    def test_is_non_negative(self, scanner):
        """Opening a structured region costs energy; it never releases it."""
        for offset in range(200, 400, 20):
            value = scanner.opening_energy(offset, 25)
            assert value >= 0 or value != value  # allow NaN at edges

    def test_longer_sites_cost_at_least_as_much(self, scanner):
        short = scanner.opening_energy(250, 10)
        long = scanner.opening_energy(250, 30)
        assert long >= short

    def test_varies_across_the_exon(self, scanner):
        values = [scanner.opening_energy(o, 25) for o in range(210, 400, 10)]
        finite = [v for v in values if v == v]
        assert len(set(finite)) > 1, "accessibility should not be constant"


class TestFeatureAssembly:
    def test_binding_is_duplex_plus_opening(self, genome, scanner):
        context = genome.exon_context(51)
        offset = 250
        target = context.sequence[offset : offset + 25]
        from dmdskip.sequence import reverse_complement

        aso = reverse_complement(target)
        features = acc.features_for(scanner, offset, aso, target)
        assert features.binding_energy == pytest.approx(
            features.duplex_energy + features.opening_energy
        )

    def test_as_dict_has_all_five_terms(self, genome, scanner):
        from dmdskip.sequence import reverse_complement

        context = genome.exon_context(51)
        target = context.sequence[250:275]
        features = acc.features_for(scanner, 250, reverse_complement(target), target)
        assert set(features.as_dict()) == {
            "opening_energy",
            "duplex_energy",
            "binding_energy",
            "self_energy",
            "homodimer_energy",
        }


class TestGuard:
    def test_require_vienna_passes_when_installed(self):
        acc.require_vienna()
